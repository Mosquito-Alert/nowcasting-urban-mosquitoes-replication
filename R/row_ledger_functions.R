# ============================================================================
# Row ledger: how many records enter and leave every stage, by year.
# ----------------------------------------------------------------------------
# It guards against silent losses and silent rescalings between stages (zero-catch
# collections removed by a filter, a covariate fed on the wrong scale), which raise
# no error and need not be visible in any figure. This table is a cheap, generic guard:
# for each data stream it lists, step by step and year by year, the rows that
# exist, the units behind them (traps, devices, cells), and the signal they
# carry (females caught, presences, detections), so a drop that nobody decided
# on shows up as a number that does not add up. It only reads targets that
# already exist, and no other target depends on it.
#
# make_row_ledger()   one row per stream x step x year
# row_ledger_drops()  consecutive steps compared: rows and signal lost, by year
# ============================================================================

.rl_year <- function(x) as.integer(format(as.Date(x), "%Y"))

.rl_block <- function(stream, step_order, step, year, rows, units = NA_integer_,
                      signal = NA_real_, zero_share = NA_real_, note = "") {
  data.table::data.table(stream = stream, step_order = step_order, step = step, year = as.integer(year),
                         rows = as.integer(rows), units = as.integer(units), signal = as.numeric(signal),
                         zero_share = as.numeric(zero_share), note = note)
}

#' Rows, units and signal at every stage of the three data streams and the weather record.
#'
#' Every argument is the target of the same name (or the alias given); any of
#' them may be NULL, in which case its step is skipped. `signal` is females
#' caught (BG), presence records (MA) or female Aedes detections (ST);
#' `units` is traps (BG), 400 m cells (MA) or devices (ST).
#' @return data.table(stream, step_order, step, year, rows, units, signal, zero_share, note)
make_row_ledger <- function(bg_raw_combined = NULL, bg_raw_weather = NULL, bg_wrangled = NULL,
                            bg_model_data = NULL, bg_model = NULL,
                            malert_reports_api = NULL, mosquito_alert_data = NULL,
                            ma_model_frame = NULL, ma_model = NULL,
                            smart_trap_events = NULL, st_excluded_devices = NULL, sts_hourly = NULL, st_model_frame = NULL,
                            st_model = NULL, era5_bcn_hourly = NULL) {
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x

  ## ---- BG traps ---------------------------------------------------------------
  bg_step <- function(d, k, step, note = "", real_only = FALSE) {
    if (is.null(d)) return(invisible())
    d <- data.table::as.data.table(d)
    if (real_only && "pseudo" %in% names(d)) d <- d[!(pseudo %in% TRUE)]
    d[, .yr := .rl_year(date)]
    trap <- if ("trap_name_lon_lat" %in% names(d)) "trap_name_lon_lat" else "trap_name"
    s <- d[, .(rows = .N, units = data.table::uniqueN(get(trap)), signal = sum(females, na.rm = TRUE),
               zero_share = mean(females == 0, na.rm = TRUE)), by = .yr][order(.yr)]
    add(.rl_block("BG traps", k, step, s$.yr, s$rows, s$units, s$signal, s$zero_share, note))
  }
  bg_step(bg_raw_combined, 1L, "bg_raw_combined", "one row per collection, as read from the workbooks")
  bg_step(bg_raw_weather, 2L, "bg_raw_weather", "weather joined; no row should be lost")
  bg_step(bg_wrangled, 3L, "bg_wrangled (real collections)", "spatial covariates joined; pseudo rows excluded here", real_only = TRUE)
  bg_step(bg_model_data, 4L, "bg_model_data (real collections)", "MA covariate joined; pseudo rows excluded here", real_only = TRUE)
  if (!is.null(bg_model_data) && "pseudo" %in% names(bg_model_data)) {
    p <- data.table::as.data.table(bg_model_data)[pseudo %in% TRUE]
    if (nrow(p)) { p[, .yr := .rl_year(date)]; s <- p[, .(rows = .N), by = .yr][order(.yr)]
      add(.rl_block("BG traps", 5L, "bg_model_data (pseudo-zero rows)", s$.yr, s$rows, note = "winter pseudo rows; NOT used by the final model")) }
  }
  if (!is.null(bg_model)) {
    md <- data.table::as.data.table(bg_model$data)
    md[, .yr := as.integer(regmatches(as.character(trap_year), regexpr("[0-9]{4}$", as.character(trap_year))))]
    s <- md[, .(rows = .N, units = data.table::uniqueN(trap_year), signal = sum(females), zero_share = mean(females == 0)), by = .yr][order(.yr)]
    add(.rl_block("BG traps", 6L, "BG model (rows in the fit)", s$.yr, s$rows, s$units, s$signal, s$zero_share, "units = trap-years"))
  }

  ## ---- Mosquito Alert ---------------------------------------------------------
  if (!is.null(malert_reports_api)) {
    d <- data.table::as.data.table(malert_reports_api); d[, .yr := .rl_year(creation_time)]
    s <- d[, .(rows = .N), by = .yr][order(.yr)]
    add(.rl_block("Mosquito Alert", 1L, "malert_reports_api (extract, all places)", s$.yr, s$rows, note = "before the perimeter and presence rules"))
  }
  ma_step <- function(d, k, step, note = "") {
    if (is.null(d)) return(invisible())
    d <- data.table::as.data.table(d)
    if (!"year" %in% names(d)) d[, year := .rl_year(date)]
    cellcol <- intersect(c("grid_ID", "TigacellID"), names(d))[1]
    for (pv in c(TRUE, FALSE)) {
      s <- d[presence %in% pv, .(rows = .N, units = if (is.na(cellcol)) NA_integer_ else data.table::uniqueN(get(cellcol))), by = year][order(year)]
      if (nrow(s)) add(.rl_block("Mosquito Alert", k + (!pv), paste0(step, if (pv) ": presences" else ": pseudoabsences"),
                                 s$year, s$rows, s$units, if (pv) s$rows else 0, note = note))
    }
  }
  ma_step(mosquito_alert_data, 2L, "mosquito_alert_data", "presence rule applied; pseudoabsences drawn and thinned")
  ma_step(ma_model_frame, 4L, "MA model frame", "covariates joined (smart-trap signal, land cover, green distance)")
  if (!is.null(ma_model)) {
    fd <- data.table::as.data.table(ma_model$fit$.args$data); fd <- fd[!is.na(y)]
    fd[, .yr := as.integer(ma_model$meta$ylab[yr1])]
    for (pv in c(1, 0)) { s <- fd[y == pv, .(rows = .N, units = data.table::uniqueN(node1)), by = .yr][order(.yr)]
      add(.rl_block("Mosquito Alert", if (pv == 1) 6L else 7L, paste0("MA model (rows in the fit): ", if (pv == 1) "presences" else "pseudoabsences"),
                    s$.yr, s$rows, s$units, if (pv == 1) s$rows else 0)) }
  }

  ## ---- Smart traps ------------------------------------------------------------
  if (!is.null(smart_trap_events)) {
    d <- data.table::as.data.table(smart_trap_events); d[, .yr := .rl_year(if ("date" %in% names(d)) date else record_time)]
    s <- d[, .(rows = .N, units = data.table::uniqueN(client_name), signal = sum(classification %in% "Aedes female")), by = .yr][order(.yr)]
    add(.rl_block("Smart traps", 1L, "smart_trap_events (all classified signals)", s$.yr, s$rows, s$units, s$signal, note = "signal = female Aedes detections"))
    # The devices left out by label before the hourly series is built (st_excluded_devices in R/parameters.R): the
    # drop from step 1 to this step is exactly what the exclusion removed.
    if (length(st_excluded_devices)) {
      id <- if ("trap_ID" %in% names(d)) as.character(d$trap_ID) else infer_trap_id_from_client_name(d$client_name)
      k <- d[!(id %in% st_excluded_devices)]
      s <- k[, .(rows = .N, units = data.table::uniqueN(client_name), signal = sum(classification %in% "Aedes female")), by = .yr][order(.yr)]
      add(.rl_block("Smart traps", 2L, "smart_trap_events after the device exclusion (by label)", s$.yr, s$rows, s$units, s$signal,
                    note = paste("left out:", paste(st_excluded_devices, collapse = "; "))))
    }
  }
  st_step <- function(d, k, step, note = "") {
    if (is.null(d)) return(invisible())
    d <- data.table::as.data.table(d); d[, .yr := .rl_year(date_local)]
    s <- d[, .(rows = .N, units = data.table::uniqueN(trap_ID), signal = sum(aedes_female, na.rm = TRUE),
               zero_share = mean(test_pulse == 0, na.rm = TRUE)), by = .yr][order(.yr)]
    add(.rl_block("Smart traps", k, step, s$.yr, s$rows, s$units, s$signal, s$zero_share, note))
  }
  st_step(sts_hourly, 3L, "sts_hourly (trap-hours)", "zero_share here = share of trap-hours with no test pulse")
  st_step(st_model_frame, 4L, "ST model frame (weather and zeitgeber joined)", "zero_share here = share of trap-hours with no test pulse")
  if (!is.null(st_model)) st_step(st_model$fit$.args$data, 5L, "ST model (rows in the fit)", "after the pulse rule and complete cases")

  ## ---- Weather ----------------------------------------------------------------
  if (!is.null(era5_bcn_hourly)) {
    e <- data.table::as.data.table(era5_bcn_hourly); e[, .yr := as.integer(format(time_utc, "%Y", tz = "UTC"))]
    rng <- e[, .(first = min(time_utc), last = max(time_utc), rows = .N), by = .yr][order(.yr)]
    rng[, expected := as.integer(round(as.numeric(difftime(last, first, units = "hours")) + 1))]
    add(.rl_block("Weather (ERA5-Land, hourly)", 1L, "era5_bcn_hourly", rng$.yr, rng$rows, units = rng$expected,
                  signal = rng$expected - rng$rows,
                  note = "units = hours expected between the year's first and last record; signal = hours missing inside that span (must be 0)"))
  }
  led <- data.table::rbindlist(out, use.names = TRUE)
  data.table::setorder(led, stream, step_order, year)
  led[]
}

#' Consecutive steps compared within a stream: what was lost between them, by year.
#' For Mosquito Alert the presence and pseudoabsence chains are compared separately.
#' @param ledger make_row_ledger() output.
#' @return data.table(stream, from_step, to_step, year, rows_from, rows_to, rows_lost, signal_lost)
row_ledger_drops <- function(ledger) {
  L <- data.table::as.data.table(ledger)[!grepl("pseudo-zero|all places|Weather", step) & stream != "Weather (ERA5-Land, hourly)"]
  L[, chain := data.table::fifelse(stream == "Mosquito Alert", data.table::fifelse(grepl("pseudoabsences", step), "pseudoabsences", "presences"), "all")]
  res <- list()
  for (key in unique(paste(L$stream, L$chain))) {
    Lk <- L[paste(stream, chain) == key]; steps <- unique(Lk[order(step_order), .(step_order, step)])
    if (nrow(steps) < 2L) next
    for (i in seq_len(nrow(steps) - 1L)) {
      a <- Lk[step == steps$step[i], .(year, rows_from = rows, sig_from = signal)]
      b <- Lk[step == steps$step[i + 1L], .(year, rows_to = rows, sig_to = signal)]
      m <- merge(a, b, by = "year", all = TRUE); m[is.na(rows_from), rows_from := 0L]; m[is.na(rows_to), rows_to := 0L]
      res[[length(res) + 1L]] <- m[, .(stream = Lk$stream[1], chain = Lk$chain[1], from_step = steps$step[i], to_step = steps$step[i + 1L],
                                       year, rows_from, rows_to, rows_lost = rows_from - rows_to,
                                       signal_lost = data.table::fifelse(is.na(sig_from) | is.na(sig_to), NA_real_, sig_from - sig_to))]
    }
  }
  data.table::rbindlist(res)[order(stream, chain, from_step, year)]
}
