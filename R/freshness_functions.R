# =============================================================================
# Data-freshness gate.
# -----------------------------------------------------------------------------
# Fails the pipeline, with a clear message, if any input data source lags the
# run's as-of date (`end_date`) by more than its tolerance. Stale data otherwise
# leave no signal in the output, for example:
#   - a local override of the sampling-effort file can be discarded by the
#     file-target refresh semantics, so the fit uses the Zenodo data;
#   - the guarded smart-trap download target (FORCE_ST_DOWNLOAD) runs only when
#     forced, and data/ is not under version control, so the smart-trap model
#     can be fit on events frozen months earlier.
# The gate target (`data_freshness`) is a dependency of the model-data entry
# targets, so no model can fit without freshness having been checked.
#
# Escape hatch for deliberate historical rebuilds:
#   FRESHNESS_SKIP=true Rscript -e 'targets::tar_make(...)'
# downgrades failures to warnings (and says so).
# =============================================================================

#' Check that all data sources are fresh relative to the as-of date.
#'
#' @param end_date The pipeline's as-of date (Date).
#' @param trs_daily Sampling-effort table with a `date` column.
#' @param smart_trap_events Smart-trap events with a `date` column.
#' @param malert_api_path Path to the extract of reports from Mosquito Alert's
#'   internal interface (docs/data-inputs.md) -- the main presence source (the
#'   Zenodo extract is not read by the main chain). This is a hand-refreshed
#'   static file, so staleness here means the MA model is missing the recent
#'   season. Tolerance is loose (30d) because
#'   albopictus reports are sparse; in the off-season (Dec-Mar) a stale-looking
#'   max date can be legitimate -- use FRESHNESS_SKIP deliberately then.
#' @param bg_trap_data BG collections with a `date` column (warn-only: field
#'   data arrives on the ASPB team's schedule, not ours).
#' @param era5_processed_dir Directory of monthly processed ERA5 CSVs. The
#'   newest file is read to find the true last processed day (the current
#'   month's file is partial, and ERA5T runs only ~5 days behind real time).
#' @param seasonal_dir Directory of SEAS5 seasonal-forecast downloads
#'   (seasonal_ecmwf51_YYYY_MM.*); initializations are monthly.
#' @param era5_wrangle_token Any value; forces the gate to run after the ERA5
#'   wrangle target (pass the target so `targets` wires the dependency).
#' @param tolerances_days Named vector of maximum allowed lag, in days.
#' @return Invisible data.frame summary (one row per source).
check_data_freshness <- function(end_date,
                                 trs_daily,
                                 smart_trap_events,
                                 malert_api_path,
                                 bg_trap_data,
                                 era5_processed_dir = "data/era5_hourly_processed",
                                 seasonal_dir = "data/seasonal",
                                 era5_wrangle_token = NULL,
                                 tolerances_days = c(trs_daily = 10,
                                                     smart_trap_events = 7,
                                                     malert_reports = 30,
                                                     era5_processed = 5,   # ERA5T latency is ~5 d; a longer tolerance can hide a missing tail
                                                     seas5_forecast = 45,
                                                     bg_trap_data = 180)) {
  end_date <- as.Date(end_date)
  # some sources contain corrupt far-future timestamps (e.g. year 2562 in the
  # raw reports data); anything more than 30 days past the as-of date cannot
  # be a real observation and is excluded before taking the max
  sane_max <- function(d) {
    d <- as.Date(d)
    d <- d[!is.na(d) & d <= end_date + 30]
    if (!length(d)) as.Date(NA) else max(d)
  }

  reports <- utils::read.csv(malert_api_path, stringsAsFactors = FALSE)
  rep_col <- intersect(c("created_at_local", "created_at", "creation_date"),
                       names(reports))[1]
  reports[[rep_col]] <- substr(reports[[rep_col]], 1, 10)

  era5_paths <- list.files(era5_processed_dir, recursive = TRUE,
                           pattern = "^era5_\\d{4}_\\d{2}.*\\.csv\\.gz$",
                           full.names = TRUE)
  era5_max <- if (length(era5_paths)) {
    # the newest month's file may be partial, so read it and take the true max
    ym <- regmatches(basename(era5_paths), regexpr("\\d{4}_\\d{2}", basename(era5_paths)))
    newest <- era5_paths[order(ym)][length(era5_paths)]
    d <- tryCatch(readr::read_csv(newest, show_col_types = FALSE, progress = FALSE),
                  error = function(e) NULL)
    dcol <- intersect(c("date", "time", "valid_time", "datetime"), names(d))[1]
    if (!is.null(d) && !is.na(dcol)) sane_max(as.Date(d[[dcol]])) else as.Date(NA)
  } else as.Date(NA)

  # Recursive: the main "current forecast" (seasonal_grib_current) is the
  # 6-hourly init under data/seasonal/6h/, not the daily product at the top
  # level. A non-recursive listing would watch a path the pipeline does not
  # read and could report stale while the actual input is fresh.
  seas5_files <- list.files(seasonal_dir, pattern = "^seasonal_ecmwf51_\\d{4}_\\d{2}",
                            recursive = TRUE, full.names = FALSE)
  seas5_files <- basename(seas5_files)
  seas5_max <- if (length(seas5_files)) {
    ym <- regmatches(seas5_files, regexpr("\\d{4}_\\d{2}", seas5_files))
    max(as.Date(paste0(gsub("_", "-", ym), "-01")))
  } else as.Date(NA)

  # Interior holes: a partially downloaded month looks like a gap in the hourly
  # series, which the reach check above cannot see. Scan the newest three
  # processed months for missing hours; a gap longer than 6 h marks ERA5 stale.
  era5_gap_note <- NULL
  if (length(era5_paths) >= 1L) {
    ym <- regmatches(basename(era5_paths), regexpr("\\d{4}_\\d{2}", basename(era5_paths)))
    recent <- era5_paths[order(ym)][max(1L, length(era5_paths) - 2L):length(era5_paths)]
    hrs <- unlist(lapply(recent, function(f) {
      d <- tryCatch(readr::read_csv(f, show_col_types = FALSE, progress = FALSE), error = function(e) NULL)
      dcol <- intersect(c("time", "date", "valid_time", "datetime"), names(d))[1]
      if (is.null(d) || is.na(dcol)) return(NULL)
      as.numeric(lubridate::parse_date_time(sub(" UTC$", "", as.character(unique(d[[dcol]]))), c("ymd HMS", "ymd"), tz = "UTC"))
    }))
    hrs <- sort(unique(hrs[is.finite(hrs)]))
    if (length(hrs) > 1L) {
      gaps <- diff(hrs) / 3600 - 1
      if (any(gaps > 6)) {
        w <- which.max(gaps)
        era5_gap_note <- sprintf("ERA5 processed series has a %.0f h hole after %s", gaps[w],
                                 format(as.POSIXct(hrs[w], origin = "1970-01-01", tz = "UTC")))
        era5_max <- as.Date(NA)   # forces STALE below
      }
    }
  }

  status <- data.frame(
    source = c("trs_daily", "smart_trap_events", "malert_reports",
               "era5_processed", "seas5_forecast", "bg_trap_data"),
    max_date = c(sane_max(trs_daily$date),
                 sane_max(smart_trap_events$date),
                 sane_max(reports[[rep_col]]),
                 era5_max,
                 seas5_max,
                 sane_max(bg_trap_data$date)),
    warn_only = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
  )
  status$tolerance_days <- unname(tolerances_days[status$source])
  status$age_days <- as.integer(end_date - status$max_date)
  status$stale <- is.na(status$max_date) | status$age_days > status$tolerance_days
  status$status <- ifelse(!status$stale, "OK",
                          ifelse(status$warn_only, "WARN (stale)", "STALE"))

  msg <- paste(sprintf("%-18s max=%s  age=%sd  tol=%sd  %s",
                       status$source, status$max_date, status$age_days,
                       status$tolerance_days, status$status),
               collapse = "\n")
  message("data freshness vs end_date = ", end_date, ":\n", msg)

  hard_stale <- status$stale & !status$warn_only
  if (any(hard_stale)) {
    offenders <- paste(status$source[hard_stale], collapse = ", ")
    if (tolower(Sys.getenv("FRESHNESS_SKIP", "false")) %in% c("1", "true", "yes")) {
      warning("FRESHNESS_SKIP is set: proceeding with STALE sources: ",
              offenders, call. = FALSE)
    } else {
      stop("Stale data sources: ", offenders,
           ". Refresh them (FORCE_ST_DOWNLOAD=true for smart-trap events; ",
           "tar_invalidate('refresh_trs_daily_file') + tar_make for effort; ",
           "see notes/RUN4_REPRODUCE.md for ERA5 download+wrangle and SEAS5) ",
           "or, for a deliberate historical rebuild, set FRESHNESS_SKIP=true.",
           call. = FALSE)
    }
  }
  invisible(status)
}


#' Record which store objects a hand-run checkpoint was built from.
#'
#' The seasonal evaluation sweep and the forecast-vs-best-estimate backtest are
#' expensive scripts whose .Rds output the pipeline merely reads, so `targets`
#' cannot tell when they are older than the models that fed them. Scripts call
#' this on their result; the
#' reading target calls guard_checkpoint() on the way in.
#'
#' @param x The checkpoint object.
#' @param dep_targets Names of the store objects it was built from.
#' @param store Folder of the store's objects, whose modification times are compared.
#' @return `x` with a "built_from" attribute (time + per-dependency mtimes).
record_checkpoint_deps <- function(x, dep_targets, store = "_targets/objects") {
  mt <- file.mtime(file.path(store, dep_targets)); names(mt) <- dep_targets
  attr(x, "built_from") <- list(time = Sys.time(), deps = mt)
  x
}

#' Warn when a hand-run checkpoint predates its inputs (or the ASOF date).
#' @inheritParams record_checkpoint_deps
#' @param file Path of the checkpoint on disk (for the message and its mtime).
#' @param end_date Optional ASOF date; a checkpoint written before it warns too.
#' @return `x`, unchanged.
guard_checkpoint <- function(x, file, dep_targets, end_date = NULL, store = "_targets/objects") {
  built <- attr(x, "built_from", exact = TRUE)
  nm <- basename(file)
  if (is.null(built)) {
    warning(sprintf(paste0("%s carries no build record: it predates the checkpoint guard, so ",
                           "nothing can confirm it matches the current models. Re-run its script."), nm), call. = FALSE)
  } else {
    cur <- file.mtime(file.path(store, dep_targets)); names(cur) <- dep_targets
    rec <- built$deps[dep_targets]
    stale <- dep_targets[is.finite(cur) & is.finite(rec) & cur > rec]
    if (length(stale)) warning(sprintf(paste0(
      "%s was built (%s) before these inputs were last rebuilt: %s. Every number derived ",
      "from it is from an older model; re-run its script."),
      nm, format(built$time, "%Y-%m-%d %H:%M"), paste(stale, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(end_date)) {
    .mt <- as.Date(file.mtime(file))
    if (is.finite(.mt) && .mt < as.Date(end_date))
      warning(sprintf("%s was last written %s, before the ASOF date %s.", nm, format(.mt), format(as.Date(end_date))), call. = FALSE)
  }
  x
}
