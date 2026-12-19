# Copies of the smart-trap model's fit and daily-prediction functions for refits on part of the data.
#
# The leave-future-out folds (make_bg_lfo_cv_skill()) and the as-issued refits refit the smart-trap model
# on a subset of the data, which raises two edge cases that the fit on all data never meets:
#   (1) a single-year training subset -> the year RW1 is degenerate (n == order
#       == 1) -> INLA aborts ("crwdef->n > crwdef->order"). `use_yr` guards against it.
#   (2) a training subset missing some ISO weeks -> summary.random$woy has < 52
#       rows, so indexing the woy nodes by week number overruns the matrix
#       ("subscript out of bounds"). Weeks are therefore mapped to node rows by ID.
#
# They are kept apart from R/inla_st_functions.R so that the targets of the main chain (smart-trap ->
# Mosquito Alert -> BG trap model -> outputs) do not depend on them. They follow make_st_model_inla() and
# make_sts_hourly_daily_preds_from_inla() except for the two guards (marked "LFO:"). predict_st_inla() is
# used as it is (it maps woy by ID and tolerates a NULL yr_smooth).

#' @param forecast_years Only with `year_term = "rw1"` (an alternative specification): years that must have a
#'   node in the inter-annual random walk even if the training rows hold no data for them (an
#'   outlook issued on 1 January): the node is then the random walk's one-step-ahead prediction,
#'   centred on the last observed year with the walk's innovation variance added. Years with some
#'   data get an ordinary node, pooled towards their neighbour in proportion to how little data
#'   they have. Ignored under the default.
#' @param year_term As make_st_model_inla(): "trap_year" (default; a device-by-year
#'   nuisance intercept, no citywide year level, nothing year-specific in predictions), "rw1"
#'   (an alternative specification: a citywide random walk over years) or "none".
#' @inheritParams make_st_model_inla
.st_fit_lfo <- function(st_hourly_model_data, era5_hourly = NULL, n_temp = 30L, n_zt = 24L,
                        min_test_pulse = 2, cadence = NULL, merge_renames = FALSE,
                        forecast_years = NULL, year_term = c("trap_year", "rw1", "none")) {
  year_term <- match.arg(year_term)
  needed <- ST_FIT_COLUMNS   # the same complete-case list as make_st_model_inla()
  df <- as.data.frame(st_hourly_model_data)
  miss <- setdiff(needed, names(df)); if (length(miss)) stop("ST LFO: missing cols ", paste(miss, collapse = ", "))
  df <- .st_apply_pulse_rule(df, min_test_pulse = min_test_pulse, cadence = cadence,
                             merge_renames = merge_renames, what = "ST LFO")   # same rule as make_st_model_inla()
  df <- df[stats::complete.cases(df[, needed]), , drop = FALSE]

  sc <- function(x) list(mu = mean(x), sd = stats::sd(x))
  s_wind <- sc(df$windspeed)
  df$wind_z <- (df$windspeed - s_wind$mu) / s_wind$sd
  df$temp_grp <- INLA::inla.group(df$temp_2m_c, n = n_temp)
  df$zt_grp <- INLA::inla.group(df$zt24_mid, n = n_zt)
  # logpulse set by .st_apply_pulse_rule()

  df$.date <- lubridate::as_date(df$date_local)
  df$woy <- pmin(lubridate::isoweek(df$.date), 52L)
  year_levels <- sort(unique(c(lubridate::year(df$.date), as.integer(forecast_years))))
  df$yr_idx <- match(lubridate::year(df$.date), year_levels)
  yr_values <- seq_along(year_levels)   # passed as `values`, so a year without rows still gets a node
  use_yr <- identical(year_term, "rw1") && length(year_levels) >= 2L   # LFO: RW1 year trend needs >= 2 years

  use_rh <- !is.null(era5_hourly)
  rh_lookup <- NULL; s_rhdm <- NULL; s_rhmo <- NULL
  if (use_rh) {
    rh_lookup <- .st_daily_rh_features(era5_hourly)
    rdm <- rh_lookup$rh_dm[match(df$.date, rh_lookup$date)]
    rmo <- rh_lookup$rh_monthly[match(df$.date, rh_lookup$date)]
    rdm[is.na(rdm)] <- stats::median(rdm, na.rm = TRUE)
    rmo[is.na(rmo)] <- stats::median(rmo, na.rm = TRUE)
    s_rhdm <- sc(rdm); s_rhmo <- sc(rmo)
    if (!is.finite(s_rhdm$sd) || s_rhdm$sd <= 0) s_rhdm$sd <- 1
    if (!is.finite(s_rhmo$sd) || s_rhmo$sd <= 0) s_rhmo$sd <- 1
    df$rh_dm_z <- (rdm - s_rhdm$mu) / s_rhdm$sd
    df$rh_monthly_z <- (rmo - s_rhmo$mu) / s_rhmo$sd
  }

  trap_levels <- sort(unique(as.character(df$trap_ID)))
  df$trap_idx <- match(as.character(df$trap_ID), trap_levels)
  use_trap_ri <- length(trap_levels) > 1L
  ty <- .st_trap_year_index(df$trap_ID, df$.date)          # device-by-year nuisance intercept
  df$ty_idx <- ty$idx
  use_trap_year <- identical(year_term, "trap_year") && use_trap_ri && length(ty$levels) > length(trap_levels)

  pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
  rhs <- paste(
    "wind_z",
    "+ f(temp_grp, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc)",
    "+ f(zt_grp, model = 'rw2', cyclic = TRUE, scale.model = TRUE, constr = TRUE, hyper = pc)",
    "+ f(woy, model = 'rw2', cyclic = TRUE, scale.model = TRUE, constr = TRUE, hyper = pc)"
  )
  if (use_yr) rhs <- paste(rhs, "+ f(yr_idx, model = 'rw1', values = yr_values, scale.model = TRUE, constr = TRUE, hyper = pc)")  # LFO
  if (use_trap_ri) rhs <- paste(rhs, "+ f(trap_idx, model = 'iid', hyper = pc)")
  if (use_trap_year) rhs <- paste(rhs, "+ f(ty_idx, model = 'iid', hyper = pc)")
  if (use_rh) rhs <- paste(rhs, "+ rh_dm_z + rh_monthly_z")
  form <- stats::as.formula(paste("aedes_female ~", rhs))

  fit <- INLA::inla(form, family = "nbinomial", data = df, offset = df$logpulse,
                    control.compute = list(waic = TRUE, dic = TRUE, config = TRUE),
                    control.predictor = list(compute = FALSE))

  trap_ri <- if (use_trap_ri) {
    r <- fit$summary.random$trap_idx
    data.frame(trap_ID = trap_levels[r$ID], mean = r$mean, sd = r$sd,
               lo = r$`0.025quant`, hi = r$`0.975quant`, stringsAsFactors = FALSE)
  } else NULL

  list(fit = fit,
       meta = list(scalers = list(wind = s_wind, rh_dm = s_rhdm, rh_monthly = s_rhmo),
                   test_pulse_ref = if (identical(attr(df, "pulse_rule"), "cadence")) 1 else mean(df$test_pulse, na.rm = TRUE),
                   pulse_rule = attr(df, "pulse_rule"),
                   cadence = if (is.null(cadence)) NULL else as.data.frame(cadence),
                   merge_renames = isTRUE(merge_renames),
                   temp_smooth = fit$summary.random$temp_grp[, c("ID", "mean", "sd")],
                   zt_smooth = fit$summary.random$zt_grp[, c("ID", "mean", "sd")],
                   woy_smooth = fit$summary.random$woy[, c("ID", "mean", "sd")],
                   yr_smooth = if (use_yr) fit$summary.random$yr_idx[, c("ID", "mean", "sd")] else NULL,  # LFO
                   year_levels = year_levels,
                   year_term = year_term,
                   trap_year_ri = if (use_trap_year) .st_trap_year_table(fit$summary.random$ty_idx, ty$levels) else NULL,
                   rh_lookup = rh_lookup,
                   trap_ri = trap_ri,
                   trap_levels = trap_levels,
                   nb_size = fit$summary.hyperpar[1, "mean"],
                   waic = fit$waic$waic))
}

.st_daily_preds_lfo <- function(st_model_inla, hourly_data, ndraws = 200L, chunk_days = 60L, seed = 20260120L,
                                level_year = NULL) {
  fit <- st_model_inla$fit; meta <- st_model_inla$meta
  df <- as.data.frame(hourly_data)
  if (!"date_local" %in% names(df)) {
    if ("date_hour_local" %in% names(df)) df$date_local <- lubridate::as_date(df$date_hour_local)
    else stop("hourly_data must include date_local or date_hour_local")
  }
  if (!"trap_ID" %in% names(df)) df$trap_ID <- "citywide"
  df$date <- lubridate::as_date(df$date_local); df$trap_ID <- as.character(df$trap_ID)
  pcols <- intersect(c("temp_2m_c", "windspeed", "zt24_mid"), names(df))
  df <- df[stats::complete.cases(df[, pcols, drop = FALSE]), , drop = FALSE]
  df$zt24_mid <- df$zt24_mid %% 24

  sc <- meta$scalers
  df$wind_z <- (df$windspeed - sc$wind$mu) / sc$wind$sd
  df$logp <- .st_effort_offset(meta, df)
  df$temp_idx <- .st_nearest_idx(df$temp_2m_c, meta$temp_smooth$ID)
  df$zt_idx   <- .st_nearest_idx(df$zt24_mid, meta$zt_smooth$ID)
  df$woy <- pmin(lubridate::isoweek(df$date), 52L)
  .yl <- meta$year_levels; .yi <- match(lubridate::year(df$date), .yl)
  .yi[is.na(.yi) & lubridate::year(df$date) > max(.yl)] <- length(.yl)
  .yi[is.na(.yi)] <- 1L
  if (!is.null(level_year)) {
    # hold the inter-annual level at the last fully known year (leave-future-out
    # honesty; see st_citywide_daily_signal())
    .li <- if (as.integer(level_year) < min(.yl)) 1L else max(which(.yl <= as.integer(level_year)))
    .yi <- pmin(.yi, .li)
  }
  df$yr_idx <- .yi
  .rhz <- function(lk, scl) {
    if (is.null(scl)) return(rep(0, nrow(df)))
    v <- if (!is.null(df[[lk]])) df[[lk]]
         else if (!is.null(meta$rh_lookup)) meta$rh_lookup[[lk]][match(df$date, meta$rh_lookup$date)]
         else rep(NA_real_, nrow(df))
    v[is.na(v)] <- scl$mu; (v - scl$mu) / scl$sd
  }
  has_rh <- !is.null(meta$scalers$rh_dm) && ("rh_dm_z" %in% rownames(fit$summary.fixed))
  df$rh_dm_z      <- if (has_rh) .rhz("rh_dm", meta$scalers$rh_dm) else 0
  df$rh_monthly_z <- if (has_rh) .rhz("rh_monthly", meta$scalers$rh_monthly) else 0

  samp <- inla_sample_seeded(fit, ndraws, seed = seed, intern = FALSE)
  L  <- vapply(samp, function(s) s$latent[, 1], numeric(length(samp[[1]]$latent[, 1])))
  rn <- rownames(samp[[1]]$latent)
  gi <- function(tag) which(rn == paste0(tag, ":1"))
  b_int <- L[gi("(Intercept)"), ]; b_wind <- L[gi("wind_z"), ]
  temp_nodes <- L[grep("^temp_grp:", rn), , drop = FALSE]
  zt_nodes   <- L[grep("^zt_grp:", rn),   , drop = FALSE]
  woy_nodes  <- L[grep("^woy:", rn),      , drop = FALSE]
  woy_ids    <- suppressWarnings(as.integer(sub("^woy:", "", rownames(woy_nodes))))  # LFO: week -> row by ID
  yr_nodes   <- L[grep("^yr_idx:", rn),   , drop = FALSE]
  b_rhdm <- if (length(gi("rh_dm_z")) == 1L) L[gi("rh_dm_z"), ] else rep(0, ncol(L))
  b_rhmo <- if (length(gi("rh_monthly_z")) == 1L) L[gi("rh_monthly_z"), ] else rep(0, ncol(L))

  all_dates <- sort(unique(df$date))
  chunks <- split(all_dates, ceiling(seq_along(all_dates) / chunk_days))
  out <- vector("list", length(chunks))
  for (j in seq_along(chunks)) {
    idx <- which(df$date %in% chunks[[j]]); s <- df[idx, , drop = FALSE]; nr <- nrow(s)
    mu_int <- predict_st_inla(st_model_inla, s, level_year = level_year)$st_hourly_pred
    obs_var_h <- mu_int + mu_int^2 / meta$nb_size
    woy_row <- match(s$woy, woy_ids)                                   # LFO: week -> node row by ID
    woy_contrib <- matrix(0, nr, ncol(L)); okw <- !is.na(woy_row)
    if (any(okw)) woy_contrib[okw, ] <- woy_nodes[woy_row[okw], , drop = FALSE]
    eta <- outer(rep(1, nr), b_int) + outer(s$wind_z, b_wind) +
      temp_nodes[s$temp_idx, , drop = FALSE] + zt_nodes[s$zt_idx, , drop = FALSE] +
      woy_contrib +
      (if (nrow(yr_nodes)) yr_nodes[s$yr_idx, , drop = FALSE] else matrix(0, nr, ncol(L))) +  # LFO: guard no-yr
      outer(s$rh_dm_z, b_rhdm) + outer(s$rh_monthly_z, b_rhmo) +
      matrix(s$logp, nr, ndraws)
    mu <- exp(eta)
    trap_day <- interaction(s$trap_ID, s$date, drop = TRUE, sep = "__")
    td_int <- rowsum(mu_int, group = trap_day, reorder = FALSE)
    td_ov  <- rowsum(obs_var_h, group = trap_day, reorder = FALSE)
    td <- rowsum(mu, group = trap_day, reorder = FALSE)
    td_dates <- lubridate::as_date(sub(".*__", "", rownames(td)))
    dfac <- factor(td_dates)
    dt_int <- as.numeric(rowsum(td_int, group = dfac, reorder = FALSE))
    dt_ov  <- as.numeric(rowsum(td_ov, group = dfac, reorder = FALSE))
    date_total <- rowsum(td, group = dfac, reorder = FALSE)
    n_traps <- as.numeric(table(dfac))
    epr_var_total <- apply(date_total, 1, stats::var)
    epr_var_mean  <- apply(date_total / n_traps, 1, stats::var)
    out[[j]] <- tibble::tibble(
      date = lubridate::as_date(levels(dfac)),
      st_daily_mean = dt_int / n_traps, st_daily_mean_sd = sqrt(epr_var_mean),
      st_daily_total = dt_int, st_daily_total_sd = sqrt(epr_var_total),
      st_daily_mean_pp = dt_int / n_traps, st_daily_mean_pp_sd = sqrt(epr_var_mean + dt_ov / n_traps^2),
      st_daily_total_pp = dt_int, st_daily_total_pp_sd = sqrt(epr_var_total + dt_ov)
    )
  }
  dplyr::bind_rows(out)
}
