#' The smart-trap model: an hourly negative-binomial model fitted with INLA
#'
#' One row per trap-hour; the response is the number of insects that the device classified as
#' female Aedes during the hour (aedes_female). The log of the mean is the sum of
#'   an intercept;
#'   linear terms on standardised covariates: same-hour wind speed, the daily mean of relative
#'     humidity and its mean over the preceding 30 days;
#'   a second-order random-walk (RW2) smooth of same-hour temperature;
#'   a cyclic RW2 smooth of the time of day in zeitgeber hours (zt24_mid);
#'   a cyclic RW2 smooth of the week of the year: the seasonal shape, the same in every year;
#'   an exchangeable (iid) intercept for each trap, and one for each trap in each calendar year;
#'   an offset, which is zero under the cadence rule that the article uses: every trap-hour of
#'     the fit is then one full hour of operation (see .st_apply_pulse_rule()).
#'
#' The trap intercept absorbs the large differences in catch rate between traps (about
#' sevenfold). A model of the summed catch of whichever traps are running cannot do that: its
#' level depends on which traps contribute, and that changes as devices are installed and
#' retired. With one row per trap-hour and a trap intercept, the devices installed from 2025 can
#' be included (their exact locations do not matter here: the model is not spatial and the
#' weather is a single citywide series). The trap-by-year intercept absorbs the differences in a
#' trap's catch rate from one year to another. Both are nuisance terms. Predictions are
#' reconstructed from the fixed effects and the smooths alone, that is, for the
#' population-average trap: this gives a daily index of activity that does not depend on which
#' traps are running and that has no year-specific level, so that predicted seasons differ only
#' through the weather. The trap intercept is left out of the model when the data hold a single
#' trap (a citywide aggregate series).
#'
#' The fit takes less than a minute, and predictions are fast because they are reconstructed
#' from the fitted components.

#' Daily citywide humidity from hourly ERA5-Land weather: the daily mean of relative humidity
#' (rh_dm) and its trailing 30-day mean (rh_monthly), on a complete daily grid. Same-hour
#' humidity carries no signal (it is absorbed by the temperature and time-of-day smooths);
#' humidity has its effect at the daily scale, with opposite signs at the two timescales: daily-mean
#' humidity suppresses same-day flight, and the monthly mean favours breeding and the persistence
#' of water. Relative humidity is derived from 2 m air temperature and dewpoint temperature (the
#' Magnus approximation). Returns data.frame(date, rh_dm, rh_monthly).
.st_daily_rh_features <- function(era5_hourly, monthly_len = 30L) {
  e <- as.data.frame(era5_hourly)
  tcol <- if ("time_utc" %in% names(e)) "time_utc" else if ("date_hour_utc" %in% names(e)) "date_hour_utc" else stop(".st_daily_rh_features(): no time column in era5_hourly")
  if (!all(c("t2m", "d2m") %in% names(e))) stop(".st_daily_rh_features(): era5_hourly missing t2m/d2m")
  es <- function(Tc) 6.112 * exp(17.67 * Tc / (Tc + 243.5))
  e$.rh <- pmin(100, pmax(0, 100 * es(e$d2m - 273.15) / es(e$t2m - 273.15)))
  e$.d <- lubridate::as_date(e[[tcol]])
  pd <- stats::aggregate(list(rh_dm = e$.rh), by = list(date = e$.d), FUN = function(x) mean(x, na.rm = TRUE))
  pd <- pd[order(pd$date), ]
  grid <- data.frame(date = seq(min(pd$date), max(pd$date), by = "day"))
  grid$rh_dm <- pd$rh_dm[match(grid$date, pd$date)]
  if (anyNA(grid$rh_dm)) grid$rh_dm[is.na(grid$rh_dm)] <- mean(grid$rh_dm, na.rm = TRUE)
  grid$rh_monthly <- RcppRoll::roll_meanr(grid$rh_dm, monthly_len)
  grid[, c("date", "rh_dm", "rh_monthly")]
}

#' The same two humidity series for forecast dates, from hourly forecast weather. The 30-day
#' window is started with the observed daily humidity stored in the model (`obs_rh`), so that the
#' monthly mean is defined from the first day of the forecast. Returns
#' data.frame(date, rh_dm, rh_monthly).
.st_forecast_rh_features <- function(obs_rh, fc_hourly, monthly_len = 30L) {
  fc <- .st_daily_rh_features(fc_hourly, monthly_len = monthly_len)[, c("date", "rh_dm")]
  init <- min(fc$date)
  obs <- obs_rh[obs_rh$date < init, c("date", "rh_dm"), drop = FALSE]
  comb <- rbind(as.data.frame(obs), as.data.frame(fc))
  comb <- comb[order(comb$date), , drop = FALSE]; comb <- comb[!duplicated(comb$date), , drop = FALSE]
  full <- data.frame(date = seq(min(comb$date), max(comb$date), by = "day"))
  full$rh_dm <- comb$rh_dm[match(full$date, comb$date)]
  if (anyNA(full$rh_dm)) full$rh_dm[is.na(full$rh_dm)] <- mean(full$rh_dm, na.rm = TRUE)
  full$rh_monthly <- RcppRoll::roll_meanr(full$rh_dm, monthly_len)
  full[, c("date", "rh_dm", "rh_monthly")]
}

#' The columns of the trap-hour table that the smart-trap fit uses; a trap-hour enters the fit
#' when these are complete. Humidity does not come from this table: the daily and 30-day
#' humidity terms are computed from the full ERA5-Land record (.st_daily_rh_features()), so they
#' are defined from the first trap-hour on. The list holds no column that the formula does not
#' use, because the complete-case filter would drop trap-hours for a gap in it: a lagged
#' covariate built from the weather attached to the trap-hours, for example, is missing for up to
#' three weeks after the network's record starts or resumes.
#' tests/testthat/test-st-fit-columns.R checks the list against the formula.
ST_FIT_COLUMNS <- c("aedes_female", "test_pulse", "temp_2m_c", "windspeed", "zt24_mid", "date_local", "trap_ID")

#' Fit the smart-trap model (described at the top of this file).
#'
#' @param st_hourly_model_data One row per trap-hour, with the columns in
#'   ST_FIT_COLUMNS (aedes_female, test_pulse, temp_2m_c, windspeed, zt24_mid,
#'   date_local, trap_ID).
#' @param era5_hourly Hourly ERA5-Land weather, from which the two humidity terms are computed.
#'   Without it the model has no humidity terms.
#' @param n_temp,n_zt Number of groups for the temperature and time-of-day smooths.
#' @param min_test_pulse Used only without `cadence` (the threshold rule): hours with fewer
#'   pulses than this are dropped. The devices installed from 2025 send one pulse an hour, so
#'   the default of 2 discards most of their hours.
#' @param cadence The table that st_device_cadence() returns. With it the cadence rule applies,
#'   as in the article: a trap-hour is kept when the device sent its full complement of pulses,
#'   and the offset is zero.
#' @param merge_renames Merge two identifiers that may be renamed devices into their parents
#'   (see .st_merge_renames()). FALSE by default and in the article.
#' @param year_term How differences between years are handled: "trap_year" (the default, an
#'   intercept for each trap in each year, left out of predictions), "rw1" (a citywide level
#'   that follows a random walk across years and enters predictions) or "none". See the comment
#'   on year terms in the body.
#' @return A list: `fit` (the inla object) and `meta` (the standardising constants, the fitted
#'   smooths and intercepts as tables, the humidity lookup, the pulse rule and the other settings
#'   that the prediction functions read).
make_st_model_inla <- function(st_hourly_model_data, era5_hourly = NULL, n_temp = 30L, n_zt = 24L,
                               min_test_pulse = 2, cadence = NULL, merge_renames = FALSE,
                               year_term = c("trap_year", "rw1", "none")) {
  year_term <- match.arg(year_term)
  needed <- ST_FIT_COLUMNS
  df <- as.data.frame(st_hourly_model_data)
  miss <- setdiff(needed, names(df)); if (length(miss)) stop("ST INLA: missing cols ", paste(miss, collapse = ", "))
  # .st_apply_pulse_rule() decides which trap-hours enter the fit, and the offset. With `cadence`
  # (the article's model) a trap-hour is kept when the device sent its full complement of test
  # pulses, that is, when it was operating for the whole hour, and the offset is zero. Without
  # it, hours with at least `min_test_pulse` pulses are kept and the offset is log(test_pulse);
  # that rule discards most hours of the devices installed from 2025, which send one pulse an
  # hour. Under either rule there is a warning when more than a quarter of a year's hours go.
  df <- .st_apply_pulse_rule(df, min_test_pulse = min_test_pulse, cadence = cadence,
                             merge_renames = merge_renames, what = "ST model")
  df <- df[stats::complete.cases(df[, needed]), , drop = FALSE]

  # Wind speed is standardised. The temperature and time-of-day smooths are random walks over
  # grouped values of the covariate (INLA::inla.group()): `n_temp` and `n_zt` groups.
  sc <- function(x) list(mu = mean(x), sd = stats::sd(x))
  s_wind <- sc(df$windspeed)
  df$wind_z <- (df$windspeed - s_wind$mu) / s_wind$sd
  df$temp_grp <- INLA::inla.group(df$temp_2m_c, n = n_temp)
  df$zt_grp <- INLA::inla.group(df$zt24_mid, n = n_zt)
  # logpulse (the offset) is set by .st_apply_pulse_rule(): log(test_pulse) under the
  # threshold rule, 0 under the per-device cadence rule (an operating hour is an hour).

  # Temporal structure that is not weather.
  #   - woy: a cyclic RW2 over the week of the year (ISO week, with week 53 counted as week 52),
  #     the seasonal shape (photoperiod, phenology); it repeats each year.
  # Year terms. `year_term` chooses how differences between years are handled:
  #   "trap_year" (default)  an intercept for each device in each year, f(ty_idx, iid): a nuisance
  #                term that keeps device-specific years out of the weather and seasonal curves.
  #                Like the device intercept it is left out of every prediction, so the citywide
  #                signal has no year level: seasons differ only by their weather.
  #   "rw1"        a citywide level that follows a first-order random walk across years,
  #                f(yr_idx, rw1), and enters predictions. Such a level does not measure the size
  #                of a season: it is the mean over a few devices of year-to-year changes that
  #                disagree with each other, it rests on little in a year with few devices or few
  #                months of record, and early in a year it is set by a handful of winter catches
  #                and carried into the summer. It is kept so that the two forms can be compared.
  #   "none"       neither (for comparison only: the humidity and wind coefficients then drift).
  df$.date <- lubridate::as_date(df$date_local)
  df$woy <- pmin(lubridate::isoweek(df$.date), 52L)
  year_levels <- sort(unique(lubridate::year(df$.date)))
  df$yr_idx <- match(lubridate::year(df$.date), year_levels)

  # Humidity, at the daily scale (same-hour humidity adds nothing once the temperature and
  # time-of-day smooths are in the model). Two linear terms with opposite signs:
  #   - rh_dm (daily-mean relative humidity): fewer flights on wet, overcast days (-);
  #   - rh_monthly (mean over the preceding 30 days): sustained moisture favours breeding (+).
  # Both are derived from the full weather record rather than from the trap-hours, whose dates
  # have gaps, and both can be computed from forecast weather. Without `era5_hourly` the model
  # has no humidity terms. A trap-hour without a value takes the median of the others.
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

  # Trap random intercept: only when the data hold more than one trap (a citywide aggregate
  # series has one).
  trap_levels <- sort(unique(as.character(df$trap_ID)))
  df$trap_idx <- match(as.character(df$trap_ID), trap_levels)
  use_trap_ri <- length(trap_levels) > 1L
  # Device-by-year intercept: only with a device intercept, and only if some device has more than
  # one year (otherwise it would duplicate the device intercept).
  ty <- .st_trap_year_index(df$trap_ID, df$.date)
  df$ty_idx <- ty$idx
  use_trap_year <- identical(year_term, "trap_year") && use_trap_ri && length(ty$levels) > length(trap_levels)
  use_yr <- identical(year_term, "rw1")

  # Priors. The standard deviation of every smooth and random intercept has a
  # penalised-complexity prior (`pc.prec` with `param = c(1, 0.01)`): P(sd > 1) = 0.01, on the log
  # scale of the mean. `scale.model = TRUE` scales the structure matrix of a random walk so that
  # the geometric mean of its marginal variances is one; the prior then means the same thing for
  # every term. Each smooth is constrained to sum to zero. No prior is set for the intercept, the
  # linear coefficients or the size parameter of the negative binomial, which keep INLA's
  # defaults.
  pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
  rhs <- paste(
    "wind_z",
    "+ f(temp_grp, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc)",
    "+ f(zt_grp, model = 'rw2', cyclic = TRUE, scale.model = TRUE, constr = TRUE, hyper = pc)",
    "+ f(woy, model = 'rw2', cyclic = TRUE, scale.model = TRUE, constr = TRUE, hyper = pc)"
  )
  if (use_yr) rhs <- paste(rhs, "+ f(yr_idx, model = 'rw1', scale.model = TRUE, constr = TRUE, hyper = pc)")
  if (use_trap_ri) rhs <- paste(rhs, "+ f(trap_idx, model = 'iid', hyper = pc)")
  if (use_trap_year) rhs <- paste(rhs, "+ f(ty_idx, model = 'iid', hyper = pc)")
  if (use_rh) rhs <- paste(rhs, "+ rh_dm_z + rh_monthly_z")
  form <- stats::as.formula(paste("aedes_female ~", rhs))

  # Negative-binomial likelihood with a log link, and the offset set by the pulse rule.
  # `config = TRUE` keeps what inla.posterior.sample() needs: the uncertainty of the daily signal
  # comes from joint draws (make_sts_hourly_daily_preds_from_inla()).
  fit <- INLA::inla(form, family = "nbinomial", data = df, offset = df$logpulse,
                    control.compute = list(waic = TRUE, dic = TRUE, config = TRUE),
                    control.predictor = list(compute = FALSE))

  trap_ri <- if (use_trap_ri) {
    r <- fit$summary.random$trap_idx
    data.frame(trap_ID = trap_levels[r$ID], mean = r$mean, sd = r$sd,
               lo = r$`0.025quant`, hi = r$`0.975quant`, stringsAsFactors = FALSE)
  } else NULL
  trap_year_ri <- if (use_trap_year) .st_trap_year_table(fit$summary.random$ty_idx, ty$levels) else NULL

  list(fit = fit,
       meta = list(scalers = list(wind = s_wind, rh_dm = s_rhdm, rh_monthly = s_rhmo),
                   # threshold rule: mean pulses per kept trap-hour (the offset's reference);
                   # cadence rule: one operating trap-hour (offset 0); citywide grids carry
                   # trap-equivalents in test_pulse instead (see .st_effort_offset()).
                   test_pulse_ref = if (identical(attr(df, "pulse_rule"), "cadence")) 1 else mean(df$test_pulse, na.rm = TRUE),
                   pulse_rule = attr(df, "pulse_rule"),
                   cadence = if (is.null(cadence)) NULL else as.data.frame(cadence),
                   merge_renames = isTRUE(merge_renames),
                   temp_smooth = fit$summary.random$temp_grp[, c("ID", "mean", "sd")],
                   zt_smooth = fit$summary.random$zt_grp[, c("ID", "mean", "sd")],
                   woy_smooth = fit$summary.random$woy[, c("ID", "mean", "sd")],
                   yr_smooth = if (use_yr) fit$summary.random$yr_idx[, c("ID", "mean", "sd")] else NULL,
                   year_levels = year_levels,
                   year_term = year_term,
                   trap_year_ri = trap_year_ri,
                   rh_lookup = rh_lookup,
                   trap_ri = trap_ri,
                   trap_levels = trap_levels,
                   nb_size = fit$summary.hyperpar[1, "mean"],
                   waic = fit$waic$waic))
}

#' Index of the device-by-year intercept: one level per (device, calendar year) with trap-hours.
#' @return list(idx = integer index per row, levels = "<trap_ID>__<year>" in index order).
.st_trap_year_index <- function(trap_ID, date) {
  lab <- paste(as.character(trap_ID), lubridate::year(lubridate::as_date(date)), sep = "__")
  lv <- sort(unique(lab))
  list(idx = match(lab, lv), levels = lv)
}

#' The fitted device-by-year intercepts as a table (trap_ID, year, mean, sd, lo, hi), kept in the
#' model's `meta`.
.st_trap_year_table <- function(sr, levels) {
  lab <- levels[sr$ID]
  data.frame(trap_ID = sub("__[0-9]{4}$", "", lab), year = as.integer(sub("^.*__", "", lab)),
             mean = sr$mean, sd = sr$sd, lo = sr$`0.025quant`, hi = sr$`0.975quant`, stringsAsFactors = FALSE)
}

#' Does this smart-trap fit carry a citywide year level that predictions use (a fit made with
#' `year_term = "rw1"`)?
st_model_has_year_level <- function(st_model_inla) !is.null(st_model_inla$meta$yr_smooth)

#' The expected hourly count of the smart-trap model at arbitrary hours, at the posterior means
#' of its components.
#'
#' The prediction is for the population-average trap: the trap and trap-by-year intercepts are
#' not added. `newdata` needs temp_2m_c, windspeed and zt24_mid; a date column (date_local, date
#' or date_hour_local) for the week-of-year and humidity terms; and, for the offset, test_pulse
#' (see .st_effort_offset()). Returns `newdata` with `st_hourly_pred` (the expected count) and
#' `st_hourly_log_sd` (an approximate standard deviation of the log mean: the marginal standard
#' deviations of the intercept, the smooths and the humidity terms, combined as if independent).
#' `level_year` matters only for a fit with a citywide year level: dates after that year take
#' that year's level.
predict_st_inla <- function(st_model_inla, newdata, level_year = NULL) {
  fit <- st_model_inla$fit; meta <- st_model_inla$meta; nd <- as.data.frame(newdata)
  fx <- fit$summary.fixed
  wind_z <- (nd$windspeed - meta$scalers$wind$mu) / meta$scalers$wind$sd

  # The smooths are interpolated linearly between their nodes; beyond the range of the
  # temperature nodes the nearest node's value is used. For the time of day the table is wrapped
  # around the 0 to 24 cycle.
  ts <- meta$temp_smooth; zs <- meta$zt_smooth
  zt_x <- c(zs$ID - 24, zs$ID, zs$ID + 24); zt_y <- rep(zs$mean, 3); zt_ysd <- rep(zs$sd, 3)
  temp_eff <- stats::approx(ts$ID, ts$mean, xout = nd$temp_2m_c, rule = 2)$y
  zt_eff   <- stats::approx(zt_x, zt_y, xout = nd$zt24_mid, rule = 2)$y
  temp_sd  <- stats::approx(ts$ID, ts$sd, xout = nd$temp_2m_c, rule = 2)$y
  zt_sd    <- stats::approx(zt_x, zt_ysd, xout = nd$zt24_mid, rule = 2)$y

  # Seasonal effect (cyclic week of year), found from the date; it repeats each year, and it is 0
  # if there is no date. The model has no citywide year level (meta$yr_smooth is NULL) and nothing
  # year-specific enters a prediction; the second block below serves only fits made with
  # `year_term = "rw1"`.
  dcol <- if (!is.null(nd$date_local)) nd$date_local else if (!is.null(nd$date)) nd$date
          else if (!is.null(nd$date_hour_local)) nd$date_hour_local else NULL
  woy_eff <- 0; woy_sd <- 0; yr_eff <- 0; yr_sd <- 0
  if (!is.null(dcol) && !is.null(meta$woy_smooth)) {
    dts  <- lubridate::as_date(dcol)
    woy  <- pmin(lubridate::isoweek(dts), 52L)
    ws   <- meta$woy_smooth; wi <- match(woy, ws$ID)
    woy_eff <- ws$mean[wi]; woy_eff[is.na(woy_eff)] <- 0
    woy_sd  <- ws$sd[wi];   woy_sd[is.na(woy_sd)] <- 0
  }
  if (!is.null(dcol) && !is.null(meta$yr_smooth)) {
    # `year_term = "rw1"` fits: the citywide year level. A year after the last fitted one takes
    # the last fitted year's level (the one-step forecast of a first-order random walk).
    dts  <- lubridate::as_date(dcol)
    yl   <- meta$year_levels; yi <- match(lubridate::year(dts), yl)
    yi[is.na(yi) & lubridate::year(dts) > max(yl)] <- length(yl)  # a later year: the last level
    if (!is.null(level_year)) {
      .li <- if (as.integer(level_year) < min(yl)) 1L else max(which(yl <= as.integer(level_year)))
      yi <- pmin(yi, .li)   # hold at the last fully known year
    }
    yi[is.na(yi)] <- 1L                                            # a year before the first: the first level
    ys   <- meta$yr_smooth
    yr_eff <- ys$mean[yi]; yr_sd <- ys$sd[yi]
  }

  # Humidity at the daily scale: daily-mean relative humidity (-) and its 30-day mean (+). The
  # columns rh_dm and rh_monthly of `newdata` are used if present (forecast weather); otherwise
  # the values are looked up by date in the table stored with the model. A missing value takes
  # the training mean (z = 0).
  rh_eff <- 0; rh_sd2 <- 0
  if (!is.null(meta$scalers$rh_dm) && "rh_dm_z" %in% rownames(fx)) {
    getcol <- function(nm, lk) {
      if (!is.null(nd[[nm]])) nd[[nm]]
      else if (!is.null(dcol) && !is.null(meta$rh_lookup))
        meta$rh_lookup[[lk]][match(lubridate::as_date(dcol), meta$rh_lookup$date)]
      else NULL
    }
    rdm <- getcol("rh_dm", "rh_dm"); rmo <- getcol("rh_monthly", "rh_monthly")
    if (!is.null(rdm)) {
      sdm <- meta$scalers$rh_dm; rdm[is.na(rdm)] <- sdm$mu; zdm <- (rdm - sdm$mu) / sdm$sd
      rh_eff <- rh_eff + fx["rh_dm_z", "mean"] * zdm; rh_sd2 <- rh_sd2 + (abs(zdm) * fx["rh_dm_z", "sd"])^2
    }
    if (!is.null(rmo)) {
      smo <- meta$scalers$rh_monthly; rmo[is.na(rmo)] <- smo$mu; zmo <- (rmo - smo$mu) / smo$sd
      rh_eff <- rh_eff + fx["rh_monthly_z", "mean"] * zmo; rh_sd2 <- rh_sd2 + (abs(zmo) * fx["rh_monthly_z", "sd"])^2
    }
  }

  eta <- fx["(Intercept)", "mean"] +
    fx["wind_z", "mean"] * wind_z +
    temp_eff + zt_eff + woy_eff + yr_eff + rh_eff
  eta <- eta + .st_effort_offset(meta, nd)

  nd$st_hourly_pred <- exp(eta)
  nd$st_hourly_log_sd <- sqrt(temp_sd^2 + zt_sd^2 + woy_sd^2 + yr_sd^2 + rh_sd2 + fx["(Intercept)", "sd"]^2)
  nd
}

# Index of the nearest node, among the sorted nodes (maps a covariate value to its inla.group() node).
.st_nearest_idx <- function(x, nodes) {
  nodes <- sort(nodes)
  mids <- (nodes[-1] + nodes[-length(nodes)]) / 2
  pmin(pmax(findInterval(x, mids) + 1L, 1L), length(nodes))
}

#' The daily citywide signal of the smart-trap model: what
#' make_sts_hourly_daily_preds_from_hourly_fit() calls when the model is an INLA fit.
#'
#' Predicts the model on an hourly grid and aggregates to expected daily totals and means, with
#' the posterior uncertainty of the model's parameters. The central values are sums of
#' predict_st_inla() (the posterior means of the components, interpolated between the nodes of
#' the smooths). Their standard deviations come from joint posterior draws
#' (inla_sample_seeded()), in which each hour takes the nearest node of each smooth. Returns one
#' row per date:
#'   st_daily_total, st_daily_total_sd  the expected catch summed over the day's rows, and its
#'                                      standard deviation;
#'   st_daily_mean, st_daily_mean_sd    the same per trap identifier present on that day;
#'   the same four with suffix _pp      the same means, with the negative-binomial observation
#'                                      variance added to the variance.
#' The first four are the columns that make_D_mod_df_M10_with_sts_hourly_predictive() reads with
#' `uncertainty_source = "epred"`: st_daily_total becomes st_hr_total_pp, the citywide signal
#' that the Mosquito Alert model takes as a covariate.
make_sts_hourly_daily_preds_from_inla <- function(st_model_inla, hourly_data,
                                                  ndraws = 200L, chunk_days = 60L, seed = 20260120L,
                                                  level_year = NULL) {
  fit <- st_model_inla$fit; meta <- st_model_inla$meta
  df <- as.data.frame(hourly_data)
  if (!"date_local" %in% names(df)) {
    if ("date_hour_local" %in% names(df)) df$date_local <- lubridate::as_date(df$date_hour_local)
    else stop("hourly_data must include date_local or date_hour_local")
  }
  if (!"trap_ID" %in% names(df)) df$trap_ID <- "citywide"
  df$date <- lubridate::as_date(df$date_local); df$trap_ID <- as.character(df$trap_ID)
  # drop the rows with a missing predictor
  pcols <- intersect(c("temp_2m_c", "windspeed", "zt24_mid"), names(df))
  df <- df[stats::complete.cases(df[, pcols, drop = FALSE]), , drop = FALSE]
  df$zt24_mid <- df$zt24_mid %% 24

  sc <- meta$scalers
  df$wind_z <- (df$windspeed - sc$wind$mu) / sc$wind$sd
  df$logp <- .st_effort_offset(meta, df)
  df$temp_idx <- .st_nearest_idx(df$temp_2m_c, meta$temp_smooth$ID)
  df$zt_idx   <- .st_nearest_idx(df$zt24_mid, meta$zt_smooth$ID)
  # Week-of-year and year indices, to look up the sampled nodes. The year index is used only by a
  # fit with a citywide year level (`year_term = "rw1"`): a year after the last fitted one takes
  # the last fitted year's level, a year before the first takes the first.
  df$woy <- pmin(lubridate::isoweek(df$date), 52L)
  .yl <- meta$year_levels; .yi <- match(lubridate::year(df$date), .yl)
  .yi[is.na(.yi) & lubridate::year(df$date) > max(.yl)] <- length(.yl)
  if (!is.null(level_year)) {
    # hold the year level at the last fully known year, so that a prediction for a year does
    # not use a level fitted to that year's own catches (see st_citywide_daily_signal())
    .li <- if (as.integer(level_year) < min(.yl)) 1L else max(which(.yl <= as.integer(level_year)))
    .yi <- pmin(.yi, .li)
  }
  .yi[is.na(.yi)] <- 1L
  df$yr_idx <- .yi
  # Humidity for the draws, standardised: the columns rh_dm and rh_monthly of `hourly_data` if
  # present (forecast weather), otherwise the observed values by date.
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
  L  <- vapply(samp, function(s) s$latent[, 1], numeric(length(samp[[1]]$latent[, 1])))  # n_latent x draws
  rn <- rownames(samp[[1]]$latent)
  gi <- function(tag) which(rn == paste0(tag, ":1"))
  b_int <- L[gi("(Intercept)"), ]; b_wind <- L[gi("wind_z"), ]
  temp_nodes <- L[grep("^temp_grp:", rn), , drop = FALSE]   # nodes x draws (ordered by node value)
  zt_nodes   <- L[grep("^zt_grp:", rn),   , drop = FALSE]   # nodes x draws
  woy_nodes  <- L[grep("^woy:", rn),      , drop = FALSE]   # weeks x draws (in week order)
  yr_nodes   <- L[grep("^yr_idx:", rn),   , drop = FALSE]   # years x draws (in year order)
  b_rhdm <- if (length(gi("rh_dm_z")) == 1L) L[gi("rh_dm_z"), ] else rep(0, ncol(L))
  b_rhmo <- if (length(gi("rh_monthly_z")) == 1L) L[gi("rh_monthly_z"), ] else rep(0, ncol(L))

  all_dates <- sort(unique(df$date))
  chunks <- split(all_dates, ceiling(seq_along(all_dates) / chunk_days))
  out <- vector("list", length(chunks))
  for (j in seq_along(chunks)) {
    idx <- which(df$date %in% chunks[[j]]); s <- df[idx, , drop = FALSE]; nr <- nrow(s)
    # mu_int: the hourly mean at the posterior means, interpolated between nodes (the central value)
    mu_int <- predict_st_inla(st_model_inla, s, level_year = level_year)$st_hourly_pred
    obs_var_h <- mu_int + mu_int^2 / meta$nb_size                    # negative-binomial variance of each hour
    eta <- outer(rep(1, nr), b_int) + outer(s$wind_z, b_wind) +
      temp_nodes[s$temp_idx, , drop = FALSE] + zt_nodes[s$zt_idx, , drop = FALSE] +
      woy_nodes[s$woy, , drop = FALSE] +
      (if (nrow(yr_nodes)) yr_nodes[s$yr_idx, , drop = FALSE] else matrix(0, nr, ncol(L))) +   # zero without a year level
      outer(s$rh_dm_z, b_rhdm) + outer(s$rh_monthly_z, b_rhmo) +
      matrix(s$logp, nr, ndraws)
    mu <- exp(eta)                                                   # rows x draws (for the uncertainty only)
    trap_day <- interaction(s$trap_ID, s$date, drop = TRUE, sep = "__")
    td_int <- rowsum(mu_int, group = trap_day, reorder = FALSE)      # trap_day x 1 (interpolated mean)
    td_ov  <- rowsum(obs_var_h, group = trap_day, reorder = FALSE)
    td <- rowsum(mu, group = trap_day, reorder = FALSE)              # trap_day x draws
    td_dates <- lubridate::as_date(sub(".*__", "", rownames(td)))
    dfac <- factor(td_dates)
    dt_int <- as.numeric(rowsum(td_int, group = dfac, reorder = FALSE))  # date (expected daily total)
    dt_ov  <- as.numeric(rowsum(td_ov, group = dfac, reorder = FALSE))   # date (summed observation variance)
    date_total <- rowsum(td, group = dfac, reorder = FALSE)          # date x draws
    n_traps <- as.numeric(table(dfac))
    epr_var_total <- apply(date_total, 1, stats::var)
    epr_var_mean  <- apply(date_total / n_traps, 1, stats::var)
    out[[j]] <- tibble::tibble(
      date = lubridate::as_date(levels(dfac)),
      st_daily_mean = dt_int / n_traps, st_daily_mean_sd = sqrt(epr_var_mean),
      st_daily_total = dt_int, st_daily_total_sd = sqrt(epr_var_total),
      # posterior predictive: the same means, with the negative-binomial observation variance added
      st_daily_mean_pp = dt_int / n_traps, st_daily_mean_pp_sd = sqrt(epr_var_mean + dt_ov / n_traps^2),
      st_daily_total_pp = dt_int, st_daily_total_pp_sd = sqrt(epr_var_total + dt_ov)
    )
  }
  dplyr::bind_rows(out)
}


#' The test-pulse cadence of each device.
#'
#' Each smart trap sends a test pulse at a fixed interval, which is a property of its hardware
#' generation: every 30 minutes (2 pulses per hour) on the five devices installed in 2020-2021,
#' every 60 minutes (1 per hour) on every device first seen from April 2025 on. No device
#' changes cadence within its record. `cadence` is the device's modal number of pulses per hour
#' over its whole record, among the hours with at least one pulse. A cadence by month would be
#' wrong: one of the earlier devices has three winter months in which most hours carry a single
#' pulse, and those hours of partial operation (on such a device an hour with one pulse catches
#' about a third of an hour with two) must stay excluded, which a cadence of 2 over the whole
#' record ensures.
#'
#' Warns when the modal pulse count of a device in an in-season month (`months`; only months
#' with at least `min_hours` hours with pulses) differs from its cadence, so that a change of
#' firmware or hardware is noticed rather than absorbed silently.
#'
#' @return data.frame: trap_ID, cadence, n_hours, share_operating (hours with
#'   pulses >= cadence), first_seen, last_seen, warn_months.
st_device_cadence <- function(st_hourly_model_data, months = 4:10, min_hours = 24L) {
  df <- as.data.frame(st_hourly_model_data)
  need <- c("trap_ID", "test_pulse", "date_local")
  miss <- setdiff(need, names(df)); if (length(miss)) stop("st_device_cadence(): missing ", paste(miss, collapse = ", "))
  tp <- as.numeric(df$test_pulse); id <- as.character(df$trap_ID); d <- lubridate::as_date(df$date_local)
  mode1 <- function(x) { x <- x[is.finite(x) & x >= 1]; if (!length(x)) return(NA_integer_)
    as.integer(names(which.max(table(x)))) }
  sp <- split(seq_along(tp), id)
  out <- do.call(rbind, lapply(names(sp), function(k) {
    i <- sp[[k]]; cad <- mode1(tp[i])
    data.frame(trap_ID = k, cadence = cad, n_hours = length(i),
               share_operating = if (is.na(cad)) NA_real_ else mean(tp[i] >= cad, na.rm = TRUE),
               first_seen = min(d[i], na.rm = TRUE), last_seen = max(d[i], na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  if (anyNA(out$cadence)) stop("st_device_cadence(): no pulses at all for ", paste(out$trap_ID[is.na(out$cadence)], collapse = ", "))
  # in-season monthly modes against the cadence of the whole record (the key is tab-separated
  # because identifiers contain spaces)
  ins <- lubridate::month(d) %in% months & is.finite(tp) & tp >= 1
  key <- paste(id, format(d, "%Y-%m"), sep = "\t")
  mm <- tapply(tp[ins], key[ins], mode1); nn <- tapply(tp[ins], key[ins], length)
  kid <- sub("\t.*$", "", names(mm)); cad_of <- out$cadence[match(kid, out$trap_ID)]
  mism <- names(mm)[nn >= min_hours & mm != cad_of]
  out$warn_months <- vapply(out$trap_ID, function(k) {
    paste(sub("^.*\t", "", mism[startsWith(mism, paste0(k, "\t"))]), collapse = ",") }, character(1))
  if (length(mism)) warning(sprintf(paste0(
    "st_device_cadence(): the in-season monthly modal pulse count differs from the life-long ",
    "cadence for %s. A firmware or hardware change? Check the device before trusting the pulse rule."),
    paste(unique(sub("\t", " ", mism)), collapse = "; ")), call. = FALSE)
  rownames(out) <- NULL
  out[order(out$first_seen), ]
}

#' Merge into their parents the two identifiers of 2026 that look like renamed devices.
#' Off by default (the callers pass `merge_renames = FALSE`): each of the two starts on the day
#' its parent stops, with the same placeholder coordinates, but that they are the same devices
#' is not confirmed, and the article counts them as separate traps.
.st_merge_renames <- function(trap_ID) {
  id <- as.character(trap_ID)
  id[grepl("^ASPB 6 +\\(Zoo 4x4\\)$", id)] <- "ASPB 6"
  id[grepl("^ASPB 7 +\\(Pedralbes 4x4\\)$", id)] <- "ASPB 7"
  id
}

#' Which trap-hours enter the smart-trap model, and with what offset.
#'
#' Cadence rule (when `cadence` is given; the rule of the article): keep the hours in which
#' `test_pulse` is at least the device's cadence, that is, in which the device sent its full
#' complement of pulses and so was operating for the whole hour, and use offset 0. An operating
#' hour is then an hour on every hardware generation. The pulse count itself is not comparable
#' across generations: a full hour is 2 pulses on the five devices installed in 2020-2021 and
#' 1 pulse on the devices installed from 2025.
#' Threshold rule (when `cadence` is NULL): keep the hours with `test_pulse >= min_test_pulse`
#' and use offset log(test_pulse).
#' Sets the column `logpulse` and the attribute `pulse_rule`. Warns when the rule discards more
#' than a quarter of a year's hours.
.st_apply_pulse_rule <- function(df, min_test_pulse = 2, cadence = NULL, merge_renames = FALSE,
                                 what = "ST model") {
  df <- as.data.frame(df)
  if (isTRUE(merge_renames)) df$trap_ID <- .st_merge_renames(df$trap_ID)
  if (is.null(cadence)) {
    keep <- df$test_pulse >= min_test_pulse; rule <- "threshold"
  } else {
    cadence <- as.data.frame(cadence)
    cad <- cadence$cadence[match(as.character(df$trap_ID), as.character(cadence$trap_ID))]
    if (anyNA(cad)) stop(what, ": no cadence for device(s) ", paste(unique(df$trap_ID[is.na(cad)]), collapse = ", "),
                         " -- rebuild st_device_cadence on the same hourly data")
    keep <- df$test_pulse >= cad; rule <- "cadence"
  }
  keep[is.na(keep)] <- FALSE
  if (nrow(df)) {
    .yr <- format(as.Date(df$date_local), "%Y")
    .drop <- tapply(!keep, .yr, mean)
    .bad <- .drop[is.finite(.drop) & .drop > 0.25]
    if (length(.bad)) warning(sprintf(paste0(
      "%s: the %s pulse rule discards more than a quarter of the hours in %s. ",
      "Those traps fire few pulses per hour; the city-wide ST signal for those years ",
      "rests on the remaining traps."), what, rule,
      paste(sprintf("%s (%.0f%%)", names(.bad), 100 * .bad), collapse = ", ")), call. = FALSE)
  }
  df <- df[keep, , drop = FALSE]
  df$logpulse <- if (rule == "cadence") rep(0, nrow(df)) else log(df$test_pulse)
  attr(df, "pulse_rule") <- rule
  df
}

#' Effort offset for predictions of the smart-trap model, under the pulse rule of the fit.
#'
#' Threshold rule: log(test_pulse), or log(test_pulse_ref) when `nd` has no pulse column.
#' Cadence rule: rows of a known device get log(min(1, test_pulse / cadence)), which is 0 for an
#' operating hour, and 0 when no pulse column is supplied. Rows that are not a known device (the
#' citywide prediction grids, whose trap_ID is a label such as "ASPB_1to5_CITY" or "citywide")
#' carry trap-equivalents in `test_pulse` and get log(test_pulse): the citywide signal is then
#' the expected catch of that number of average traps. The pipeline's value is the target
#' seasonal_test_pulse_ref: the mean citywide sum of pulses per hour of the five devices
#' installed in 2020-2021 divided by their cadence, about 3.76.
.st_effort_offset <- function(meta, nd) {
  n <- nrow(nd); has_tp <- "test_pulse" %in% names(nd)
  tp <- if (has_tp) as.numeric(nd$test_pulse) else rep(meta$test_pulse_ref, n)
  tp[!is.finite(tp)] <- meta$test_pulse_ref
  off <- log(pmax(tp, 1e-6))
  if (!identical(meta$pulse_rule, "cadence") || is.null(meta$cadence) || !"trap_ID" %in% names(nd)) return(off)
  id <- as.character(nd$trap_ID)
  if (isTRUE(meta$merge_renames)) id <- .st_merge_renames(id)
  cad <- meta$cadence$cadence[match(id, as.character(meta$cadence$trap_ID))]
  known <- !is.na(cad)
  if (any(known)) {
    e <- if (has_tp) pmin(1, tp[known] / cad[known]) else rep(1, sum(known))
    off[known] <- log(pmax(e, 1e-6))
  }
  off
}
