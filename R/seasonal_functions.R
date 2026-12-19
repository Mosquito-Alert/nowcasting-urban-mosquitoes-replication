# ============================================================================
# Seasonal weather forecasts (ECMWF SEAS5) as input to the smart-trap model, and
# the presence forecasts built from them.
# ----------------------------------------------------------------------------
# The smart-trap model is hourly (a circadian term and a smooth of hourly
# temperature), and a seasonal weather forecast is at best 6-hourly. The
# functions here read a forecast, rebuild an hourly temperature series for each
# ensemble member and day, and pass it through the smart-trap model to obtain
# the daily citywide signal that the Mosquito Alert model takes as its
# covariate. The hourly series is anchored on the forecast's own daily minimum
# and maximum: predicting from a daily mean would bias the model's nonlinear
# response to temperature.
#
# There are two reconstructions. reconstruct_seasonal_hourly_6h() interpolates
# through the forecast's four 6-hourly temperatures and its daily extremes. It
# is the one behind the article's forecasts, because read_seasonal_forecast_wide()
# returns 6-hourly tables only. reconstruct_seasonal_hourly() serves a table
# that has the daily extremes alone: it rescales a diurnal shape, fitted to the
# hourly weather record (ERA5-Land) month by month, to each day's minimum and
# maximum.
#
# The file also holds:
#   - the outlooks for a season in progress: make_seasonal_ma_outlook() builds
#     the presence outlook from one seasonal weather forecast, and
#     make_seasonal_overlay_extra_year() the presence curves of one year (the
#     figure is drawn by make_seasonal_outlook_2026_multi_init_fig() in
#     R/forecast_overlay_functions.R);
#   - the evaluation of presence forecasts by issue month and lead time (the
#     "sweep": run_seasonal_eval_sweep(), run by
#     scripts/run_seasonal_eval_sweep.R), with the figures and the table drawn
#     from it;
#   - the rule that defines the start and end of a season on a daily curve
#     (season_start_end_curve()).
# The article's Materials and Methods describe the design under "Forecasts and
# Their Evaluation" and "Season Timing".
#
# Words used below. A forecast is "as issued" when its models are refit with
# only the records dated before its issue date (the first day of a month;
# `init_month` and `init_date` in the code). An "outlook" is the forecast of a
# season in progress. The "best estimate" is given by the models fit on all
# data and driven by the weather that occurred.
#
# No model carries a year level into a prediction. The arguments
# `persist_st_level` and `level_year` apply only to a smart-trap model object
# that has a citywide year level (one fitted with `year_term = "rw1"`); with the
# models of the article they change nothing.
# ============================================================================

#' Fit a normalised diurnal temperature shape from the hourly weather record.
#'
#' For each day of the record, the position of each hour between the day's
#' extremes, s(h) = (T(h) - Tmin) / (Tmax - Tmin), is averaged within each
#' calendar month (days whose range is 0.5 K or less are left out), and the
#' monthly shape is then rescaled to span [0, 1]. Hours and days are UTC, as in
#' the reconstructed series: the prediction grid derives local time and the
#' circadian covariate (`zt24_mid`) from the timestamp in the same way for the
#' weather record and for a forecast.
#'
#' @param era5_bcn_hourly Hourly weather record (ERA5-Land; needs `time_utc` and
#'   `t2m` in kelvin).
#' @return data.table(month, hour, shape) with shape in [0, 1].
fit_diurnal_temp_shape <- function(era5_bcn_hourly) {
  d <- data.table::as.data.table(era5_bcn_hourly)
  d <- d[!is.na(t2m)]
  d[, `:=`(date = as.Date(time_utc), hour = data.table::hour(time_utc))]
  d[, `:=`(tmin = min(t2m), tmax = max(t2m)), by = date]
  d <- d[is.finite(tmin) & is.finite(tmax) & (tmax - tmin) > 0.5]
  d[, s := (t2m - tmin) / (tmax - tmin)]
  d[, month := data.table::month(date)]
  shape <- d[, .(shape = mean(s, na.rm = TRUE)), by = .(month, hour)]
  # Rescale each month's shape to [0, 1], so that the reconstruction reaches the forecast's
  # daily minimum and maximum exactly.
  shape[, shape := (shape - min(shape)) / (max(shape) - min(shape)), by = month]
  data.table::setkey(shape, month, hour)
  shape[]
}

#' Rebuild an hourly weather series for each ensemble member and forecast day
#' from the daily extremes and the fitted diurnal temperature shape.
#'
#' Temperature: T(h) = Tmin + (Tmax - Tmin) * shape[month, h], in kelvin as in
#' the hourly weather record (the prediction grid converts it to Celsius). The
#' other variables (dewpoint, wind, precipitation) are held at their daily
#' value across the 24 hours. The smart-trap model takes wind as a linear term
#' and humidity as daily and 30-day means, so their course within the day
#' matters far less than that of temperature, which enters through a smooth.
#'
#' @param seasonal_daily One row per ensemble member (`number`) and day (`date`)
#'   with `temp_2m_min_k` and `temp_2m_max_k`, and optionally `dewpoint_2m_k`,
#'   `wind_u10`, `wind_v10` and `total_precipitation`.
#' @param shape Output of fit_diurnal_temp_shape().
#' @return data.table shaped like the hourly weather record (time_utc, t2m, d2m,
#'   u10, v10, tp) with the ensemble member in `number`, ready for the
#'   smart-trap prediction grid.
reconstruct_seasonal_hourly <- function(seasonal_daily, shape) {
  d <- data.table::as.data.table(seasonal_daily)
  need <- c("temp_2m_min_k", "temp_2m_max_k")
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("reconstruct_seasonal_hourly(): missing ", paste(miss, collapse = ", "))
  d[, month := data.table::month(date)]
  # each daily row repeated for the 24 hours of its day
  long <- d[rep(seq_len(.N), each = 24L)]
  long[, hour := rep(0:23, times = nrow(d))]
  long <- merge(long, shape, by = c("month", "hour"), all.x = TRUE)
  long[, t2m := temp_2m_min_k + (temp_2m_max_k - temp_2m_min_k) * shape]
  long[, time_utc := as.POSIXct(date, tz = "UTC") + hour * 3600]
  out <- long[, .(
    number,
    time_utc,
    t2m,
    d2m = if ("dewpoint_2m_k" %in% names(long)) dewpoint_2m_k else NA_real_,
    u10 = if ("wind_u10" %in% names(long)) wind_u10 else NA_real_,
    v10 = if ("wind_v10" %in% names(long)) wind_v10 else NA_real_,
    tp  = if ("total_precipitation" %in% names(long)) total_precipitation else NA_real_
  )]
  data.table::setorder(out, number, time_utc)
  out[]
}

#' Add the humidity covariates of the smart-trap model to an hourly prediction
#' grid: `rh_dm` (daily mean relative humidity) and `rh_monthly` (its 30-day
#' mean). They are computed from the temperature and dewpoint in `era5_like`
#' (an ensemble member's forecast weather, or the weather record), and the
#' 30-day window is seeded with the observed daily humidity stored in the model,
#' so that the 30-day mean is defined from the first forecast day. The grid is
#' returned unchanged if the model has no humidity terms.
.seasonal_grid_add_rh <- function(grid, era5_like, st_model) {
  meta <- st_model$meta
  if (is.null(meta$scalers$rh_dm) || is.null(meta$rh_lookup)) return(grid)
  el <- as.data.frame(era5_like)
  if (!all(c("t2m", "d2m", "time_utc") %in% names(el))) return(grid)
  # The local is named `rhf`, not `rh`: the prediction grid has an `rh` column (hourly relative
  # humidity), and inside data.table's `j` a bare `rh` would resolve to that column instead of
  # this data frame ("$ operator is invalid for atomic vectors").
  rhf <- .st_forecast_rh_features(as.data.frame(meta$rh_lookup)[, c("date", "rh_dm")], el)
  g <- data.table::as.data.table(grid)
  dcol <- if ("date_local" %in% names(g)) "date_local" else if ("date" %in% names(g)) "date" else NULL
  if (is.null(dcol)) return(grid)
  gd <- lubridate::as_date(g[[dcol]])
  g[, rh_dm := rhf$rh_dm[match(gd, rhf$date)]]
  g[, rh_monthly := rhf$rh_monthly[match(gd, rhf$date)]]
  as.data.frame(g)
}

#' Presence outlook from one ensemble seasonal weather forecast.
#'
#' For each ensemble member: rebuild hourly weather from the forecast, predict
#' the smart-trap model on the citywide hourly grid, sum to the daily citywide
#' signal, and convert the signal to a probability of presence at a
#' city-representative baseline. The baseline is the Mosquito Alert model's
#' fixed effects only (intercept, smart-trap signal, and distance to private
#' green space at its training mean), without its random effects. The outlook
#' has two nested sources of spread: across members, the uncertainty of the
#' weather forecast; and, pooled with it, the uncertainty of the Mosquito Alert
#' model. It is on the presence scale: the count model is not applied here.
#'
#' @param seasonal_daily One row per ensemble member and day, as
#'   read_seasonal_subdaily() returns (`number`, `date`, the 6-hourly
#'   temperatures, the daily minimum and maximum, dewpoint and wind).
#' @param era5_bcn_hourly Hourly weather record (ERA5-Land), from which the hours
#'   of the daily extremes (or the diurnal shape) are taken. For an outlook as
#'   issued, pass the record before the issue date.
#' @param st_model The smart-trap model: an as-issued refit (st_model_as_of())
#'   or the model fit on all data (ST_MODEL_MAIN).
#' @param ma_model The Mosquito Alert model: an as-issued refit
#'   (fit_chain_as_of()), which carries its own fixed-effect draws, or
#'   MA_MODEL_MAIN (`$fit` needs config = TRUE).
#' @param n_members Number of ensemble members to use, counted from the first
#'   (Inf = all).
#' @param ndraws_ma Posterior draws of the Mosquito Alert model, drawn once and
#'   used for every member (an as-issued model uses the draws it carries).
#' @param test_pulse_ref Reference sampling effort of the citywide grid (target
#'   `seasonal_test_pulse_ref`).
#' @param dist_green Distance to private green space at which the curve is
#'   evaluated (default: its training mean).
#' @param persist_st_level Applies only to a smart-trap model object with a
#'   citywide year level (see the comment in the body).
#' @param seed Seed of the random draws (R's generator and INLA's posterior sampler).
#' @return list(per_member, combined). `per_member`: data.table(number, date,
#'   ma_prob, st_hr_total_pp), the posterior mean probability and the signal of
#'   each member on each forecast day. `combined`: data.table(date, med, lo, hi,
#'   st_med), the median and the 5% and 95% quantiles of the pooled draws, and
#'   the ensemble-median signal.
make_seasonal_ma_outlook <- function(seasonal_daily, era5_bcn_hourly, st_model, ma_model,
                                     n_members = 51L, ndraws_ma = 500L,
                                     test_pulse_ref = 2, dist_green = NULL, seed = 1L,
                                     persist_st_level = TRUE) {
  set.seed(seed)
  sd <- data.table::as.data.table(seasonal_daily)
  # No model of the article carries a year level into a prediction, so the two settings below
  # change nothing here: `level_year` is ignored and st_level_scale_draws() returns ones. They
  # apply only to a smart-trap model object with a citywide year level (`year_term = "rw1"`).
  # For an as-issued model of that kind, the uncertainty of the outlook year's level enters the
  # total band below; for one fit on all data, the outlook year takes the previous year's level.
  as_issued <- isTRUE(st_model$meta$as_issued)
  level_year <- if (!as_issued && isTRUE(persist_st_level)) as.integer(format(min(sd$date), "%Y")) - 1L else NULL
  level_scale <- if (as_issued) st_level_scale_draws(st_model, as.integer(format(min(sd$date), "%Y")), ndraws_ma, seed = seed) else NULL
  is6h <- all(c("t00", "t06", "t12", "t18") %in% names(sd))
  # Days without daily extremes are dropped here as well, so that the first and last dates of
  # the prediction grid agree with the reconstruction, which drops them too (see
  # reconstruct_seasonal_hourly_6h() for which days these are).
  if (is6h) sd <- sd[is.finite(temp_2m_min_k) & is.finite(temp_2m_max_k)]
  shape <- if (is6h) fit_diurnal_minmax_hours(era5_bcn_hourly) else fit_diurnal_temp_shape(era5_bcn_hourly)
  recon <- if (is6h) reconstruct_seasonal_hourly_6h else reconstruct_seasonal_hourly
  members <- sort(unique(sd$number))
  if (is.finite(n_members)) members <- utils::head(members, n_members)

  if (is.null(dist_green)) {
    # `meta$dgr_mu` is the training mean of the distance to private green space, the value on
    # which the covariate is centred: the curve is that of a location at the mean distance.
    # 100 is used if the model does not carry it.
    dist_green <- ma_model$meta$dgr_mu
    if (is.null(dist_green) || length(dist_green) != 1L || !is.finite(dist_green)) dist_green <- 100
  }
  # Posterior draws of the Mosquito Alert model's fixed effects, drawn once and used for every
  # member. An as-issued model from fit_chain_as_of() carries its own draws (`fixed_samples`)
  # and, when kept slim, no full fit.
  ma_samp <- if (!is.null(ma_model$fixed_samples)) ma_model$fixed_samples else
    inla_sample_seeded(ma_model$fit, ndraws_ma, seed = seed, verbose = FALSE)
  if (!is.null(level_scale)) level_scale <- rep_len(level_scale, length(ma_samp))

  per_member <- vector("list", length(members))
  draw_mats  <- vector("list", length(members))
  ref_dates  <- NULL
  for (i in seq_along(members)) {
    mb <- members[i]
    hr <- recon(sd[number == mb], shape)
    era5_like <- hr[, .(time_utc, t2m, d2m, u10, v10, tp)]
    grid <- data.table::as.data.table(make_sts_hourly_pred_grid_from_era5(
      era5_like, start_date = min(sd$date), end_date = max(sd$date),
      trap_ids = "ASPB_1to5_CITY"))
    # The citywide grid carries the reference sampling effort in `test_pulse`, which enters the
    # smart-trap prediction as an offset, log(test_pulse). It must be the reference behind the
    # citywide signal under the weather that occurred, or the forecast signal comes out on a
    # different scale.
    grid[, test_pulse := test_pulse_ref]
    grid <- .seasonal_grid_add_rh(grid, era5_like, st_model)
    covs <- .st_signal_from_grid(st_model, grid, level_year = level_year)
    nd <- data.frame(date = covs$date, st_hr_total_pp = covs$st_hr_total_pp,
                     dist_nearest_private_green = dist_green)
    ep <- inla_ma_fixed_epred(ma_model, nd, .samples = ma_samp)  # draws x days
    per_member[[i]] <- data.table::data.table(number = mb, date = covs$date,
                                              ma_prob = colMeans(ep), st_hr_total_pp = covs$st_hr_total_pp)
    # Draws for the total band: those of the Mosquito Alert model. For an as-issued smart-trap
    # model the signal of each draw is multiplied by a factor from st_level_scale_draws(); the
    # factors are all 1 unless the model object has a citywide year level.
    draw_mats[[i]]  <- if (is.null(level_scale)) ep else
      inla_ma_fixed_epred(ma_model, nd, .samples = ma_samp, st_scale_draws = level_scale)
    if (is.null(ref_dates)) ref_dates <- covs$date
  }
  # The total distribution on each date pools the draws over the ensemble members (uncertainty
  # of the weather forecast) and over the posterior draws of the Mosquito Alert model
  # (uncertainty of the model); the two are independent. The spread across members of the
  # per-member means is the weather component alone, nested inside the total.
  pooled <- do.call(rbind, draw_mats)  # (members * draws) x dates
  combined <- data.table::data.table(
    date = ref_dates,
    med = apply(pooled, 2, stats::median),
    lo  = apply(pooled, 2, stats::quantile, probs = 0.05),
    hi  = apply(pooled, 2, stats::quantile, probs = 0.95))
  pm <- data.table::rbindlist(per_member)
  # The ensemble-median smart-trap signal on each date is kept beside the presence curve: it
  # is the quantity that the zero-inflation part of the count model takes as its covariate.
  combined[, st_med := pm[, .(s = stats::median(st_hr_total_pp)), by = date][match(combined$date, date), s]]
  list(per_member = pm, combined = combined)
}

#' Daily citywide smart-trap signal of each ensemble member of a seasonal
#' weather forecast: the first half of make_seasonal_ma_outlook(), returned as
#' the covariate of the Mosquito Alert model, so that an evaluation can put it
#' in place of the signal under the weather that occurred. The arguments are
#' those of make_seasonal_ma_outlook(); `level_year` is passed on to the
#' smart-trap prediction and takes effect only for a model object with a
#' citywide year level.
#' @return data.table(number, date, st_hr_total_pp).
seasonal_forecast_st_signal <- function(seasonal_daily, era5_bcn_hourly, st_model,
                                        test_pulse_ref = 2, n_members = Inf,
                                        level_year = NULL) {
  sd <- data.table::as.data.table(seasonal_daily)
  is6h <- all(c("t00", "t06", "t12", "t18") %in% names(sd))
  # Days without daily extremes are dropped here as well, so that the first and last dates of
  # the prediction grid agree with the reconstruction (see reconstruct_seasonal_hourly_6h()).
  if (is6h) sd <- sd[is.finite(temp_2m_min_k) & is.finite(temp_2m_max_k)]
  shape <- if (is6h) fit_diurnal_minmax_hours(era5_bcn_hourly) else fit_diurnal_temp_shape(era5_bcn_hourly)
  recon <- if (is6h) reconstruct_seasonal_hourly_6h else reconstruct_seasonal_hourly
  members <- sort(unique(sd$number))
  if (is.finite(n_members)) members <- utils::head(members, n_members)
  out <- lapply(members, function(mb) {
    hr <- recon(sd[number == mb], shape)
    grid <- data.table::as.data.table(make_sts_hourly_pred_grid_from_era5(
      hr[, .(time_utc, t2m, d2m, u10, v10, tp)],
      start_date = min(sd$date), end_date = max(sd$date), trap_ids = "ASPB_1to5_CITY"))
    grid[, test_pulse := test_pulse_ref]
    grid <- .seasonal_grid_add_rh(grid, hr, st_model)
    covs <- .st_signal_from_grid(st_model, grid, level_year = level_year)
    data.table::data.table(number = mb, date = as.Date(covs$date),
                           st_hr_total_pp = covs$st_hr_total_pp)
  })
  data.table::rbindlist(out)
}

#' Daily citywide signal from an hourly grid, for the model fit on all data (a full INLA object)
#' or for an as-issued refit (kept slim, st_model_as_of()). It is the same quantity either way:
#' the daily total of the expected hourly counts at the posterior means of the model's components.
.st_signal_from_grid <- function(st_model, grid, level_year = NULL) {
  if (isTRUE(st_model$meta$as_issued))
    return(st_daily_signal_as_issued(st_model, grid, level_year = level_year))
  stp <- make_sts_hourly_daily_preds_from_hourly_fit(
    st_model, hourly_data = grid, ndraws = 100, chunk_days = 14L, re_formula = NA,
    level_year = level_year)
  covs <- data.table::as.data.table(extract_st_citywide_daily_covs(stp))
  covs[, .(date = as.Date(date), st_hr_total_pp)]
}

#' Skill of presence forecasts at held-out records.
#'
#' The Mosquito Alert model predicts presence at each held-out record twice:
#' with the smart-trap signal under the weather that occurred
#' (`observed_weather`) and with the signal under the seasonal weather forecast,
#' averaged over the ensemble members (`forecast_weather`). The two predictions
#' differ only in that covariate, so the gap between their scores is the
#' contribution of the weather forecast.
#'
#' Predictions are made with inla_ma_epred() at the locations of the records,
#' with the spatial field and the random intercepts, as in make_ma_inla_lfo_cv().
#'
#' @param test_obs data.frame with presence, grid_ID, BARRI, code_2018, year,
#'   dist_nearest_private_green, date and st_hr_total_pp (the signal under the
#'   weather that occurred). An optional column st_hr_total_pp_hindsight adds a
#'   third row of scores, `hindsight`.
#' @param ma_model The Mosquito Alert model to predict with (`$fit` fitted with
#'   config = TRUE).
#' @param forecast_st seasonal_forecast_st_signal() output (the signal of each
#'   ensemble member).
#' @param ndraws Posterior draws, drawn once and used for every prediction.
#' @param season_months Months to which the scored records are restricted
#'   (NULL: no restriction).
#' @param seed Seed of the random draws (R's generator and INLA's posterior sampler).
#' @return list(scores = data.table(source, n, prevalence, auc, elpd_per_obs,
#'   brier), by_member = the AUC of each member's forecast, preds = the
#'   predicted probabilities by record).
make_seasonal_forecast_eval <- function(test_obs, ma_model, forecast_st,
                                        ndraws = 500L, seed = 1L, season_months = NULL) {
  set.seed(seed)
  to <- data.table::as.data.table(test_obs)
  to[, date := as.Date(date)]
  # only the records dated within the days that the forecast covers
  fc <- data.table::as.data.table(forecast_st)[, date := as.Date(date)]
  horizon <- range(fc$date)
  to <- to[!is.na(presence) & !is.na(code_2018) & !is.na(grid_ID) &
             !is.na(st_hr_total_pp) & date >= horizon[1] & date <= horizon[2]]
  # Optionally keep only the records of a set of months (June to October in the sweep), so that
  # every issue month is scored on the same kind of records. Otherwise the forecasts issued
  # early in the year are scored mostly on off-season dates, when presences are rare.
  if (!is.null(season_months)) to <- to[data.table::month(date) %in% season_months]
  if (nrow(to) < 20) stop("make_seasonal_forecast_eval(): <20 test obs in the (season) horizon")
  y <- as.integer(to$presence)

  ma_samp <- inla_sample_seeded(ma_model$fit, ndraws, seed = seed, verbose = FALSE)
  nd_base <- data.frame(
    grid_ID = as.character(to$grid_ID), BARRI = as.character(to$BARRI),
    code_2018 = as.character(to$code_2018), year = to$year,
    dist_nearest_private_green = to$dist_nearest_private_green)
  score1 <- function(st_vec, label) {
    nd <- nd_base; nd$st_hr_total_pp <- st_vec
    ep <- inla_ma_epred(ma_model, nd, .samples = ma_samp)
    p <- colMeans(ep)
    list(row = data.table::data.table(source = label, n = length(y), prevalence = mean(y),
                                      auc = auc_rank(y, p),
                                      elpd_per_obs = mean(score_bernoulli_epred_elpd(ep, y)),
                                      brier = mean((p - y)^2)),
         p = p)
  }
  # The forecast arm uses the mean of the signal over the ensemble members, joined to each
  # record by date.
  fc_mean <- fc[, .(st_fc = mean(st_hr_total_pp)), by = date]
  to[, st_fc := fc_mean$st_fc[match(date, fc_mean$date)]]
  # observed_weather: the same models as the forecast arm, driven by the weather that occurred.
  # The caller puts that signal in test_obs$st_hr_total_pp (in the sweep as issued, the signal
  # of the smart-trap model of the issue date under the weather that occurred), so that the two
  # arms differ only in the weather.
  # hindsight (optional, test_obs$st_hr_total_pp_hindsight): the signal of the smart-trap model
  # fit on all data. It is scored for reference and is not a comparison of weather.
  r_obs <- score1(to$st_hr_total_pp, "observed_weather")
  r_fc  <- score1(to$st_fc, "forecast_weather")
  r_hind <- if ("st_hr_total_pp_hindsight" %in% names(to) && all(is.finite(to$st_hr_total_pp_hindsight)))
    score1(to$st_hr_total_pp_hindsight, "hindsight") else NULL
  by_member <- fc[, {
    stv <- st_hr_total_pp[match(to$date, date)]
    nd <- nd_base; nd$st_hr_total_pp <- stv
    ep <- inla_ma_epred(ma_model, nd, .samples = ma_samp)
    .(auc = auc_rank(y, colMeans(ep)))
  }, by = number]

  preds <- data.table::data.table(date = to$date, presence = y, p_observed = r_obs$p, p_forecast = r_fc$p)
  if (!is.null(r_hind)) preds[, p_hindsight := r_hind$p]
  list(scores = rbind(r_obs$row, r_fc$row, if (is.null(r_hind)) NULL else r_hind$row),
       by_member = by_member,
       # predictions by record: the sweep adds each record's lead, for the skill-by-lead curve
       preds = preds)
}

#' Evaluation of presence forecasts by issue month and lead time (the sweep).
#'
#' For each year and each issue date (the first day of each month in
#' `init_months`), the seasonal weather forecast issued on that date is passed
#' through the smart-trap model, and the Mosquito Alert model turns the
#' resulting signal into probabilities of presence. Two things are scored:
#'
#' - skill at the year's records (make_seasonal_forecast_eval()): the same
#'   models under the weather that occurred against the same models under the
#'   forecast weather, on the presences and pseudoabsences of `season_months`
#'   dated within the days that the forecast covers;
#' - the start and end of the season in the forecast curve against those of
#'   the year's reference curve, both at the reference curve's threshold and
#'   both at the city-representative baseline of make_seasonal_ma_outlook(). An
#'   event is scored only if the issue date precedes it and it falls within
#'   `horizon_days` of that date: a forecast issued in August, for example, is
#'   scored for the end of the season and not for its start.
#'
#' With `st_models_as_issued` (the design of the article) both models are as
#' issued. The smart-trap model is the refit of the issue date, and the
#' Mosquito Alert model is refit on the records dated before the issue date,
#' with that smart-trap model's signal as its covariate. An issue date with no
#' smart-trap model yet, or with fewer than two years of reports before it, is
#' skipped. The reference curve of the year is the best estimate: the Mosquito
#' Alert model and the smart-trap signal fit on all data (`fallback_model`,
#' `obs_st`).
#'
#' Without it, the Mosquito Alert model is refit once per year on the earlier
#' years and used for every issue month, and `st_model` gives the signals. A
#' year with fewer than two earlier years is predicted with `fallback_model`,
#' and its rows are flagged `rigorous = FALSE`: they are in-sample.
#'
#' @param years Years to evaluate.
#' @param D Modelling data of the Mosquito Alert model (target
#'   `D_mod_df_M10_sts_hourly_predictive_full`): presences and pseudoabsences
#'   with their covariates.
#' @param car_grid,W_barri,prediction_points Spatial inputs of the Mosquito
#'   Alert model.
#' @param era5_bcn_hourly Hourly weather record (ERA5-Land).
#' @param st_model The smart-trap model fit on all data (ST_MODEL_MAIN); used
#'   only without `st_models_as_issued`.
#' @param obs_st Daily citywide signal of the smart-trap model fit on all data
#'   (date, st_hr_total_pp).
#' @param tp_ref Reference sampling effort of the citywide grid (target
#'   `seasonal_test_pulse_ref`).
#' @param fallback_model The Mosquito Alert model fit on all data
#'   (MA_MODEL_MAIN).
#' @param init_months Issue months (default January to September).
#' @param csv_dir Passed to read_seasonal_forecast_wide() as `dir_daily`, which
#'   that function does not use: the 6-hourly files are read from its `dir_6h`.
#' @param n_members Ensemble members used (51: the whole SEAS5 ensemble).
#' @param ndraws Posterior draws of the Mosquito Alert model.
#' @param amp_frac,gap_days,smooth_days The season rule (season_start_end_curve()).
#' @param horizon_days Days after the issue date within which a season event
#'   is scored.
#' @param season_months Months of the records scored for skill (June to
#'   October).
#' @param persist_st_level Applies only without `st_models_as_issued`, and
#'   only to a smart-trap model object with a citywide year level.
#' @param st_models_as_issued As-issued smart-trap models, a list named by issue
#'   date (st_models_as_of(); target `st_models_as_issued`), or NULL.
#' @param obs_hourly_grid The citywide hourly grid under the weather that
#'   occurred (target `sts_hourly_citywide_hourly_pred_grid_2018_2025`), on
#'   which the as-issued signals are predicted; if NULL the grid is rebuilt
#'   from `era5_bcn_hourly`.
#' @param seed Seed of the posterior draws of the Mosquito Alert models (INLA's sampler).
#' @return list(skill, by_member, boundary, preds, fc_curves, obs_curves).
#'   `skill` and `by_member`: the scores of make_seasonal_forecast_eval() by
#'   year and issue month. `boundary`: the season dates of the reference and of
#'   the forecast, with the errors and leads in days. `preds`: the predicted
#'   probabilities by record, with `lead_days` (record date minus issue date).
#'   `fc_curves`: the forecast presence curve by date (median and 5% and 95%
#'   quantiles across members) and the ensemble-median signal. `obs_curves`:
#'   the reference curve of each year.
run_seasonal_eval_sweep <- function(years, D, car_grid, W_barri, prediction_points,
                                    era5_bcn_hourly, st_model, obs_st, tp_ref,
                                    fallback_model, init_months = 1:9,
                                    csv_dir = "data/seasonal", n_members = 51L,
                                    ndraws = 300L, amp_frac = 0.10, gap_days = 14L,
                                    smooth_days = 28L, horizon_days = 180L,
                                    season_months = 6:10, seed = 1L,
                                    persist_st_level = TRUE,
                                    st_models_as_issued = NULL, obs_hourly_grid = NULL) {
  obs_st <- data.table::as.data.table(obs_st)[, date := as.Date(date)]
  if (!is.null(obs_hourly_grid)) {                 # the citywide hourly grid under the weather that occurred, built once by the pipeline
    obs_hourly_grid <- data.table::as.data.table(obs_hourly_grid)
    if (!"date_local" %in% names(obs_hourly_grid)) obs_hourly_grid[, date_local := lubridate::as_date(date_hour_local)]
    obs_hourly_grid[, test_pulse := tp_ref]
  }
  D <- data.table::as.data.table(D); D[, yr := as.integer(as.character(year))]
  skill_rows <- list(); bound_rows <- list(); pred_rows <- list(); member_rows <- list()
  fc_curve_rows <- list(); obs_curve_rows <- list()
  for (y in years) {
    train <- D[yr < y]
    if (!is.null(st_models_as_issued)) {
      # As issued: the models are refit for each issue date below. Here only the year's best
      # estimate is needed (the Mosquito Alert model and the smart-trap signal fit on all data),
      # against which the season dates of the forecasts are scored.
      ma_fit <- fallback_model; rigorous <- TRUE
    } else if (length(unique(train$yr)) >= 2) {
      ma_fit <- make_ma_model_inla(as.data.frame(train), car_grid, W_barri,
                                   prediction_points, forecast_to = y, config = TRUE)
      rigorous <- TRUE
    } else { ma_fit <- fallback_model; rigorous <- FALSE }
    dgr <- ma_fit$meta$dgr_mu
    ma_samp <- inla_sample_seeded(ma_fit$fit, ndraws, seed = seed, verbose = FALSE)
    prob_of <- function(dates, stv) colMeans(inla_ma_fixed_epred(ma_fit,
      data.frame(date = dates, st_hr_total_pp = stv, dist_nearest_private_green = dgr),
      .samples = ma_samp))
    oy <- obs_st[data.table::year(date) == y]
    # With as-issued models, every forecast uses the smart-trap model refit on its own issue
    # date, and its season dates are scored against the best estimate of the year: the signal
    # of the model fit on all data (`oy` as it stands).
    as_issued <- !is.null(st_models_as_issued)
    if (!as_issued && isTRUE(persist_st_level) && rigorous) {
      # Without as-issued models the reference signal is recomputed with `level_year = y - 1`,
      # as the forecast signal is below. This changes the signal only for a smart-trap model
      # object with a citywide year level.
      oy <- st_citywide_daily_signal(st_model, era5_bcn_hourly, tp_ref,
                                     start_date = sprintf("%d-01-01", y), end_date = sprintf("%d-12-31", y),
                                     level_year = y - 1L)[, .(date, st_hr_total_pp)]
    }
    obs_prob <- data.table::data.table(date = oy$date, prob = prob_of(oy$date, oy$st_hr_total_pp))
    obs_curve_rows[[length(obs_curve_rows) + 1L]] <- data.table::copy(obs_prob)[, year := y]
    sbo <- season_start_end_curve(obs_prob, amp_frac = amp_frac, gap_days = gap_days,
                                  smooth_days = smooth_days)
    test_y <- D[yr == y]
    for (im in init_months) {
      # the 6-hourly forecast of this issue date; an issue without a file is skipped
      sd <- read_seasonal_forecast_wide(y, im, dir_daily = csv_dir)
      if (is.null(sd)) next
      init_date <- as.Date(sprintf("%d-%02d-01", y, im)); horizon_end <- init_date + horizon_days
      st_i <- if (as_issued) st_as_of_pick(st_models_as_issued, init_date) else NULL
      if (as_issued && is.null(st_i)) next          # no smart-trap record yet on that date: no forecast could have been issued
      ma_i <- ma_fit; prob_i <- prob_of
      if (as_issued) {
        # The Mosquito Alert model as issued: fit on the reports and pseudoabsences dated before
        # the issue date, with the signal that the as-issued smart-trap model gives for those
        # dates as its covariate.
        train_i <- data.table::copy(D[as.Date(date) < init_date])
        if (length(unique(train_i$yr)) < 2L) next
        sig_i <- if (!is.null(obs_hourly_grid))
          st_daily_signal_as_issued(st_i, obs_hourly_grid[date_local < init_date])
        else st_citywide_daily_signal(st_i, data.table::as.data.table(era5_bcn_hourly)[as.Date(time_utc) < init_date], tp_ref,
                                      min(as.Date(train_i$date)), init_date - 1L)
        train_i[, st_hr_total_pp := sig_i$st_hr_total_pp[match(as.Date(date), as.Date(sig_i$date))]]
        ma_i <- make_ma_model_inla(as.data.frame(train_i[!is.na(st_hr_total_pp)]), car_grid, W_barri,
                                   prediction_points, forecast_to = y, config = TRUE)
        samp_i <- inla_sample_seeded(ma_i$fit, ndraws, seed = seed, verbose = FALSE); dgr_i <- ma_i$meta$dgr_mu
        prob_i <- function(dates, stv) colMeans(inla_ma_fixed_epred(ma_i,
          data.frame(date = dates, st_hr_total_pp = stv, dist_nearest_private_green = dgr_i), .samples = samp_i))
        # The observed-weather arm of the skill comparison must be the same as-issued models under
        # the weather that occurred: the signal of `st_i` for the year, not the signal that
        # `test_y` carries, which comes from a different smart-trap model (the one fit on all
        # data). Against that signal the two arms would differ by the change of model and by the
        # smoothness of an ensemble mean, not by the weather alone. The signal of the model fit
        # on all data is kept as a third arm, "hindsight".
        sig_obs_i <- if (!is.null(obs_hourly_grid))
          st_daily_signal_as_issued(st_i, obs_hourly_grid[lubridate::year(as.Date(date_local)) == y])
        else st_citywide_daily_signal(st_i, era5_bcn_hourly, tp_ref, sprintf("%d-01-01", y), sprintf("%d-12-31", y))
        test_i <- data.table::copy(test_y)
        test_i[, st_hr_total_pp_hindsight := st_hr_total_pp]
        test_i[, st_hr_total_pp := sig_obs_i$st_hr_total_pp[match(as.Date(date), as.Date(sig_obs_i$date))]]
      }
      fst <- if (as_issued)
        seasonal_forecast_st_signal(sd, data.table::as.data.table(era5_bcn_hourly)[as.Date(time_utc) < init_date], st_i,
                                    test_pulse_ref = tp_ref, n_members = n_members, level_year = NULL)
      else
        seasonal_forecast_st_signal(sd, era5_bcn_hourly, st_model,
                                    test_pulse_ref = tp_ref, n_members = n_members,
                                    level_year = if (isTRUE(persist_st_level) && rigorous) y - 1L else NULL)
      ev <- tryCatch(make_seasonal_forecast_eval(if (as_issued) test_i else test_y, ma_i, fst, ndraws = ndraws,
                                                 season_months = season_months),
                     error = function(e) NULL)
      if (!is.null(ev)) {
        ev$scores[, `:=`(year = y, init_month = im, rigorous = rigorous)]
        if (!is.null(ev$by_member)) member_rows[[length(member_rows) + 1L]] <-
          data.table::copy(data.table::as.data.table(ev$by_member))[, `:=`(year = y, init_month = im, rigorous = rigorous)]
        skill_rows[[length(skill_rows) + 1L]] <- ev$scores
        pr <- ev$preds; pr[, `:=`(year = y, init_month = im, rigorous = rigorous, lead_days = as.integer(date - init_date))]
        pred_rows[[length(pred_rows) + 1L]] <- pr
      }
      # The forecast presence curve: one curve per ensemble member, summarised on each date by
      # the median and the 5% and 95% quantiles across members.
      oc <- fst[, {p <- prob_i(date, st_hr_total_pp); list(date = date, prob = p)}, by = number]
      ens <- oc[, .(fc_med = stats::median(prob), fc_lo = stats::quantile(prob, 0.05),
                    fc_hi = stats::quantile(prob, 0.95)), by = date]
      # The ensemble-median smart-trap signal is kept too, so that later steps can work from
      # the forecast signal without rebuilding the forecast weather
      # (scripts/season_onset_raw_traps.R applies the season rule to it).
      stm <- fst[, .(fc_st_med = stats::median(st_hr_total_pp)), by = date]
      ens <- merge(ens, stm, by = "date")
      ens[, `:=`(year = y, init_month = im)]
      fc_curve_rows[[length(fc_curve_rows) + 1L]] <- ens
      # Season dates of the forecast (the presence curve at the ensemble-mean signal), read at
      # the threshold of the year's reference curve so that the two sets of dates are comparable.
      fm <- fst[, .(st = mean(st_hr_total_pp)), by = date]
      sbf <- season_start_end_curve(data.table::data.table(date = fm$date, prob = prob_i(fm$date, fm$st)),
                                    abs_threshold = sbo$threshold_used, gap_days = gap_days,
                                    smooth_days = smooth_days)
      start_in <- !is.na(sbo$start) && init_date <= sbo$start && horizon_end >= sbo$start
      end_in   <- !is.na(sbo$end)   && init_date <= sbo$end   && horizon_end >= sbo$end
      bound_rows[[length(bound_rows) + 1L]] <- data.table::data.table(
        year = y, init_month = im, rigorous = rigorous,
        obs_start = sbo$start, fc_start = sbf$start,
        start_err_days  = if (start_in) as.integer(sbf$start - sbo$start) else NA_integer_,
        start_lead_days = if (start_in) as.integer(sbo$start - init_date) else NA_integer_,
        obs_end = sbo$end, fc_end = sbf$end,
        end_err_days  = if (end_in) as.integer(sbf$end - sbo$end) else NA_integer_,
        end_lead_days = if (end_in) as.integer(sbo$end - init_date) else NA_integer_)
    }
  }
  list(skill = data.table::rbindlist(skill_rows),
       by_member = data.table::rbindlist(member_rows, fill = TRUE),
       boundary = data.table::rbindlist(bound_rows),
       preds = data.table::rbindlist(pred_rows),
       fc_curves = data.table::rbindlist(fc_curve_rows),
       obs_curves = data.table::rbindlist(obs_curve_rows))
}

#' Skill by issue month: the AUC of the presence forecasts at the peak-season
#' records, for the same models under the weather that occurred and under the
#' seasonal weather forecast. Points are years and lines the mean across years;
#' the gap between the two curves is the contribution of the weather forecast.
#' @param sweep run_seasonal_eval_sweep() output (uses `$skill`, rows flagged
#'   `rigorous`).
#' @param plot_only Return the plot instead of saving it.
#' @param path_to_article_plots Output directory (the file name is pasted onto it).
#' @param file Output filename.
#' @return Path of the saved PNG, or the plot.
make_seasonal_skill_lead_plot <- function(sweep, path_to_article_plots,
                                          file = "seasonal_skill_vs_lead.png",
                                         plot_only = FALSE) {
  mlab <- month.abb[1:9]
  sk <- data.table::as.data.table(sweep$skill)[rigorous == TRUE & source %in% c("observed_weather", "forecast_weather")]
  sk[, src := factor(source, levels = c("observed_weather", "forecast_weather"),
                     labels = c("Same models, observed weather", "Same models, seasonal forecast weather"))]   # a third "hindsight" row, if present, is left out of the figure
  mean_sk <- sk[, .(auc = mean(auc, na.rm = TRUE)), by = .(init_month, src)]
  p <- ggplot2::ggplot(sk, ggplot2::aes(init_month, auc, colour = src)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = 3, colour = "grey60") +
    ggplot2::geom_point(alpha = 0.25, size = 1.4, position = ggplot2::position_dodge(width = 0.3)) +
    ggplot2::geom_line(data = mean_sk, ggplot2::aes(group = src), linewidth = 1.1) +
    ggplot2::geom_point(data = mean_sk, size = 2.6) +
    ggplot2::scale_x_continuous(breaks = 1:9, labels = mlab) +
    ggplot2::scale_colour_manual(values = c("#3B6E9A", "#B8562F"), name = NULL) +
    ggplot2::coord_cartesian(ylim = c(0.5, 0.85)) +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "top") +
    ggplot2::labs(x = "Forecast initialisation month  (earlier = longer lead)",
                  y = "AUC (peak season, Jun-Oct)")
  if (plot_only) return(p)
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 9, height = 5, dpi = 150)
  this_path
}

#' Skill by lead time: the AUC under the weather that occurred and under the
#' seasonal weather forecast as a function of the lead of each held-out record
#' (its date minus the issue date), pooling all issue months and years in bins
#' of `bin_days` days (leads beyond the sixth bin are counted in it). The AUC
#' by issue month confounds lead with the part of the season that each issue
#' happens to cover. Here every record sits at its own lead, and within a bin
#' the two AUCs are computed on the same records, so their gap is the effect of
#' the weather forecast alone.
#' @param sweep run_seasonal_eval_sweep() output (uses `$preds`).
#' @param plot_only Return the plot instead of saving it.
#' @param path_to_article_plots Output directory (the file name is pasted onto it).
#' @param file Output filename.
#' @param bin_days Width of the lead bins, in days.
#' @return Path of the saved PNG, or the plot.
make_seasonal_skill_by_lead_plot <- function(sweep, path_to_article_plots,
                                             file = "seasonal_skill_by_lead.png",
                                             bin_days = 30L,
                                         plot_only = FALSE) {
  pr <- data.table::as.data.table(sweep$preds)
  pr <- pr[!is.na(lead_days) & lead_days >= 0]
  # Only out-of-sample records are scored. `rigorous` is FALSE where
  # run_seasonal_eval_sweep(), run without as-issued models, had fewer than two earlier years
  # to train on (2018 and 2019) and predicted with the Mosquito Alert model fit on all data:
  # those records are in-sample and must not be pooled into the lead bins as if they were
  # forecasts. A sweep object without the flag cannot be filtered, hence the warning.
  if ("rigorous" %in% names(pr)) {
    .before <- nrow(pr)
    pr <- pr[rigorous == TRUE]
    if (nrow(pr) < .before) {
      message(sprintf("[skill-by-lead] dropped %d in-sample records (non-rigorous years); %d remain",
                      .before - nrow(pr), nrow(pr)))
    }
  } else {
    warning("sweep$preds has no `rigorous` flag: this checkpoint predates the fix, so the ",
            "lead bins still pool the in-sample fallback years (2018-2019). Re-run ",
            "run_seasonal_eval_sweep() before quoting these numbers.", call. = FALSE)
  }
  pr[, bin := pmin(lead_days %/% bin_days, 5L)]
  agg <- pr[, .(auc_obs = auc_rank(presence, p_observed),
                auc_fc  = auc_rank(presence, p_forecast),
                n = .N, npos = sum(presence == 1L)), by = bin][order(bin)]
  agg[, lead_mid := bin * bin_days + bin_days / 2]
  long <- data.table::melt(agg, id.vars = c("bin", "lead_mid", "n", "npos"),
                           measure.vars = c("auc_obs", "auc_fc"),
                           variable.name = "src", value.name = "auc")
  long[, src := factor(src, levels = c("auc_obs", "auc_fc"),
    labels = c("Same models, observed weather", "Same models, seasonal forecast weather"))]   # the "hindsight" predictions, if present, are not drawn
  brks <- agg$lead_mid
  blab <- sprintf("%d-%d", agg$bin * bin_days, (agg$bin + 1L) * bin_days)
  p <- ggplot2::ggplot(long, ggplot2::aes(lead_mid, auc, colour = src)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = 3, colour = "grey60") +
    ggplot2::geom_line(ggplot2::aes(group = src), linewidth = 1.1) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_x_continuous(breaks = brks, labels = blab) +
    ggplot2::scale_colour_manual(values = c("#3B6E9A", "#B8562F"), name = NULL) +
    ggplot2::coord_cartesian(ylim = c(0.5, 0.85)) +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "top") +
    ggplot2::labs(x = "Forecast lead of the observation (days ahead)",
                  y = "AUC (peak season, Jun-Oct)")
  if (plot_only) return(p)
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 9, height = 5, dpi = 150)
  this_path
}

#' Presence curves of one year outside the sweep, such as the season in
#' progress: the curve under the weather that occurred and the curves of the
#' year's outlooks, in the layout of the sweep's `$obs_curves` and `$fc_curves`.
#'
#' The curve under the weather that occurred passes the year's hourly weather
#' record through the smart-trap and Mosquito Alert models fit on all data, so
#' it ends where the record ends. The outlook curves come from the year's
#' seasonal weather forecasts, one for each issue month in `inits` whose file
#' exists. With `chains_as_issued`, each outlook uses the smart-trap and
#' Mosquito Alert models as issued on its date (the latest chain dated on or
#' before it); without a chain for a date, the models fit on all data are used.
#' Every curve is at the city-representative baseline of
#' make_seasonal_ma_outlook().
#'
#' @param year The year (for example 2026L).
#' @param era5_bcn_hourly Hourly weather record (ERA5-Land).
#' @param ma_model,st_model The Mosquito Alert and smart-trap models fit on all
#'   data (MA_MODEL_MAIN, fitted with config = TRUE, and ST_MODEL_MAIN).
#' @param tp_ref Reference sampling effort of the citywide grid (target
#'   `seasonal_test_pulse_ref`).
#' @param inits Issue months to include (only those with a forecast file are
#'   used).
#' @param csv_dir Passed to read_seasonal_forecast_wide() as `dir_daily`, which
#'   that function does not use.
#' @param n_members,ndraws Ensemble members used, and posterior draws of the
#'   Mosquito Alert model fit on all data.
#' @param persist_st_level Applies only to a smart-trap model object with a
#'   citywide year level, and only where no as-issued chain is used.
#' @param chains_as_issued The as-issued chains of the year's issue dates
#'   (fit_chains_as_of()), or NULL.
#' @param seed Seed of the posterior draws of the Mosquito Alert model (INLA's sampler).
#' @return list(fc_curves, obs_curves). `fc_curves`: by date and issue month,
#'   the median and the 5% and 95% quantiles across ensemble members of the
#'   presence curve (fc_med, fc_lo, fc_hi) and the ensemble-median signal
#'   (fc_st_med). `obs_curves`: date, prob, year.
make_seasonal_overlay_extra_year <- function(year, era5_bcn_hourly, ma_model, st_model,
                                             tp_ref, inits = c(1L, 3L, 5L, 7L),
                                             csv_dir = "data/seasonal", n_members = 51L,
                                             ndraws = 300L, seed = 1L,
                                             persist_st_level = TRUE,
                                             chains_as_issued = NULL) {
  ma_samp <- inla_sample_seeded(ma_model$fit, ndraws, seed = seed, verbose = FALSE)
  dgr <- ma_model$meta$dgr_mu
  prob_of <- function(dates, stv) colMeans(inla_ma_fixed_epred(ma_model,
    data.frame(date = dates, st_hr_total_pp = stv, dist_nearest_private_green = dgr),
    .samples = ma_samp))
  # the same curve from an as-issued Mosquito Alert model, which carries its own fixed-effect
  # draws and scaling constants
  prob_as_issued <- function(ma_i) function(dates, stv) colMeans(inla_ma_fixed_epred(ma_i,
    data.frame(date = dates, st_hr_total_pp = stv, dist_nearest_private_green = ma_i$meta$dgr_mu)))
  st_signal_from_hourly <- function(hourly, level_year = NULL) {
    grid <- data.table::as.data.table(make_sts_hourly_pred_grid_from_era5(
      hourly[, .(time_utc, t2m, d2m, u10, v10, tp)],
      start_date = min(as.Date(hourly$time_utc)), end_date = max(as.Date(hourly$time_utc)),
      trap_ids = "ASPB_1to5_CITY"))
    grid[, test_pulse := tp_ref]
    grid <- .seasonal_grid_add_rh(grid, hourly, st_model)
    .st_signal_from_grid(st_model, grid, level_year = level_year)
  }
  # the curve under the weather that occurred in the year
  e <- data.table::as.data.table(era5_bcn_hourly)[data.table::year(as.Date(time_utc)) == year]
  ocovs <- st_signal_from_hourly(e)
  obs_curves <- data.table::data.table(date = as.Date(ocovs$date),
    prob = prob_of(ocovs$date, ocovs$st_hr_total_pp), year = year)
  # one outlook curve for each issue month that has a forecast file
  fc_rows <- list()
  for (im in inits) {
    sd <- read_seasonal_forecast_wide(year, im, dir_daily = csv_dir)
    if (is.null(sd)) next
    # As issued: the smart-trap and Mosquito Alert models refit on the records dated before
    # the issue date, and the weather record before that date for the hours of the daily
    # extremes. Without a chain for the date, the models fit on all data are used.
    init_date <- as.Date(sprintf("%d-%02d-01", as.integer(year), as.integer(im)))
    ch <- st_as_of_pick(chains_as_issued, init_date); st_i <- ch$st
    prob_i <- if (is.null(ch)) prob_of else prob_as_issued(ch$ma)
    e_i <- if (is.null(st_i)) era5_bcn_hourly else data.table::as.data.table(era5_bcn_hourly)[as.Date(time_utc) < init_date]
    fst <- seasonal_forecast_st_signal(sd, e_i, if (is.null(st_i)) st_model else st_i,
                                       test_pulse_ref = tp_ref, n_members = n_members,
                                       level_year = if (is.null(st_i) && isTRUE(persist_st_level)) as.integer(year) - 1L else NULL)
    oc <- fst[, {p <- prob_i(date, st_hr_total_pp); list(date = date, prob = p)}, by = number]
    ens <- oc[, .(fc_med = stats::median(prob), fc_lo = stats::quantile(prob, 0.05),
                  fc_hi = stats::quantile(prob, 0.95)), by = date]
    stm <- fst[, .(fc_st_med = stats::median(st_hr_total_pp)), by = date]
    ens <- merge(ens, stm, by = "date"); ens[, `:=`(year = year, init_month = im)]
    fc_rows[[length(fc_rows) + 1L]] <- ens
  }
  list(fc_curves = data.table::rbindlist(fc_rows), obs_curves = obs_curves)
}

#' Season start and end dates by year, reference against forecast (rows flagged
#' `rigorous`). For each year: the start and end of the reference curve, the
#' range of the forecast starts and ends over the issue dates scored for that
#' event (those that precede it and whose scored days reach it), and the mean
#' absolute error in days. One row per year.
#' @param sweep run_seasonal_eval_sweep() output (uses `$boundary`).
make_seasonal_boundary_table <- function(sweep) {
  b <- data.table::as.data.table(sweep$boundary)[rigorous == TRUE]
  fmt <- function(x) if (all(is.na(x))) "-" else format(as.Date(x), "%d %b")
  rng <- function(x) { x <- x[!is.na(x)]
    if (!length(x)) return("-")
    if (min(x) == max(x)) fmt(min(x)) else paste0(fmt(min(x)), "-", fmt(max(x))) }
  b[, .(
    `Obs start` = fmt(obs_start[1]),
    `Fc start (bracketing inits)` = rng(fc_start[!is.na(start_err_days)]),
    `Start MAE (d)` = round(mean(abs(start_err_days), na.rm = TRUE), 1),
    `Obs end` = fmt(obs_end[1]),
    `Fc end (bracketing inits)` = rng(fc_end[!is.na(end_err_days)]),
    `End MAE (d)` = round(mean(abs(end_err_days), na.rm = TRUE), 1)
  ), by = .(Year = year)][order(Year)]
}

## --- 6-hourly reconstruction (through the forecast's own sub-daily values) ---

#' Typical UTC hour of the daily minimum and of the daily maximum temperature in
#' each calendar month: the median over the days of the hourly weather record.
#' These hours place the daily extremes when the hourly curve is rebuilt from
#' the 6-hourly seasonal forecast.
#' @return data.table(month, hmin, hmax).
fit_diurnal_minmax_hours <- function(era5_bcn_hourly) {
  d <- data.table::as.data.table(era5_bcn_hourly)[!is.na(t2m)]
  d[, `:=`(date = as.Date(time_utc), hour = data.table::hour(time_utc))]
  d[, month := data.table::month(date)]
  per_day <- d[, .(hmin = hour[which.min(t2m)], hmax = hour[which.max(t2m)]), by = .(month, date)]
  per_day[, .(hmin = round(stats::median(hmin)), hmax = round(stats::median(hmax))), by = month][order(month)]
}

#' Read a 6-hourly seasonal-forecast CSV (written by scripts/wrangle_seasonal.py
#' from a 6-hourly GRIB file) into one row per ensemble member and day.
#'
#' Two conventions are not obvious from the column names:
#'
#' 1. Day labels. The daily extremes come from the GRIB fields mx2t24 and
#'    mn2t24, which are extremes over the 24 hours preceding their timestamp
#'    and are stamped at 00 UTC of the next day. They are dated one day back
#'    here, so that each day's extremes describe that day and not the next.
#' 2. Wind. `wind_u10` carries the daily mean of the 6-hourly wind speed, and
#'    `wind_v10` is set to 0: they are not vector components. The prediction
#'    grid computes sqrt(u^2 + v^2), which then returns the mean speed.
#'    Averaging the components first would cancel changes of direction and
#'    bias the forecast wind low. No model here uses wind direction.
#'
#' `total_precipitation` is the daily mean of the values in the file, which for
#' SEAS5 are a running accumulation from the initialisation, not a daily
#' amount. No model here uses it; it would have to be de-accumulated first.
#' Dewpoint is the daily mean of the 6-hourly values.
#'
#' @return data.table(number, date, t00, t06, t12, t18, temp_2m_min_k,
#'   temp_2m_max_k, dewpoint_2m_k, wind_u10 (mean speed, m/s), wind_v10 (0),
#'   total_precipitation (accumulated)).
read_seasonal_subdaily <- function(csv_path) {
  d <- data.table::fread(csv_path)
  d[, `:=`(vt = as.POSIXct(valid_time, tz = "UTC"))]
  d[, `:=`(date = as.Date(vt), hh = data.table::hour(vt))]
  tt <- d[variable == "temp_2m_k" & hh %in% c(0, 6, 12, 18)]
  wide_t <- data.table::dcast(tt, number + date ~ hh, value.var = "value", fun.aggregate = mean)
  data.table::setnames(wide_t, c("0", "6", "12", "18"), c("t00", "t06", "t12", "t18"), skip_absent = TRUE)

  # The daily minimum and maximum come from mx2t24 and mn2t24, the extremes over the preceding
  # 24 hours, stamped at 00 UTC of the following day: the value stamped at 00:00 on 2 September
  # is the maximum of 1 September. Dated by as.Date(valid_time), each day's 6-hourly samples
  # would be paired with the previous day's extremes, and every rebuilt temperature curve, and
  # with it every forecast signal and season date, would be shifted by a day. Hence the day
  # subtracted below.
  mm <- d[variable %in% c("temp_2m_max_k", "temp_2m_min_k")]
  mm[, date := as.Date(vt) - 1L]
  mm <- mm[, .(v = if (variable[1] == "temp_2m_max_k") max(value, na.rm = TRUE) else min(value, na.rm = TRUE)),
           by = .(number, date, variable)]
  mm <- data.table::dcast(mm, number + date ~ variable, value.var = "v")

  # Wind: the smart-trap model uses wind speed, which for the weather record is computed hour
  # by hour. Averaging the u and v components over the day and taking the speed of the mean
  # vector cancels changes of direction and biases the forecast low (July 2026: 1.89 m/s
  # against 2.59 m/s for the mean hourly speed). So the speed of each 6-hourly sample is taken
  # first and the speeds are then averaged. The result is carried in wind_u10 with
  # wind_v10 = 0, so that the prediction grid's sqrt(u^2 + v^2) returns it exactly; direction
  # is not used.
  wd <- NULL
  w <- d[variable %in% c("wind_u10", "wind_v10"), .(number, vt, date, variable, value)]
  if (nrow(w)) {
    w <- data.table::dcast(w, number + vt + date ~ variable, value.var = "value")
    if (all(c("wind_u10", "wind_v10") %in% names(w))) {
      w[, spd := sqrt(wind_u10^2 + wind_v10^2)]
      wd <- w[, .(wind_u10 = mean(spd, na.rm = TRUE), wind_v10 = 0), by = .(number, date)]
    }
  }

  # daily means of the remaining variables
  oth <- d[variable %in% c("dewpoint_2m_k", "total_precipitation"),
           .(v = mean(value, na.rm = TRUE)), by = .(number, date, variable)]
  oth <- data.table::dcast(oth, number + date ~ variable, value.var = "v")
  if (!is.null(wd)) oth <- merge(oth, wd, by = c("number", "date"), all = TRUE)
  out <- Reduce(function(a, b) merge(a, b, by = c("number", "date"), all = TRUE),
                list(wide_t, mm, oth))
  data.table::setDT(out)
  out[]
}

#' Read the seasonal weather forecast of one issue month as a table with one
#' row per ensemble member and day (read_seasonal_subdaily()): the four
#' 6-hourly temperatures, the daily minimum and maximum, and the other
#' variables.
#'
#' The file read is `<dir_6h>/seasonal_ecmwf51_<year>_<month>.csv.gz`. If only
#' the GRIB file of the same name exists, scripts/wrangle_seasonal.py is run on
#' it first, with the Python interpreter of `.venv/`. If neither exists, the
#' function returns NULL with a message and the caller skips that issue. There
#' is no fallback to a daily file: `dir_daily` and `prefer_6h` are not used.
#' @return data.table as read_seasonal_subdaily() returns, or NULL if there is
#'   no file.
read_seasonal_forecast_wide <- function(year, month, dir_daily = "data/seasonal",
                                        dir_6h = "data/seasonal/6h", prefer_6h = TRUE) {
  wrangle <- function(grib) system2(".venv/bin/python3", "scripts/wrangle_seasonal.py",
                                    env = paste0("SEASONAL_GRIB=", grib),
                                    stdout = FALSE, stderr = FALSE)
  csv6 <- sprintf("%s/seasonal_ecmwf51_%d_%02d.csv.gz", dir_6h, year, month)
  grib6 <- sub("\\.csv\\.gz$", ".grib", csv6)
  if (file.exists(csv6)) return(read_seasonal_subdaily(csv6))
  if (file.exists(grib6)) { wrangle(grib6); if (file.exists(csv6)) return(read_seasonal_subdaily(csv6)) }
  # There is no fallback to the daily product, which carries every variable at 00 UTC only.
  # Observed weather passed through that path inflates the July smart-trap signal by a factor
  # of 1.18 to 1.29 with no forecast error at all (the 30-day humidity is fed by the midnight
  # dewpoint, and the wind is that of a single hour). Download the 6-hourly file of the issue
  # month instead (scripts/seasonal_6h_download.py, with SEASONAL_INIT_YEAR and
  # SEASONAL_INIT_MONTH).
  message(sprintf("read_seasonal_forecast_wide: no 6-hourly file for %d-%02d (%s); skipping this init.", year, month, csv6))
  NULL
}

#' Rebuild an hourly weather series for each ensemble member and day from the
#' 6-hourly forecast.
#'
#' A shape-preserving (monotone Hermite) spline is fitted through the forecast's
#' four 6-hourly temperatures and its daily minimum and maximum, the two
#' extremes being placed at the UTC hours at which they typically occur in that
#' month (fit_diurnal_minmax_hours()). The curve thus passes through the
#' forecast's own sub-daily values and reaches its daily extremes, instead of
#' assuming a typical diurnal shape. The Fritsch-Carlson monotone interpolant
#' (method = "monoH.FC") is used and not a natural cubic spline, which can
#' overshoot between the anchors on days when the extremes, at their fixed
#' hours, sit awkwardly beside the 6-hourly samples, giving spurious dips of
#' several degrees. The monotone interpolant stays within the anchor values on
#' every interval, apart from a slight undershoot just before a minimum (see
#' tests/testthat/test-diurnal-reconstruction.R). Where the stated minimum or
#' maximum is inconsistent with the 6-hourly values (rounding), it is widened to
#' include them, so that the anchors remain a valid minimum and maximum.
#' Dewpoint, wind and precipitation are held at their daily values.
#' @param subdaily read_seasonal_subdaily() output.
#' @param minmax_hours fit_diurnal_minmax_hours() output.
#' @return data.table shaped like the hourly weather record (number, time_utc,
#'   t2m, d2m, u10, v10, tp), ready for the smart-trap prediction grid.
reconstruct_seasonal_hourly_6h <- function(subdaily, minmax_hours) {
  d <- data.table::as.data.table(subdaily)
  # Days without daily extremes are dropped. Because the extremes are dated one day back (see
  # read_seasonal_subdaily()), that is the last day of the forecast, whose extremes would be
  # stamped on the day after it ends. The initialisation day keeps its extremes and is rebuilt
  # from them and its 06, 12 and 18 UTC samples (recon_one() works without the 00 UTC sample).
  d <- d[is.finite(temp_2m_min_k) & is.finite(temp_2m_max_k)]
  d[, month := data.table::month(date)]
  mh <- data.table::as.data.table(minmax_hours)
  d <- merge(d, mh, by = "month", all.x = TRUE)
  hrs6 <- c(0, 6, 12, 18)
  recon_one <- function(t00, t06, t12, t18, tmin, tmax, hmin, hmax) {
    # Missing 6-hourly samples are left out (on the initialisation day the fields of step 0
    # can be absent), so that no NA anchor enters the spline, where it would produce a spurious
    # spike on the first day. The day is rebuilt from the samples that are present; with fewer
    # than two it is held constant.
    t6 <- c(t00, t06, t12, t18); ok <- is.finite(t6)
    t6 <- t6[ok]; h6 <- hrs6[ok]
    if (length(t6) < 2L) return(rep(if (length(t6)) t6[1] else NA_real_, 24L))
    # The daily extremes are widened to include the 6-hourly samples, so that they are a true
    # minimum and maximum of the anchors (never inside the range of the samples).
    tmin <- min(tmin, t6, na.rm = TRUE); tmax <- max(tmax, t6, na.rm = TRUE)
    # The extremes come first: where hmin or hmax coincides with the hour of a 6-hourly sample,
    # !duplicated() below keeps the first occurrence, and it must be the extreme. With the
    # sample first, a minimum placed at 06 UTC would be replaced by the 06 UTC sample, which
    # raises the September and October minima by 0.42 K.
    h <- c(hmin, hmax, h6); t <- c(tmin, tmax, t6)
    o <- order(h); h <- h[o]; t <- t[o]
    keep <- !duplicated(h); h <- h[keep]; t <- t[keep]
    ext_h <- c(h - 24, h, h + 24); ext_t <- c(t, t, t)
    stats::splinefun(ext_h, ext_t, method = "monoH.FC")(0:23)
  }
  rows <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i]
    t2m <- recon_one(r$t00, r$t06, r$t12, r$t18, r$temp_2m_min_k, r$temp_2m_max_k, r$hmin, r$hmax)
    data.table::data.table(number = r$number,
      time_utc = as.POSIXct(r$date, tz = "UTC") + (0:23) * 3600, t2m = t2m,
      d2m = r$dewpoint_2m_k, u10 = r$wind_u10, v10 = r$wind_v10, tp = r$total_precipitation)
  })
  out <- data.table::rbindlist(rows)
  data.table::setorder(out, number, time_utc)
  out[]
}

#' The season rule: start and end of the season on a daily curve.
#'
#' The season is the sustained period of activity, not the time spent above a
#' fixed height. The curve is smoothed with a centred moving average of
#' `smooth_days` days, which removes fluctuations shorter than a month (where
#' the window is incomplete, at the two ends, the unsmoothed value is kept). A
#' low threshold is set just above the off-season floor, at
#' floor + amp_frac * (peak - floor), the floor and the peak being the minimum
#' and maximum of the smoothed curve. The season is the longest run of days at
#' or above the threshold, where runs separated by `gap_days` days or fewer
#' count as one. Brief warm spells in late winter (short runs) and short
#' dips in mid-season (merged) are thus ignored, which gives the broad season
#' that entomologists recognise. The rule depends only on the shape of the
#' curve, so it applies to a probability, a catch rate and an expected catch
#' alike (Materials and Methods, "Season Timing").
#'
#' @param prob_daily data.frame with `date` and the value column named by
#'   `prob_col`.
#' @param prob_col Name of the value column.
#' @param amp_frac Fraction of the way from the floor to the peak at which the
#'   threshold is set.
#' @param smooth_days Width of the moving average, in days.
#' @param gap_days Runs separated by this many days or fewer are merged.
#' @param abs_threshold A threshold to use in place of the curve's own, for
#'   example to read a forecast curve at the threshold of its year's reference
#'   curve, so that the two sets of dates are comparable.
#' @return list(start, end, threshold_used, floor, peak, length_days, smoothed);
#'   start and end are NA if no day reaches the threshold.
season_start_end_curve <- function(prob_daily, amp_frac = 0.10, smooth_days = 28L,
                                   gap_days = 14L, prob_col = "prob",
                                   abs_threshold = NULL) {
  d <- data.table::as.data.table(prob_daily)
  data.table::setnames(d, prob_col, "p", skip_absent = TRUE)
  data.table::setorder(d, date)
  d[, ps := data.table::frollmean(p, smooth_days, align = "center")]
  d[is.na(ps), ps := p]
  floor_ <- min(d$ps, na.rm = TRUE); peak <- max(d$ps, na.rm = TRUE)
  thr <- if (is.null(abs_threshold)) floor_ + amp_frac * (peak - floor_) else abs_threshold
  r <- rle(d$ps >= thr)
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  seg <- data.table::data.table(val = r$values, s = starts, e = ends)[val == TRUE]
  if (!nrow(seg)) return(list(start = as.Date(NA), end = as.Date(NA), threshold_used = thr,
                              floor = floor_, peak = peak, length_days = NA_integer_, smoothed = d$ps))
  m <- seg[1]
  for (i in seq_len(nrow(seg))[-1]) {
    if (seg$s[i] - m$e[nrow(m)] - 1 <= gap_days) m$e[nrow(m)] <- seg$e[i] else m <- rbind(m, seg[i])
  }
  m[, span := e - s + 1]; b <- m[which.max(span)]
  list(start = d$date[b$s], end = d$date[b$e], threshold_used = thr,
       floor = floor_, peak = peak, length_days = as.integer(d$date[b$e] - d$date[b$s]),
       smoothed = d$ps)
}

#' Season start and end for the season in progress, on the presence curve: the
#' curve to date against each outlook.
#'
#' The season rule (season_start_end_curve(): by default a 28-day moving
#' average, a threshold 10% of the way from the off-season floor to the peak,
#' the longest run, gaps of up to 14 days merged) is applied to the current
#' year. Because the year is incomplete, the curve that sets the threshold is a
#' composite: the curve under the weather that occurred up to its last day,
#' followed by the current outlook for the rest of the year. The start of the
#' season counts as observed once it lies at least half a smoothing window
#' before the last observed day; the end is a projection from the current
#' outlook. Each outlook of the year is read at the same threshold, and its
#' error is kept only for an event that it was issued before and that its days
#' reach (as in the sweep).
#'
#' @param extra_year make_seasonal_overlay_extra_year() output for the year.
#' @param seasonal_ma_outlook make_seasonal_ma_outlook() output (the current
#'   outlook).
#' @param year The season in progress.
#' @inheritParams season_start_end_curve
#' @return data.table, one row per outlook (the earlier ones and the current
#'   one), with attribute "summary": the last observed day, the start of the
#'   season on the composite curve and whether it is observed, the projected
#'   end, and the threshold.
make_seasonal_boundary_current_year <- function(extra_year, seasonal_ma_outlook, year = 2026L,
                                                amp_frac = 0.10, smooth_days = 28L, gap_days = 14L) {
  obs <- data.table::as.data.table(extra_year$obs_curves)[, list(date = as.Date(date), prob)]
  obs <- obs[format(date, "%Y") == as.character(year)]
  fc  <- data.table::as.data.table(extra_year$fc_curves)[, date := as.Date(date)]
  # The outlook enters the composite on the same statistic as the observed curve, a posterior
  # mean: the mean over ensemble members of the per-member posterior means. The pooled median
  # (`combined.med`) would not do. It sits below the mean at the winter floor, and on a curve
  # of small amplitude mixing the two statistics shifts the threshold enough to move the start
  # of the season by weeks.
  cur <- data.table::as.data.table(seasonal_ma_outlook)[, list(prob = mean(per_member.ma_prob)),
                                                        by = list(date = as.Date(per_member.date))][order(date)]
  last_obs <- max(obs$date)
  comp <- rbind(obs, cur[date > last_obs])[order(date)]
  comp <- comp[format(date, "%Y") == as.character(year)]
  sb <- season_start_end_curve(comp, amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days)
  thr <- sb$threshold_used
  start_observed <- !is.na(sb$start) && sb$start <= last_obs - smooth_days / 2
  score <- function(f, label, init_date) {
    s <- season_start_end_curve(f, abs_threshold = thr, smooth_days = smooth_days, gap_days = gap_days)
    hz <- max(f$date)
    data.table::data.table(
      init = label, init_date = init_date, horizon_end = hz,
      fc_start = s$start, fc_end = s$end,
      brackets_start = !is.na(sb$start) && init_date < sb$start && hz > sb$start,
      brackets_end   = !is.na(sb$end)   && init_date < sb$end   && hz > sb$end,
      start_err_days = if (!is.na(sb$start)) as.integer(s$start - sb$start) else NA_integer_,
      end_err_days   = if (!is.na(sb$end))   as.integer(s$end - sb$end)     else NA_integer_)
  }
  rows <- lapply(sort(unique(fc$init_month)), function(im) {
    f <- fc[init_month == im, list(date, prob = fc_med)][order(date)]
    score(f, sprintf("%d-%02d", year, im), min(f$date))
  })
  rows[[length(rows) + 1]] <- score(cur[order(date)], "current outlook", min(cur$date))
  out <- data.table::rbindlist(rows)
  out[brackets_start == FALSE, start_err_days := NA_integer_]
  out[brackets_end == FALSE, end_err_days := NA_integer_]
  attr(out, "summary") <- list(year = year, last_observed = last_obs,
                               season_start = sb$start, start_observed = start_observed,
                               season_end_projected = sb$end, threshold = thr,
                               floor = sb$floor, peak = sb$peak)
  message(sprintf("season %d: start %s (%s) | projected end %s (from the current outlook) | threshold %.4f",
                  year, sb$start, if (start_observed) "observed" else "not yet observed", sb$end, thr))
  out
}

#' The article's supplementary figure of the skill of presence forecasts, in two
#' panels: (A) skill by issue month (make_seasonal_skill_lead_plot()) and
#' (B) skill by the lead of each record (make_seasonal_skill_by_lead_plot()).
#' @return Path of the saved PNG.
make_seasonal_skill_panels_plot <- function(sweep, path_to_article_plots,
                                            file = "seasonal_skill_panels.png") {
  pa <- make_seasonal_skill_lead_plot(sweep, path_to_article_plots, plot_only = TRUE)
  pb <- make_seasonal_skill_by_lead_plot(sweep, path_to_article_plots, plot_only = TRUE)
  pg <- cowplot::plot_grid(pa, pb, ncol = 1, labels = c("A", "B"), align = "v")
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, pg, width = 9, height = 9.5, dpi = 150, bg = "white")
  this_path
}

