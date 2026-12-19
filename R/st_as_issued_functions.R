# ============================================================================
# The models as they would have been fitted on an issue date ("as issued").
# ----------------------------------------------------------------------------
# A forecast issued on a given day may only use what was known that day. For the
# smart-trap model that means a refit on the trap-hours and the weather recorded
# before the issue date. The second half of the file does the same for the whole
# chain of three models (fit_chain_as_of()).
#
# The smart-trap model has no citywide year level. Its device-by-year intercepts
# absorb year-to-year differences within a device and, like the device
# intercepts, are left out of every prediction. An as-issued model therefore
# differs from the model fit on all data only in what the record up to the
# issue date says about the weather and seasonal curves.
#
# The functions also accept a smart-trap model object fitted with a citywide
# year level (a random walk over years: `year_term = "rw1"` in
# make_st_model_inla() and .st_fit_lfo()). Only for such an object do
# st_as_of_levels(), st_level_scale_draws() and the argument `level_year` have
# an effect: with the models of the article the first returns an empty table,
# the second returns ones and the third is ignored.
#
# st_model_as_of()             one refit (about 20 s on the full record), returned slim
# st_daily_signal_as_issued()  the daily citywide signal that such a model gives
# st_models_as_of()            a named list of refits, keyed by issue date
# st_as_of_pick()              the refit of one issue date out of such a list
# st_as_of_levels()            the year levels of each refit (see above)
# st_level_scale_draws()       multiplicative draws of the issue year's level (see above)
# ============================================================================

#' The smart-trap model as issued on a date: refit on the trap-hours and the weather dated
#' before it.
#'
#' @param issue_date Date of issue; trap-hours and weather strictly before it are used.
#' @param st_hourly_model_data The trap-hour table on which the smart-trap model is fitted
#'   (target `sts_hourly_era5_model_data_zt24`).
#' @param era5_bcn_hourly Hourly weather record (for the humidity terms).
#' @param merge_renames Passed to the fit: whether device identifiers that look like renames
#'   are merged into the identifiers they replace (off by default).
#' @param min_trap_hours Below this many trap-hours before the issue date no model is returned
#'   (the smart-trap network started in July 2020, so no forecast before then can be made as
#'   issued).
#' @param slim Keep only the summaries of the fit that an as-issued signal needs.
#' @param year_term As in .st_fit_lfo(); the default, "trap_year", is the model of the article.
#' @return A model list shaped like ST_MODEL_MAIN (`fit`, `meta`), with `meta$issue_date` and
#'   `meta$as_issued = TRUE`; NULL when there is not enough record.
st_model_as_of <- function(issue_date, st_hourly_model_data, era5_bcn_hourly,
                           merge_renames = FALSE, min_trap_hours = 5000L, slim = TRUE,
                           year_term = "trap_year") {
  t0 <- as.Date(issue_date)
  d <- data.table::as.data.table(st_hourly_model_data)
  d <- d[as.Date(date_local) < t0]
  if (nrow(d) < min_trap_hours) {
    message(sprintf("st_model_as_of(%s): %d trap-hours before the issue date (< %d); no as-issued model.",
                    format(t0), nrow(d), as.integer(min_trap_hours)))
    return(NULL)
  }
  e <- data.table::as.data.table(era5_bcn_hourly)
  tcol <- if ("time_utc" %in% names(e)) "time_utc" else "date_hour_utc"
  e <- e[as.Date(get(tcol)) < t0]
  cad <- suppressWarnings(st_device_cadence(d))          # the devices' pulse cadence as known on the issue date
  m <- suppressWarnings(.st_fit_lfo(as.data.frame(d), as.data.frame(e), cadence = cad,
                                    merge_renames = merge_renames,
                                    forecast_years = as.integer(format(t0, "%Y")),
                                    year_term = year_term))
  m$meta$issue_date <- t0
  m$meta$as_issued <- TRUE
  m$meta$n_trap_hours <- nrow(m$fit$.args$data)
  # A full INLA fit of this model takes about 1 GB (it carries its data and its sampling
  # configuration). An as-issued signal needs only the posterior means and standard deviations
  # of the model's components, all of which are in `meta` and in the summary of the fixed
  # effects: only those are kept.
  if (isTRUE(slim)) m$fit <- list(summary.fixed = m$fit$summary.fixed, summary.hyperpar = m$fit$summary.hyperpar)
  m
}

#' Daily citywide smart-trap signal from an as-issued model: the sum over the hours of a day of
#' the expected hourly count at the posterior means of the model's components
#' (predict_st_inla()). It is the quantity that the pipeline reports as `st_daily_total` for the
#' model fit on all data and that the Mosquito Alert model takes as its covariate. Nothing is
#' sampled from the posterior, so the function works on a slim model.
#' @param st_model An as-issued smart-trap model (st_model_as_of()).
#' @param hourly_grid Citywide hourly grid (make_sts_hourly_pred_grid_from_era5(), with
#'   `test_pulse` set to the reference sampling effort, in trap-equivalents, and the humidity
#'   columns added).
#' @param level_year Ignored unless the model object has a citywide year level.
#' @return data.table(date, st_hr_total_pp).
st_daily_signal_as_issued <- function(st_model, hourly_grid, level_year = NULL) {
  g <- as.data.frame(hourly_grid)
  if (!"date_local" %in% names(g)) {
    if ("date_hour_local" %in% names(g)) g$date_local <- lubridate::as_date(g$date_hour_local)
    else stop("st_daily_signal_as_issued(): the grid needs date_local or date_hour_local")
  }
  g <- g[stats::complete.cases(g[, intersect(c("temp_2m_c", "windspeed", "zt24_mid"), names(g)), drop = FALSE]), , drop = FALSE]
  g$zt24_mid <- g$zt24_mid %% 24
  mu <- predict_st_inla(st_model, g, level_year = level_year)$st_hourly_pred
  out <- data.table::data.table(date = lubridate::as_date(g$date_local), mu = mu)[, .(st_hr_total_pp = sum(mu)), by = date]
  data.table::setorder(out, date)
  out[]
}

#' Refits for several issue dates. Dates without enough record are dropped (with a message).
#' @return Named list keyed by format(issue_date, "%Y-%m-%d").
st_models_as_of <- function(issue_dates, st_hourly_model_data, era5_bcn_hourly, ...) {
  dts <- sort(unique(as.Date(issue_dates)))
  out <- lapply(dts, function(t0) st_model_as_of(t0, st_hourly_model_data, era5_bcn_hourly, ...))
  names(out) <- format(dts, "%Y-%m-%d")
  out[!vapply(out, is.null, logical(1))]
}

#' The as-issued model of one issue date, out of a list built by st_models_as_of() (or the
#' chain, out of a list built by fit_chains_as_of()). If the list has no entry for the date, the
#' latest one dated before it is returned; NULL if there is none.
st_as_of_pick <- function(models, issue_date) {
  if (is.null(models) || !length(models)) return(NULL)
  k <- as.Date(names(models)); t0 <- as.Date(issue_date)
  ok <- which(k <= t0); if (!length(ok)) return(NULL)
  models[[ok[which.max(k[ok])]]]
}

#' The year levels of each refit, one row per issue date and year, for model objects with a
#' citywide year level. The models of the article have none, and the table is then empty.
st_as_of_levels <- function(models) {
  out <- data.table::rbindlist(lapply(names(models), function(k) {
    m <- models[[k]]; ys <- m$meta$yr_smooth; if (is.null(ys)) return(NULL)
    data.table::data.table(issue_date = as.Date(k), year = m$meta$year_levels, level = ys$mean, sd = ys$sd,
                           n_trap_hours = m$meta$n_trap_hours)
  }))
  # models without a citywide year level: an empty table with the same columns
  if (!nrow(out)) out <- data.table::data.table(issue_date = as.Date(character()), year = integer(), level = numeric(),
                                                sd = numeric(), n_trap_hours = integer())
  out[]
}

#' Multiplicative draws of the issue year's level around its posterior mean, for a smart-trap
#' model object with a citywide year level. The models of the article have none, and the
#' function then returns ones.
#'
#' The year node enters the smart-trap predictor additively on the log scale and is the same for
#' every hour of the year, so its uncertainty multiplies the whole daily signal by exp(delta),
#' with delta ~ N(0, sd of the node): one draw shifts the whole curve. The factor has median 1,
#' so the median of a band built with it stays on the central curve (the signal at the posterior
#' mean of the log-scale predictor, that is, at its posterior median).
#' @return Numeric vector of length n (all 1 when the model has no year level).
st_level_scale_draws <- function(st_model, year, n, seed = 1L) {
  ys <- st_model$meta$yr_smooth; yl <- st_model$meta$year_levels
  if (is.null(ys) || !length(yl)) return(rep(1, n))
  i <- match(as.integer(year), yl); if (is.na(i)) i <- length(yl)      # a year without a node takes the last one
  s <- ys$sd[i]; if (!is.finite(s) || s <= 0) return(rep(1, n))
  set.seed(as.integer(seed)); exp(stats::rnorm(n, mean = 0, sd = s))
}

# ============================================================================
# The whole chain as of an issue date: a forecast is as issued only if all
# three models behind it were fitted on what was known that day.
#   smart-trap model   trap-hours and weather before the date      (about 25 s)
#   presence model     (the Mosquito Alert model) reports and pseudoabsences
#                      before the date, with the as-issued smart-trap signal as
#                      its covariate                                (about 15 s)
#   count model        (the BG trap model) collections that ended before the
#                      date, with the as-issued presence model's predictor at
#                      the trap sites and the as-issued smart-trap signal in its
#                      zero-inflation part
#                      (about 2 min for the predictor, 2-3 min for the fit)
# "Known that day" is judged by the record's own date: a report by its creation
# date, a collection by its end date. In practice the expert validation of
# reports and the laboratory identification of trap catches arrive later. The
# sampling effort, the effort model and the draw of pseudoabsences are taken as
# they stand: the density of the draw is proportional to effort on every date,
# so its subset before a date is what a draw made on that date at the same rate
# would give.
# ============================================================================

#' A smart-trap daily table shaped like the pipeline's citywide daily predictions, from an
#' as-issued signal (for make_ma_bg_preds_sds() and make_bg_model_data()).
.as_issued_st_daily_table <- function(sig) {
  data.frame(date = as.Date(sig$date), st_daily_total = sig$st_hr_total_pp, st_daily_total_sd = NA_real_,
             st_daily_total_pp = sig$st_hr_total_pp, st_daily_total_pp_sd = NA_real_)
}

#' Fit the chain of three models as of an issue date.
#'
#' @param issue_date Date of issue.
#' @param st_hourly_model_data,era5_bcn_hourly Inputs of the smart-trap model.
#' @param obs_hourly_grid The citywide hourly grid under the weather that occurred (target
#'   `sts_hourly_citywide_hourly_pred_grid_2018_2025`).
#' @param tp_ref Reference sampling effort of the citywide grid (target `seasonal_test_pulse_ref`).
#' @param D Modelling data of the presence model (target `D_mod_df_M10_sts_hourly_predictive_full`).
#' @param car_grid,W_barri,prediction_points Spatial inputs of the presence model.
#' @param bg_wrangled,MA_daily_total,fixed_asdm_se Inputs of the count model; `with_bg = FALSE`
#'   stops after the presence model (a forecast on the presence scale needs no count model).
#' @param eta_clamp_prob Prediction clamp of the count model (as for BG_MODEL_MAIN).
#' @param keep "slim" keeps what a forecast at the city-representative baseline needs (the
#'   smart-trap model's `meta`, the presence model's fixed-effect draws and scaling constants,
#'   the count fit); "full" also keeps the presence fit, for predictions with random effects, as
#'   the sweep and the backtest need.
#' @param ndraws_ma Fixed-effect draws stored with the presence model.
#' @param nchains,threads_per_chain,iter,ncores Sampler settings of the count model, and the
#'   cores used for its predictor at the trap sites.
#' @param with_bg Fit the count model too (FALSE: stop after the presence model).
#' @param seed Seed of INLA's posterior sampler, for the presence model's draws and for the training
#'   data of the count model.
#' @return list(issue_date, st, st_signal, ma, bg, info). NULL when there is no smart-trap
#'   model for the date or fewer than two years of reports before it; `bg` is NULL when fewer
#'   than 100 collections precede the date.
fit_chain_as_of <- function(issue_date, st_hourly_model_data, era5_bcn_hourly, obs_hourly_grid, tp_ref,
                            D, car_grid, W_barri, prediction_points,
                            bg_wrangled = NULL, MA_daily_total = NULL, fixed_asdm_se = NULL,
                            eta_clamp_prob = NULL, with_bg = TRUE, keep = c("slim", "full"),
                            ndraws_ma = 500L, nchains = 4L, threads_per_chain = 2L, iter = 2000L,
                            ncores = 4L, seed = 1L) {
  keep <- match.arg(keep); t0 <- as.Date(issue_date)
  ## 1. smart traps
  st <- st_model_as_of(t0, st_hourly_model_data, era5_bcn_hourly); if (is.null(st)) return(NULL)
  g <- data.table::as.data.table(obs_hourly_grid)
  if (!"date_local" %in% names(g)) g[, date_local := lubridate::as_date(date_hour_local)]
  g <- g[as.Date(date_local) < t0]; g[, test_pulse := tp_ref]
  sig <- st_daily_signal_as_issued(st, g)
  ## 2. presence model on the as-issued signal
  Dt <- data.table::as.data.table(D); Dt[, date := as.Date(date)]; Dt <- Dt[date < t0]
  Dt[, st_hr_total_pp := sig$st_hr_total_pp[match(date, sig$date)]]
  Dt <- Dt[!is.na(st_hr_total_pp)]
  if (data.table::uniqueN(as.integer(as.character(Dt$year))) < 2L) {
    message(sprintf("fit_chain_as_of(%s): fewer than two years of reports before the issue date.", format(t0))); return(NULL) }
  yr0 <- as.integer(format(t0, "%Y"))
  ma <- make_ma_model_inla(as.data.frame(Dt), car_grid, W_barri, prediction_points, forecast_to = yr0, config = TRUE)
  samp <- inla_sample_seeded(ma$fit, ndraws_ma, seed = seed, verbose = FALSE)
  rn <- rownames(samp[[1]]$latent); fx <- which(rn %in% c("(Intercept):1", "st_z:1", "dgr_z:1", "st_z:dgr_z:1"))
  ma$fixed_samples <- lapply(samp, function(s) list(latent = s$latent[fx, , drop = FALSE]))
  ma$as_issued <- TRUE; ma$issue_date <- t0
  info <- list(issue_date = t0, st_trap_hours = st$meta$n_trap_hours, st_levels = st_as_of_levels(stats::setNames(list(st), format(t0))),
               ma_presences = sum(Dt$presence %in% TRUE), ma_pseudoabsences = sum(Dt$presence %in% FALSE),
               ma_fixed = ma$fit$summary.fixed[, c("mean", "sd")])
  ## 3. count model on the as-issued presence predictor at the trap sites
  bg <- NULL
  if (isTRUE(with_bg)) {
    if (is.null(bg_wrangled)) stop("fit_chain_as_of(): with_bg = TRUE needs bg_wrangled")
    bw <- data.table::as.data.table(if (inherits(bg_wrangled, "sf")) sf::st_drop_geometry(bg_wrangled) else bg_wrangled)
    bw[, date := as.Date(date)]; bw <- bw[date < t0]
    if ("pseudo" %in% names(bw)) bw <- bw[!(pseudo %in% TRUE)]
    if (nrow(bw) >= 100L) {
      std <- .as_issued_st_daily_table(sig)
      eta_tr <- make_ma_bg_preds_sds(bg = bw, M10 = ma, sts_hourly_citywide_daily_preds = std,
                                     fixed_asdm_se = fixed_asdm_se, ncores = ncores, inla_seed = seed)
      bmd <- make_bg_model_data(bg = bw, ma_bg_preds_sds = eta_tr, M10 = ma, MA_daily_total = MA_daily_total,
                                sts_hourly_citywide_daily_preds_predictive = std)
      bg <- make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
        bg_model_data = bmd, nchains = nchains, threads_per_chain = threads_per_chain, iter = iter,
        use_me = TRUE, effort_term = "quad_raw", include_ma7 = FALSE, shape_eta = FALSE, zi_signal = TRUE)
      bg <- set_bg_eta_clamp(bg, eta_clamp_prob)
      bg <- set_bg_st_signal(bg, sig)               # the as-issued signal, for dates in the record; a forecast brings its own signal
      info$bg_collections <- nrow(bg$data); info$bg_fixed <- brms::fixef(bg)[, c("Estimate", "Est.Error")]
    } else message(sprintf("fit_chain_as_of(%s): %d collections before the issue date; no count model.", format(t0), nrow(bw)))
  }
  if (keep == "slim") ma$fit <- list(summary.fixed = ma$fit$summary.fixed)      # the fit itself takes about 110 MB
  list(issue_date = t0, st = st, st_signal = sig, ma = ma, bg = bg, info = info)
}

#' Chains for several issue dates (dates for which fit_chain_as_of() returns NULL are dropped).
#' @return Named list keyed by format(issue_date, "%Y-%m-%d").
fit_chains_as_of <- function(issue_dates, ...) {
  dts <- sort(unique(as.Date(issue_dates)))
  out <- lapply(dts, function(t0) { message("as-issued chain: ", format(t0)); fit_chain_as_of(t0, ...) })
  names(out) <- format(dts, "%Y-%m-%d"); out[!vapply(out, is.null, logical(1))]
}

#' One row per chain: what was known on each issue date (trap-hours, reports and collections
#' before it) and the main coefficients of the refit models. The two columns for the smart-trap
#' year level are NA for the models of the article.
as_issued_chain_summary <- function(chains) {
  data.table::rbindlist(lapply(chains, function(ch) { i <- ch$info; lv <- i$st_levels[year == as.integer(format(i$issue_date, "%Y"))]
    data.table::data.table(issue_date = i$issue_date, st_trap_hours = i$st_trap_hours,
      st_level_issue_year = if (nrow(lv)) lv$level else NA_real_, st_level_sd = if (nrow(lv)) lv$sd else NA_real_,
      ma_presences = i$ma_presences, ma_pseudoabsences = i$ma_pseudoabsences,
      ma_intercept = i$ma_fixed["(Intercept)", "mean"], ma_st_slope = i$ma_fixed["st_z", "mean"],
      bg_collections = if (is.null(i$bg_collections)) NA_integer_ else i$bg_collections,
      bg_eta_slope = if (is.null(i$bg_fixed)) NA_real_ else i$bg_fixed[grep("^me", rownames(i$bg_fixed))[1], "Estimate"]) }), fill = TRUE)
}
