# ============================================================================
# Where the forecast errors come from: extra lines beside the forecasts of past seasons
# ----------------------------------------------------------------------------
# scripts/run_forecast_vs_best_estimate.R compares, for each season and issue date,
#   the forecast          ("operational"): the three models refit on the records dated before the issue date,
#                                          driven by the seasonal weather forecast (SEAS5, mean over the members);
#   the same refit models ("perfect")    : driven by the weather that occurred (ERA5-Land);
#   the best estimate     (reference)    : the models fit on all data, driven by the weather that occurred.
# This script adds the lines that separate the sources of error. It refits the same as-issued models and writes
# its own file: the stored forecasts are read, never written.
#   final_fc, final_obs  : the models fit on all data, under the seasonal forecast and under the weather that
#                          occurred. Their ratio is what the weather forecast alone does to a prediction when the
#                          models are not in question.
#   asissued_fc_finalbg, asissued_obs_finalbg : the as-issued smart-trap and presence models with the count model
#                          fit on all data. Beside the stored lines, they show what the as-issued count model adds.
#   operational, perfect : recomputed for the seasons named in FEA_BG_YEARS (default: the season in progress),
#                          over the days observed. The stored file has no "perfect" line for that season, because
#                          its window runs to 30 November.
#   reference            : recomputed, as a check.
# Days: from the issue date to the earliest of day 180, 30 November and the last observed day.
# The script checks itself against the stored file: the presence values of its as-issued lines and its reference
# must reproduce the stored ones (the refits are deterministic up to INLA's numerical noise).
#
#   Rscript scripts/run_forecast_error_arms.R
# then scripts/forecast_error_sources.R for the tables.
# Environment (defaults): FEA_YEARS (2021:2026), FEA_CUTS (2,4,6,8), FEA_BG_YEARS (2026), FEA_OUT (data/seasonal),
# FVBE_NDRAWS (100) and FVBE_N_MEMBERS (51) as in the script above. Needs the pipeline's store and the SEAS5 files.
# About 2 to 3 hours.
# ============================================================================

suppressMessages({library(targets); library(data.table); library(sf); library(brms); library(INLA)})
targets::tar_load_globals()
invisible(lapply(list.files("R", pattern = "[.]R$", full.names = TRUE), source))
OUT <- Sys.getenv("FEA_OUT", "data/seasonal"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
int_env <- function(nm, default) as.integer(strsplit(Sys.getenv(nm, default), "[, ]+")[[1]])
YEARS <- int_env("FEA_YEARS", "2021,2022,2023,2024,2025,2026"); CUTS <- int_env("FEA_CUTS", "2,4,6,8"); BG_YEARS <- int_env("FEA_BG_YEARS", "2026")
NDRAWS <- as.integer(Sys.getenv("FVBE_NDRAWS", "100")); N_MEMBERS <- as.integer(Sys.getenv("FVBE_N_MEMBERS", "51"))
stamp <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

## ---- inputs, as scripts/run_forecast_vs_best_estimate.R loads them ---------------------
tar_load(c(D_mod_df_M10_sts_hourly_predictive_full, car_grid, W_barri, prepared_prediction_points_100m,
           sts_hourly_citywide_daily_preds_predictive_full_2018_2025, era5_bcn_hourly,
           seasonal_test_pulse_ref, BG_MODEL_MAIN, MA_daily_total,
           sts_hourly_era5_model_data_zt24, sts_hourly_citywide_hourly_pred_grid_2018_2025, bg_wrangled,
           fixed_asdm_se, bg_eta_clamp_prob))
D <- as.data.table(D_mod_df_M10_sts_hourly_predictive_full); D[, date := as.Date(date)]; D[, yr := year(date)]
st_covs <- as.data.table(extract_st_citywide_daily_covs(as.data.table(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))
st_covs[, date := as.Date(date)]; last_obs <- max(st_covs$date)
st_lk <- setNames(st_covs$st_hr_total_pp, as.character(st_covs$date)); st_med <- median(st_lk, na.rm = TRUE)
st_covs[, `:=`(yr = year(date), yday = yday(date))]
cl <- st_covs[yr <= 2025, .(m = mean(st_hr_total_pp, na.rm = TRUE)), by = yday]; clim_lk <- setNames(cl$m, as.character(cl$yday))
mad <- as.data.table(MA_daily_total); mad[, date := as.Date(date)]; setorder(mad, date); mad[is.na(MA_total), MA_total := 0]
mad[, MA_total_7d := RcppRoll::roll_sum(MA_total, 7, fill = 0, align = "right")]; ma7_lk <- setNames(mad$MA_total_7d, as.character(mad$date))
n_fill <- 0L
# The same 150 points as the stored forecasts: the same seed, and the same calls in the same order.
set.seed(1)
rp <- as.data.table(sf::st_drop_geometry(prepared_prediction_points_100m)); if ("year" %in% names(rp)) rp <- rp[year == 2023]
rp <- rp[sample(.N, min(150, .N))][, .(grid_ID, BARRI, code_2018, dist_nearest_private_green)]

# Citywide daily presence probability and expected catch at the 150 points, from a presence model (`fit`, with its
# posterior draws `ms`), a daily smart-trap signal (`st_vec`, named by date) and a count model. The code of this
# function is that of scripts/run_forecast_vs_best_estimate.R.
predict_both <- function(fit, ms, weeks, st_vec, t, BG_MODEL_MAIN = get("BG_MODEL_MAIN", envir = globalenv())) {
  nd <- CJ(idx = seq_len(nrow(rp)), date = weeks); nd <- cbind(rp[nd$idx], date = nd$date)
  nd[, st_hr_total_pp := st_vec[as.character(date)]]
  if (anyNA(nd$st_hr_total_pp)) {
    n_fill <<- n_fill + nd[is.na(st_hr_total_pp), uniqueN(date)]
    warning(sprintf("predict_both(%d): %d date(s) without a smart-trap signal set to the record's median (%s ..)", t, nd[is.na(st_hr_total_pp), uniqueN(date)],
                    format(nd[is.na(st_hr_total_pp), min(date)])), call. = FALSE)
    nd[is.na(st_hr_total_pp), st_hr_total_pp := st_med]
  }
  nd[, year := t]
  ep <- inla_ma_epred(fit, nd, .samples = ms); eta <- qlogis(pmin(pmax(ep, 1e-6), 1 - 1e-6))
  agg <- nd[, .(cols = list(.I)), by = date]
  ma <- agg[, { cd <- rowMeans(ep[, cols[[1]], drop = FALSE]); .(ma_val = mean(cd)) }, by = date]
  nd[, `:=`(mean_ma_mean_prob = colMeans(ep), mean_ma_mean_prob_sd = apply(ep, 2, sd),
            mean_ma_mean_eta = colMeans(eta), mean_ma_mean_eta_sd = apply(eta, 2, sd))]
  nd[, MA_total_7d := ma7_lk[as.character(date)]][is.na(MA_total_7d), MA_total_7d := 0][, `:=`(trap_year = "x", trapping_effort = 1)]
  nd2 <- prepare_newdata_for_bg_model(BG_MODEL_MAIN, nd)
  ids <- .bg_aligned_draw_ids(BG_MODEL_MAIN, nrow(eta))
  ce <- bg_epred_latent_eta(BG_MODEL_MAIN, nd2, eta_draws = eta[seq_along(ids), , drop = FALSE], draw_ids = ids, re_formula = NA, allow_new_levels = TRUE, prepared = TRUE)
  bg <- agg[, { cd <- rowMeans(ce[, cols[[1]], drop = FALSE]); .(bg_val = mean(cd)) }, by = date]
  merge(ma, bg, by = "date")
}

## ---- the models fit on all data ---------------------------------------------------------
stamp("presence model on all data")
fit_all <- make_ma_model_inla(as.data.frame(D), car_grid, W_barri, prepared_prediction_points_100m, forecast_to = 2026L, config = TRUE)
ms_all <- inla_sample_seeded(fit_all$fit, NDRAWS, seed = 1L, verbose = FALSE)
# The smart-trap model on the whole record, in the light form of the as-issued models (posterior means of its
# components), so that its signal under a seasonal forecast is computed exactly as an as-issued model's is.
stamp("smart-trap model on all data")
st_all <- st_model_as_of(last_obs + 1L, sts_hourly_era5_model_data_zt24, era5_bcn_hourly)
stopifnot(!is.null(st_all))

## ---- one season and issue date at a time -----------------------------------------------
stored <- readRDS(file.path("data", "seasonal", "forecast_vs_best_estimate.Rds"))
out <- list(); sigs <- list()
for (t in YEARS) for (m in CUTS) {
  cutoff <- as.Date(sprintf("%04d-%02d-01", t, m))
  end <- min(cutoff + 179L, as.Date(sprintf("%d-11-30", t)), last_obs)
  if (end < cutoff + 13L) { stamp("%d-%02d: fewer than 14 observed days, skipped", t, m); next }
  wk <- seq(cutoff, end, by = "day")
  stamp("%d-%02d: as-issued models (%s count model), %d days", t, m, if (t %in% BG_YEARS) "with their" else "without a", length(wk))
  ch <- tryCatch(fit_chain_as_of(cutoff, sts_hourly_era5_model_data_zt24, era5_bcn_hourly,
                                 sts_hourly_citywide_hourly_pred_grid_2018_2025, seasonal_test_pulse_ref,
                                 D_mod_df_M10_sts_hourly_predictive_full, car_grid, W_barri, prepared_prediction_points_100m,
                                 bg_wrangled = bg_wrangled, MA_daily_total = MA_daily_total, fixed_asdm_se = fixed_asdm_se,
                                 eta_clamp_prob = bg_eta_clamp_prob, with_bg = t %in% BG_YEARS, keep = "full", ndraws_ma = NDRAWS),
                 error = function(e) { cat("  chain failed", t, m, ":", conditionMessage(e), "\n"); NULL })
  if (is.null(ch)) { stamp("%d-%02d: no as-issued models, skipped", t, m); next }
  fit <- ch$ma; st_t <- ch$st; bg_t <- ch$bg
  ms <- inla_sample_seeded(fit$fit, NDRAWS, seed = 1L, verbose = FALSE)
  sd <- tryCatch(read_seasonal_forecast_wide(t, m), error = function(e) NULL)
  if (is.null(sd)) { stamp("%d-%02d: no seasonal forecast file, skipped", t, m); next }
  era_before <- as.data.table(era5_bcn_hourly)[as.Date(time_utc) < cutoff]
  # The signal under the seasonal forecast: one signal per ensemble member, averaged over the members. A day the
  # forecast does not give (its first day has no daily extremes) takes the day-of-year mean of `clim`.
  sig_fc <- function(st_model, clim) {
    fc <- as.data.table(seasonal_forecast_st_signal(sd, era_before, st_model, test_pulse_ref = seasonal_test_pulse_ref, n_members = N_MEMBERS))
    fcm <- fc[, .(v = mean(st_hr_total_pp)), by = date]; lk <- setNames(fcm$v, as.character(as.Date(fcm$date)))
    v <- vapply(as.character(wk), function(ds) { x <- lk[ds]; if (is.na(x)) x <- clim[as.character(yday(as.Date(ds)))]; if (is.na(x)) x <- clim_lk[as.character(yday(as.Date(ds)))]; as.numeric(x) }, numeric(1))
    names(v) <- as.character(wk); v
  }
  # The signal under the weather that occurred.
  sig_obs <- function(st_model) { sg <- st_citywide_daily_signal(st_model, era5_bcn_hourly, seasonal_test_pulse_ref, format(cutoff), format(end))
    setNames(sg$st_hr_total_pp, as.character(sg$date)) }
  cl_t <- as.data.table(ch$st_signal)[, .(m = mean(st_hr_total_pp, na.rm = TRUE)), by = .(yday = yday(date))]; clim_t <- setNames(cl_t$m, as.character(cl_t$yday))
  s <- list(asissued_fc = sig_fc(st_t, clim_t), asissued_obs = sig_obs(st_t), final_fc = sig_fc(st_all, clim_lk), final_obs = sig_obs(st_all))
  sigs[[length(sigs) + 1L]] <- data.table(year = t, cutoff_month = m, date = wk, asissued_fc = s$asissued_fc[as.character(wk)], asissued_obs = s$asissued_obs[as.character(wk)],
                                          final_fc = s$final_fc[as.character(wk)], final_obs = s$final_obs[as.character(wk)], stored_all_data = st_lk[as.character(wk)])
  arms <- list(
    asissued_fc_finalbg  = predict_both(fit, ms, wk, s$asissued_fc, t),
    asissued_obs_finalbg = predict_both(fit, ms, wk, s$asissued_obs, t),
    final_fc             = predict_both(fit_all, ms_all, wk, s$final_fc, t),
    final_obs            = predict_both(fit_all, ms_all, wk, s$final_obs, t),
    reference            = predict_both(fit_all, ms_all, wk, st_lk, t))
  if (!is.null(bg_t)) {
    arms$operational <- predict_both(fit, ms, wk, s$asissued_fc, t, bg_t)
    arms$perfect     <- predict_both(fit, ms, wk, s$asissued_obs, t, bg_t)
  }
  res <- rbindlist(lapply(names(arms), function(a) { x <- copy(arms[[a]]); x[, line := a]; x }))
  res[, `:=`(year = t, cutoff_month = m)]; out[[length(out) + 1L]] <- res
  saveRDS(list(arms = rbindlist(out), signals = rbindlist(sigs)), file.path(OUT, "forecast_error_arms_partial.rds")); gc(FALSE)
}
arms <- rbindlist(out); signals <- rbindlist(sigs)

## ---- the check against the stored forecasts --------------------------------------------
# The presence values do not depend on the count model, so the as-issued lines computed here with the count model
# fit on all data must reproduce the stored "operational" and "perfect" presence values, and the reference its own.
sf_ <- as.data.table(stored$forecasts)[, .(year, cutoff_month, date = as.Date(date), line, ma_stored = ma_val, bg_stored = bg_val)]
sr_ <- as.data.table(stored$reference)[, .(date = as.Date(date), ma_stored = ma_val, bg_stored = bg_val)]
cmp <- function(here, stored_line, value) {
  x <- merge(arms[line == here], if (stored_line == "reference") sr_ else sf_[line == stored_line], by = if (stored_line == "reference") "date" else c("year", "cutoff_month", "date"))
  if (!nrow(x)) return(data.table(here = here, stored = stored_line, value = value, n = 0L, max_abs_log_ratio = NA_real_, mean_abs_log_ratio = NA_real_))
  r <- abs(log(x[[if (value == "presence") "ma_val" else "bg_val"]] / x[[if (value == "presence") "ma_stored" else "bg_stored"]]))
  data.table(here = here, stored = stored_line, value = value, n = nrow(x), max_abs_log_ratio = max(r), mean_abs_log_ratio = mean(r))
}
check <- rbind(cmp("asissued_fc_finalbg", "operational", "presence"), cmp("asissued_obs_finalbg", "perfect", "presence"),
               cmp("reference", "reference", "presence"), cmp("reference", "reference", "count"),
               cmp("operational", "operational", "presence"), cmp("operational", "operational", "count"))
cat("\nReproduction of the stored forecasts (absolute log ratio; 0 = identical):\n"); print(check)

saveRDS(list(arms = arms, signals = signals, check = check,
             meta = list(built = as.character(Sys.Date()), years = YEARS, cutoffs = CUTS, bg_years = BG_YEARS, n_rep_points = nrow(rp), ndraws = NDRAWS,
                         n_members = N_MEMBERS, last_obs = last_obs, n_dates_signal_filled = n_fill, stored_built = stored$meta$built)),
        file.path(OUT, "forecast_error_arms.Rds"))
unlink(file.path(OUT, "forecast_error_arms_partial.rds"))
stamp("saved %s", file.path(OUT, "forecast_error_arms.Rds"))
