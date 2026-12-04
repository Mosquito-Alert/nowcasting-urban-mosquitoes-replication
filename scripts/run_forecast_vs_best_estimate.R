# ============================================================================
# Forecasts issued for past seasons, compared with the best estimate (the backtest)
# ----------------------------------------------------------------------------
# Produces data/seasonal/forecast_vs_best_estimate.Rds. The pipeline reads this file (target
# forecast_vs_best_estimate) to draw the article's figure of forecasts against the best estimate and to compute
# the forecast errors in magnitude and season timing (targets forecast_vs_best_estimate_bg_fig, forecast_errors,
# forecast_errors_fig and forecast_errors_notes).
#
# For each year from 2019 to 2026 and each issue date (the first day of February, April, June and August), the
# three models are refit on the records dated before the issue date and run forward to 30 November under
#   * the weather that occurred (ERA5-Land)  -> line = "perfect": the refit models without the error of the
#     weather forecast (only when the observed record reaches 30 November of that year)
#   * the SEAS5 forecast of that issue       -> line = "operational": the forecast. Its smart-trap signal is
#     the mean over the ensemble members and, beyond the forecast's horizon of about six months, the
#     day-of-year climatology of the signal as issued.
# Both are compared with the reference, the best estimate: the models fit on all data, driven by the weather
# that occurred. The citywide curves average posterior draws over 150 points drawn at random from the 100 m
# prediction lattice, so the Mosquito Alert presence probability and the expected BG trap count each come out
# on their natural scale.
#
# Needs: the pipeline's store with the three models and their inputs (the tar_load() call below names the
# targets); INLA and CmdStan, because the models are refit; and the 6-hourly SEAS5 file of every issue scored,
# in data/seasonal/6h/ (scripts/seasonal_6h_download.py). An issue without its file gets no "operational"
# line: a message says so and the script carries on, so read the log.
#
# Run from the project root, once the models exist:
#   Rscript scripts/run_forecast_vs_best_estimate.R
# It is not a target of the pipeline. Environment variables, whose defaults are the article's settings:
#   FVBE_STEP       time step of the curves: "day" (default; the figures then apply a 7-day rolling mean, as
#                   for the article's other daily series) or "week" (one day's value per week, a ragged curve)
#   FVBE_NDRAWS     posterior draws per fit (default 100)
#   FVBE_N_MEMBERS  ensemble members averaged for the forecast signal (default 51, the whole SEAS5 ensemble).
#                   The one variable feeds both the forecast and the file's metadata, so the number recorded
#                   is the number used.
# With daily steps and 100 draws a run takes roughly two to three hours.
#
# Writes to data/seasonal/, which is not under version control, so the file has to be built again in a fresh
# copy of the repository:
#   forecast_vs_best_estimate.Rds            list(reference, forecasts, meta): the file the pipeline reads
#   forecast_vs_best_estimate_reference.rds  the best estimate, 2018 to 2026
#   forecast_vs_best_estimate_forecasts.rds  the "perfect" and "operational" lines of every issue date
#   forecast_vs_best_estimate_signals.rds    the ensemble-mean smart-trap signal of every forecast
#   forecast_vs_best_estimate_partial.rds    the lines so far, saved after each issue date
# ============================================================================

suppressMessages({library(targets); library(data.table); library(sf); library(brms); library(INLA)})
# The pipeline's packages (dplyr, RcppRoll, ...) and the functions of R/: refitting the three models for each
# issue date reaches pipeline functions that call these packages without a namespace prefix.
targets::tar_load_globals()
invisible(lapply(list.files("R", pattern="[.]R$", full.names=TRUE), source))
OUT <- "data/seasonal"
STEP   <- Sys.getenv("FVBE_STEP", "day")
NDRAWS <- as.integer(Sys.getenv("FVBE_NDRAWS", "100"))
N_MEMBERS <- as.integer(Sys.getenv("FVBE_N_MEMBERS", "51"))
tar_load(c(D_mod_df_M10_sts_hourly_predictive_full, car_grid, W_barri, prepared_prediction_points_100m,
           sts_hourly_citywide_daily_preds_predictive_full_2018_2025, ST_MODEL_MAIN, era5_bcn_hourly,
           seasonal_test_pulse_ref, BG_MODEL_MAIN, MA_daily_total,
           sts_hourly_era5_model_data_zt24, sts_hourly_citywide_hourly_pred_grid_2018_2025, bg_wrangled,
           fixed_asdm_se, bg_eta_clamp_prob))
D <- as.data.table(D_mod_df_M10_sts_hourly_predictive_full); D[, date := as.Date(date)]; D[, yr := year(date)]
# The citywide daily smart-trap signal of the model fit on all data: a lookup by date for the reference, its
# last day (the end of the observed record), its median, and its day-of-year climatology over the years to 2025.
st_covs <- as.data.table(extract_st_citywide_daily_covs(as.data.table(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))
st_covs[, date := as.Date(date)]; last_obs <- max(st_covs$date)
st_lk <- setNames(st_covs$st_hr_total_pp, as.character(st_covs$date)); st_med <- median(st_lk, na.rm=TRUE)
st_covs[, `:=`(yr=year(date), yday=yday(date))]
cl <- st_covs[yr<=2025, .(m=mean(st_hr_total_pp,na.rm=TRUE)), by=yday]; clim_lk <- setNames(cl$m, as.character(cl$yday))
mad <- as.data.table(MA_daily_total); mad[, date:=as.Date(date)]; setorder(mad, date); mad[is.na(MA_total), MA_total:=0]
mad[, MA_total_7d := RcppRoll::roll_sum(MA_total,7,fill=0,align="right")]; ma7_lk <- setNames(mad$MA_total_7d, as.character(mad$date))
n_fill <- 0L   # dates whose signal had to be filled with the record's median (0 is expected; written to the file's meta)
# The 150 lattice points at which every curve is evaluated.
set.seed(1)
rp <- as.data.table(sf::st_drop_geometry(prepared_prediction_points_100m)); if ("year" %in% names(rp)) rp <- rp[year==2023]
rp <- rp[sample(.N, min(150,.N))][, .(grid_ID, BARRI, code_2018, dist_nearest_private_green)]
# Citywide daily values on both scales for one presence fit (`fit`, with its posterior samples `ms`), the dates
# `weeks` of year `t` and a smart-trap signal `st_vec` named by date: the mean over the points and the draws of
# the presence probability (ma_val) and of the expected count for one day of trapping, without the trap-year
# intercepts (bg_val). The count model is the one fit on all data for the reference and the one refit as
# issued for the forecasts.
predict_both <- function(fit, ms, weeks, st_vec, t, BG_MODEL_MAIN = get("BG_MODEL_MAIN", envir = globalenv())){
  nd <- CJ(idx=seq_len(nrow(rp)), date=weeks); nd <- cbind(rp[nd$idx], date=nd$date)
  nd[, st_hr_total_pp := st_vec[as.character(date)]]
  # A date without a signal is set to the record's median, with a warning and a count. It should not happen:
  # the forecast falls back on the climatology as issued and then on the climatology of the whole record.
  if (anyNA(nd$st_hr_total_pp)) {
    n_fill <<- n_fill + nd[is.na(st_hr_total_pp), uniqueN(date)]
    warning(sprintf("predict_both(%d): %d date(s) without a smart-trap signal set to the record's median (%s ..)", t, nd[is.na(st_hr_total_pp), uniqueN(date)],
                    format(nd[is.na(st_hr_total_pp), min(date)])), call. = FALSE)
    nd[is.na(st_hr_total_pp), st_hr_total_pp := st_med]
  }
  nd[, year := t]
  ep <- inla_ma_epred(fit, nd, .samples=ms); eta <- qlogis(pmin(pmax(ep,1e-6),1-1e-6))
  agg <- nd[, .(cols=list(.I)), by=date]
  ma <- agg[, { cd <- rowMeans(ep[, cols[[1]], drop=FALSE]); .(ma_val=mean(cd)) }, by=date]
  nd[, `:=`(mean_ma_mean_prob=colMeans(ep), mean_ma_mean_prob_sd=apply(ep,2,sd),
            mean_ma_mean_eta=colMeans(eta), mean_ma_mean_eta_sd=apply(eta,2,sd))]
  nd[, MA_total_7d := ma7_lk[as.character(date)]][is.na(MA_total_7d), MA_total_7d:=0][, `:=`(trap_year="x", trapping_effort=1)]
  nd2 <- prepare_newdata_for_bg_model(BG_MODEL_MAIN, nd)
  # The count model is evaluated at the latent predictor with the Mosquito Alert draws themselves: row d of
  # eta is paired with the count model's draw ids[d] (see bg_epred_latent_eta()).
  ids <- .bg_aligned_draw_ids(BG_MODEL_MAIN, nrow(eta))
  ce <- bg_epred_latent_eta(BG_MODEL_MAIN, nd2, eta_draws = eta[seq_along(ids), , drop=FALSE], draw_ids = ids, re_formula=NA, allow_new_levels=TRUE, prepared=TRUE)
  bg <- agg[, { cd <- rowMeans(ce[, cols[[1]], drop=FALSE]); .(bg_val=mean(cd)) }, by=date]
  merge(ma, bg, by="date")
}
# The reference: the presence model refit on all data and the pipeline's count model, under the observed signal,
# from 1 January to 30 November of each year (or to the last day of the observed record).
cat(sprintf("[%s] refit FULL model (all data)...\n", format(Sys.time(),"%H:%M:%S")))
fit_all <- make_ma_model_inla(as.data.frame(D), car_grid, W_barri, prepared_prediction_points_100m, forecast_to=2026L, config=TRUE)
ms_all <- inla_sample_seeded(fit_all$fit, NDRAWS, seed=1L, verbose=FALSE)
ref <- rbindlist(lapply(2018:2026, function(t){
  end <- min(as.Date(sprintf("%d-11-30",t)), last_obs); start <- as.Date(sprintf("%d-01-01",t))
  if (end <= start) return(NULL); wk <- seq(start, end, by=STEP)
  r <- predict_both(fit_all, ms_all, wk, st_lk, t); r[, year:=t]; r }))
saveRDS(ref, file.path(OUT,"forecast_vs_best_estimate_reference.rds")); cat("saved reference 2018-2026 (MA+BG)\n")
CUTS <- c(2,4,6,8)
out <- list(); sigs <- list(); st_hon_cache <- list()
for (t in 2019:2026) for (m in CUTS) {
  cutoff <- as.Date(sprintf("%04d-%02d-01",t,m))
  # As issued: all three models are refit on the records dated before the cutoff (fit_chain_as_of()):
  # the smart-trap model, the presence model trained on that model's signal, and the count model
  # trained on that presence model's predictor at the trap sites. Both lines use these models and
  # differ only in the weather. No model carries a citywide year level into a prediction (the
  # device-by-year and year effects are nuisance terms), so the forecast, the same models under
  # observed weather and the best estimate differ only by the weather and by what the later record
  # adds to the curves, the spatial field and the neighbourhood-by-year term.
  # An issue date with too little record before it is skipped: fit_chain_as_of() returns nothing
  # when fewer than 5,000 smart-trap hours or fewer than two years of reports precede the date, and
  # no count model when fewer than 100 BG collections do.
  ch <- tryCatch(fit_chain_as_of(cutoff, sts_hourly_era5_model_data_zt24, era5_bcn_hourly,
                                 sts_hourly_citywide_hourly_pred_grid_2018_2025, seasonal_test_pulse_ref,
                                 D_mod_df_M10_sts_hourly_predictive_full, car_grid, W_barri, prepared_prediction_points_100m,
                                 bg_wrangled = bg_wrangled, MA_daily_total = MA_daily_total, fixed_asdm_se = fixed_asdm_se,
                                 eta_clamp_prob = bg_eta_clamp_prob, with_bg = TRUE, keep = "full", ndraws_ma = NDRAWS),
                 error = function(e) { cat("  chain failed", t, m, ":", conditionMessage(e), "\n"); NULL })
  if (is.null(ch) || is.null(ch$bg)) { cat("  skip", t, m, "(no as-issued chain: too little record before the cutoff)\n"); next }
  fit <- ch$ma; st_t <- ch$st; bg_t <- ch$bg
  ms <- inla_sample_seeded(fit$fit, NDRAWS, seed=1L, verbose=FALSE)
  wk <- seq(cutoff, as.Date(sprintf("%d-11-30",t)), by=STEP)
  sg <- st_citywide_daily_signal(st_t, era5_bcn_hourly, seasonal_test_pulse_ref, format(cutoff), sprintf("%d-12-31",t))
  st_lk_t <- setNames(sg$st_hr_total_pp, as.character(sg$date))
  p2 <- if (max(wk) <= last_obs) { x <- predict_both(fit, ms, wk, st_lk_t, t, bg_t); x[, line:="perfect"]; x } else NULL
  sd <- tryCatch(read_seasonal_forecast_wide(t, m), error=function(e) NULL)
  fc <- if (!is.null(sd)) tryCatch(seasonal_forecast_st_signal(sd, as.data.table(era5_bcn_hourly)[as.Date(time_utc) < cutoff], st_t, test_pulse_ref=seasonal_test_pulse_ref, n_members = N_MEMBERS), error=function(e) NULL) else NULL
  p3 <- NULL
  if (!is.null(fc)) {
    fc <- as.data.table(fc); fcm <- fc[, .(st_fc=mean(st_hr_total_pp)), by=date]
    sigs[[length(sigs)+1L]] <- data.table(year=t, cutoff_month=m, date=as.Date(fcm$date), st_fc=fcm$st_fc)
    st_fc_lk <- setNames(fcm$st_fc, as.character(as.Date(fcm$date)))
    # Beyond the forecast's horizon: the day-of-year climatology of the signal as issued (dates before the
    # cutoff only) and, for a day of the year it lacks, that of the signal of the model fit on all data (to 2025).
    cl_t <- as.data.table(ch$st_signal)[, .(m = mean(st_hr_total_pp, na.rm = TRUE)), by = .(yday = yday(date))]; clim_t <- setNames(cl_t$m, as.character(cl_t$yday))
    st_op <- vapply(as.character(wk), function(ds){ v <- st_fc_lk[ds]; if (is.na(v)) v <- clim_t[as.character(yday(as.Date(ds)))]; if (is.na(v)) v <- clim_lk[as.character(yday(as.Date(ds)))]; as.numeric(v) }, numeric(1)); names(st_op) <- as.character(wk)
    p3 <- predict_both(fit, ms, wk, st_op, t, bg_t); p3[, line:="operational"]
  }
  res <- rbindlist(list(p2,p3), fill=TRUE); if (nrow(res)) { res[, `:=`(year=t, cutoff_month=m)]; out[[length(out)+1L]] <- res }
  cat(sprintf("  %d-%02d wk=%d perfect=%s oper=%s\n", t, m, nrow(wk),
              ifelse(is.null(p2),"NA",sprintf("%.3f",max(p2$ma_val))), ifelse(is.null(p3),"NA",sprintf("%.3f",max(p3$ma_val)))))
  saveRDS(rbindlist(out, fill=TRUE), file.path(OUT,"forecast_vs_best_estimate_partial.rds")); gc(FALSE)
}
saveRDS(rbindlist(out, fill=TRUE), file.path(OUT,"forecast_vs_best_estimate_forecasts.rds"))
saveRDS(rbindlist(sigs, fill=TRUE), file.path(OUT,"forecast_vs_best_estimate_signals.rds"))
cat("ALLDONE_REFVSFC2\n")

## Bundle the reference, the forecasts and the settings into the single file that the pipeline reads.
saveRDS(list(
  reference = readRDS(file.path(OUT, "forecast_vs_best_estimate_reference.rds")),
  forecasts = readRDS(file.path(OUT, "forecast_vs_best_estimate_forecasts.rds")),
  meta = list(built = as.character(Sys.Date()), cutoffs = CUTS, years = 2018:2026,
              n_rep_points = nrow(rp), ndraws = NDRAWS, n_members = N_MEMBERS, step = STEP, as_issued = TRUE,
              n_dates_signal_filled = n_fill)
), file.path(OUT, "forecast_vs_best_estimate.Rds"))
## Record when the store objects it was built from were last written, so that the target that reads the file
## can warn when the file is older than the models (guard_checkpoint()).
fv <- readRDS(file.path(OUT, "forecast_vs_best_estimate.Rds"))
fv <- record_checkpoint_deps(fv, c("D_mod_df_M10_sts_hourly_predictive_full", "ST_MODEL_MAIN", "BG_MODEL_MAIN", "bg_wrangled", "sts_hourly_era5_model_data_zt24"))
saveRDS(fv, file.path(OUT, "forecast_vs_best_estimate.Rds"))
cat("saved", file.path(OUT, "forecast_vs_best_estimate.Rds"), "\n")
