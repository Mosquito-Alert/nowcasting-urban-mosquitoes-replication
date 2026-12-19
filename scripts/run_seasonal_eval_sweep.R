#!/usr/bin/env Rscript
# Skill of the presence forecasts by issue month and lead time (the sweep).
#
# Produces data/seasonal/seasonal_eval_sweep.Rds. The pipeline reads this file (target seasonal_eval_sweep)
# for the article's supplementary figure of the skill of presence forecasts (seasonal_skill_panels_fig) and
# for the table of season starts and ends in the forecasts (seasonal_boundary_dates_table).
#
# The sweep is the evaluation years (2018 to 2025) by nine issue dates (the first day of each month from
# January to September). For each issue date the smart-trap model is the one refit on the record before that
# date (target st_models_as_issued) and the Mosquito Alert model is refit on the reports and pseudoabsences
# dated before it. Presence is scored on the June-October peak season, the same window for every issue date,
# at the year's observations that the forecast covers, under two smart-trap signals from the same refit
# models: the weather that occurred and the SEAS5 seasonal forecast. The start and the end of the season in
# each forecast are compared with the best estimate of the year. Issue dates before the smart-trap record
# exists are skipped. See run_seasonal_eval_sweep() in R/seasonal_functions.R.
#
# Needs: the pipeline's store with the smart-trap and Mosquito Alert models and the other targets read
# below; INLA, because the Mosquito Alert model is refit; and the 6-hourly SEAS5 file of every issue scored,
# in data/seasonal/6h/ (scripts/seasonal_6h_download.py). An issue without its file is skipped with a
# message, not an error, so read the log.
#
# Run from the project root, once the models exist:
#   Rscript scripts/run_seasonal_eval_sweep.R
# It is not a target of the pipeline because the whole sweep takes about two hours. It reads no environment
# variable. The file is written to data/seasonal/, which is not under version control, so it has to be built
# again in a fresh copy of the repository.
suppressMessages({library(targets); library(data.table)})
tar_source()  # the functions of R/ (run_seasonal_eval_sweep() and its helpers)
targets::tar_load_globals()   # and the pipeline's packages: the as-issued refits reach pipeline functions that call dplyr and others without a namespace prefix

# The citywide reference effort has to be the pipeline's (seasonal_test_pulse_ref): under the per-device
# cadence rule it is in trap-equivalents (about 3.76), not in pulses (about 7.5). A reference in pulses would
# put the sweep's smart-trap signals at about twice the scale on which the Mosquito Alert models are trained.
tp <- tar_read(seasonal_test_pulse_ref)
# As issued: one smart-trap refit per issue date. A forecast dated before the smart-trap record begins
# (July 2020) could not have been issued and is skipped.
st_asof <- tar_read(st_models_as_issued)
obs_st <- as.data.table(extract_st_citywide_daily_covs(
  tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))

t0 <- Sys.time()
sw <- run_seasonal_eval_sweep(
  years = 2018:2025,
  D = tar_read(D_mod_df_M10_sts_hourly_predictive_full),
  car_grid = tar_read(car_grid), W_barri = tar_read(W_barri),
  prediction_points = tar_read(prepared_prediction_points_100m),
  era5_bcn_hourly = tar_read(era5_bcn_hourly),
  st_model = tar_read(ST_MODEL_MAIN),
  obs_st = obs_st, tp_ref = tp,
  fallback_model = tar_read(MA_MODEL_MAIN),
  init_months = 1:9, n_members = 51L,   # every member of the SEAS5 ensemble
  amp_frac = 0.10, season_months = 6:10,
  st_models_as_issued = st_asof,
  obs_hourly_grid = tar_read(sts_hourly_citywide_hourly_pred_grid_2018_2025))

attr(sw, "tp_ref") <- tp; attr(sw, "as_issued") <- TRUE          # read back by scripts/pipeline_run_checks.R
# Record when the store objects the sweep was built from were last written, so that the target that reads the
# file can warn when it is older than the models (guard_checkpoint()).
sw <- record_checkpoint_deps(sw, c("D_mod_df_M10_sts_hourly_predictive_full", "ST_MODEL_MAIN", "MA_MODEL_MAIN", "st_models_as_issued"))
saveRDS(sw, "data/seasonal/seasonal_eval_sweep.Rds")
cat("Wrote data/seasonal/seasonal_eval_sweep.Rds in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min;",
    nrow(sw$skill), "skill rows,", nrow(sw$boundary), "boundary rows.\n")
