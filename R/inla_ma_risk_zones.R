# ============================================================================
# The Mosquito Alert model refitted on the records up to a cutoff date
# ----------------------------------------------------------------------------
# Used for the risk-zone snapshots (make_riskzone_snapshots() in
# drain_riskzone_functions.R).
# ============================================================================

#' Refit the INLA Mosquito Alert model using only observations up to `cutoff_date`,
#' predicting the surface of year `forecast_to`. Used for the "season progression"
#' snapshots (the day before 1 January, 1 June and 1 September of the target year).
make_ma_model_inla_cutoff <- function(D_mod_df, car_grid, W_barri,
                                      prepared_prediction_points, cutoff_date,
                                      forecast_to = 2025) {
  d <- D_mod_df[as.Date(D_mod_df$date) <= as.Date(cutoff_date), ]
  make_ma_model_inla(d, car_grid, W_barri, prepared_prediction_points,
                     forecast_to = forecast_to, config = FALSE)
}

