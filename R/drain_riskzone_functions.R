# Risk-zone snapshots across years: as-of refits of the Mosquito Alert model.
#
# For each target year and snapshot date, the Mosquito Alert model is refit on
# the records up to the day before the snapshot and used to predict that year's
# surface. Fitting the snapshot models is expensive, so they are a target of
# their own (`riskzone_snapshots`); the season-progression figure
# (make_riskzone_progression_fig()) is drawn from them without refitting.

#' Refit the Mosquito Alert model at each year x snapshot and keep only the year's predicted
#' surface (grid_ID + P(presence)); small enough to store as a target.
make_riskzone_snapshots <- function(D_mod_df, car_grid, W_barri, prepared_prediction_points,
                                     years = 2020:2025,
                                     snapshot_dates_md = c("01-01", "06-01", "09-01"),
                                     snapshot_labels = c("1 Jan", "1 Jun", "1 Sep")) {
  stopifnot(length(snapshot_dates_md) == length(snapshot_labels))
  out <- list()
  for (Y in years) {
    for (s in seq_along(snapshot_dates_md)) {
      snap_date <- as.Date(paste0(Y, "-", snapshot_dates_md[s]))
      model <- tryCatch(
        make_ma_model_inla_cutoff(D_mod_df, car_grid, W_barri, prepared_prediction_points,
                                  cutoff_date = snap_date - 1, forecast_to = Y),
        error = function(e) { warning("cutoff fit failed ", Y, " ", snapshot_labels[s], ": ", conditionMessage(e)); NULL })
      if (is.null(model) || !Y %in% model$meta$ylab) next
      cp <- as.data.frame(model$citywide_pred)
      cp <- cp[cp$year == Y, c("grid_ID", "p")]
      cp$grid_ID <- as.character(cp$grid_ID)
      out[[length(out) + 1L]] <- list(year = Y, label = snapshot_labels[s],
                                      snapshot_date = snap_date, cp = cp)
    }
  }
  if (!length(out)) stop("No risk-zone snapshots could be fit.")
  out
}

