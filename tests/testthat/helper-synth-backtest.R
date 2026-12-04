# A synthetic backtest shared by the season-boundary and forecast-error tests: a flat-topped season (days 120-280),
# forecasts from four cutoffs to 30 November under two weather lines (the operational one shifted by `shift` days),
# two complete years and a season in progress.
suppressMessages(library(data.table))

synth_year <- function(year, from = 120, to = 280, shift = 0, dates = NULL, low = 0.05, high = 5) {
  d <- if (is.null(dates)) data.table(date = as.Date(sprintf("%d-01-01", year)) + 0:364) else data.table(date = dates)
  d[, yd := as.integer(format(date, "%j"))]
  d[, bg_val := ifelse(yd >= from + shift & yd <= to + shift, high, low)]
  d[, ma_val := bg_val / 100]; d[, year := year]
  d[, list(date, ma_val, bg_val, year)]
}
synth_fvbe <- function(shift = 7) {
  ref <- rbind(synth_year(2023), synth_year(2024),
               synth_year(2025, dates = as.Date("2025-01-01") + 0:199))          # the season in progress, to 19 July
  fc <- rbindlist(lapply(c(2023, 2024, 2025), function(y) rbindlist(lapply(c(2, 4, 6, 8), function(m) {
    dates <- seq(as.Date(sprintf("%d-%02d-01", y, m)), as.Date(sprintf("%d-11-30", y)), by = "day")
    rbind(synth_year(y, shift = shift, dates = dates)[, `:=`(line = "operational", cutoff_month = m)],
          synth_year(y, shift = 0,     dates = dates)[, `:=`(line = "perfect",     cutoff_month = m)])
  }))))
  list(reference = ref, forecasts = fc, meta = list(built = "test", n_members = 1L, n_rep_points = 1L))
}
yd <- function(d) as.integer(format(as.Date(d), "%j"))

