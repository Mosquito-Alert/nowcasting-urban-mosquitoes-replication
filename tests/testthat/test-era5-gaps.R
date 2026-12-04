# A partially downloaded ERA5 month looks exactly like a hole in the hourly
# series, and the grid builder fills holes by carrying the nearest observed hour
# forward. The builder therefore warns of a hole, so that a short download
# does not pass unnoticed.
library(data.table)

era5_stub <- function(from = as.POSIXct("2026-06-01 00:00", tz = "UTC"), hours = 24 * 20) {
  t <- from + (seq_len(hours) - 1) * 3600
  data.table(time_utc = t,
             t2m = 293 + 5 * sin(seq_along(t) / 24 * 2 * pi),
             d2m = 288, u10 = 1, v10 = 1, tp = 0)
}

test_that("a hole in the hourly series raises a warning naming its length", {
  e <- era5_stub()
  hole <- seq(24 * 10, 24 * 10 + 29)          # 30 consecutive missing hours
  e <- e[-hole]
  expect_warning(
    make_sts_hourly_pred_grid_from_era5(
      e, start_date = as.Date("2026-06-02"), end_date = as.Date("2026-06-19"),
      trap_ids = "ASPB_1to5_CITY"),
    "missing hour"
  )
})

test_that("a complete series raises no gap warning", {
  e <- era5_stub()
  expect_no_warning(
    make_sts_hourly_pred_grid_from_era5(
      e, start_date = as.Date("2026-06-02"), end_date = as.Date("2026-06-19"),
      trap_ids = "ASPB_1to5_CITY")
  )
})
