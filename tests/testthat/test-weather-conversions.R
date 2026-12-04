# Unit conversions are the classic silent failure: Kelvin vs Celsius, dewpoint
# vs relative humidity, wind components vs speed. These all feed the smart-trap
# model, whose city-wide daily signal is the Mosquito Alert model's only
# time-varying covariate.
library(data.table)

era5_at <- function(t2m_k, d2m_k, u = 3, v = 4, hours = 24 * 3,
                    from = as.POSIXct("2026-06-01 00:00", tz = "UTC")) {
  data.table(time_utc = from + (seq_len(hours) - 1) * 3600,
             t2m = t2m_k, d2m = d2m_k, u10 = u, v10 = v, tp = 0)
}

grid_for <- function(e) {
  suppressWarnings(make_sts_hourly_pred_grid_from_era5(
    e, start_date = as.Date("2026-06-01"), end_date = as.Date("2026-06-03"),
    trap_ids = "ASPB_1to5_CITY"))
}

test_that("temperature is converted from Kelvin to Celsius", {
  g <- as.data.table(grid_for(era5_at(293.15, 283.15)))
  expect_equal(unique(round(g$temp_2m_c, 6)), 20)
})

test_that("dewpoint equal to temperature is 100% relative humidity", {
  g <- as.data.table(grid_for(era5_at(295.15, 295.15)))
  expect_equal(unique(round(g$rh, 4)), 100)
})

test_that("relative humidity is below 100 when the air is warmer than its dewpoint, and rises with dewpoint", {
  dry <- as.data.table(grid_for(era5_at(303.15, 283.15)))   # 30 C air, 10 C dewpoint
  wet <- as.data.table(grid_for(era5_at(303.15, 293.15)))   # 30 C air, 20 C dewpoint
  expect_lt(unique(dry$rh), 100)
  expect_gt(unique(wet$rh), unique(dry$rh))
  expect_true(all(dry$rh >= 0))
})

test_that("relative humidity is clamped to [0, 100] for unphysical inputs", {
  # supersaturated input (dewpoint above temperature) must not exceed 100
  g <- as.data.table(grid_for(era5_at(288.15, 298.15)))
  expect_true(all(g$rh <= 100))
  expect_true(all(g$rh >= 0))
})

test_that("wind speed is the magnitude of the u/v components", {
  g <- as.data.table(grid_for(era5_at(293.15, 288.15, u = 3, v = 4)))
  expect_equal(unique(round(g$windspeed, 8)), 5)   # 3-4-5
})
