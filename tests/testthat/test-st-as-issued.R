# As-issued smart-trap models: what the model may know on an issue date, and how the
# issue year's level and its uncertainty reach an outlook.
library(data.table)

toy_model <- function(levels = c(`2024` = 0.5, `2025` = 0.1, `2026` = -0.2), sds = c(0.07, 0.17, 0.40)) {
  list(fit = list(summary.fixed = data.frame(mean = c(-6, -0.1), sd = c(0.3, 0.01), row.names = c("(Intercept)", "wind_z"))),
       meta = list(as_issued = TRUE, scalers = list(wind = list(mu = 2, sd = 1), rh_dm = NULL, rh_monthly = NULL),
                   temp_smooth = data.frame(ID = c(5, 15, 25, 35), mean = c(-3, -1, 1, 0.5), sd = 0.1),
                   zt_smooth = data.frame(ID = seq(0.5, 23.5, by = 1), mean = 0, sd = 0.1),
                   woy_smooth = data.frame(ID = 1:52, mean = 0, sd = 0.1),
                   yr_smooth = data.frame(ID = seq_along(levels), mean = unname(levels), sd = sds),
                   year_levels = as.integer(names(levels)), pulse_rule = "cadence", cadence = NULL, test_pulse_ref = 1))
}
toy_grid <- function(dates) {
  g <- CJ(date_local = as.Date(dates), hour = 0:23)
  g[, `:=`(temp_2m_c = 25, windspeed = 2, zt24_mid = hour + 0.5, test_pulse = 3.76, trap_ID = "ASPB_1to5_CITY")]
  as.data.frame(g)
}

test_that("the daily signal is the sum of the hourly expectations and follows the issue year's own level", {
  m <- toy_model(); g <- toy_grid(c("2025-07-01", "2026-07-01"))
  s <- st_daily_signal_as_issued(m, g)
  expect_equal(s$date, as.Date(c("2025-07-01", "2026-07-01")))
  expect_equal(s$st_hr_total_pp[2] / s$st_hr_total_pp[1], exp(-0.2 - 0.1), tolerance = 1e-8)   # same weather, levels -0.2 vs 0.1
  one_hour <- exp(-6 + 1 + 0.1) * 3.76                                                          # intercept + temperature + level, city-wide effort
  expect_equal(s$st_hr_total_pp[1], 24 * one_hour, tolerance = 1e-6)
  held <- st_daily_signal_as_issued(m, g, level_year = 2025L)                                  # the level of one given year, for comparison
  expect_equal(held$st_hr_total_pp[2], held$st_hr_total_pp[1], tolerance = 1e-8)
})

test_that("a year after the last node persists the last level", {
  m <- toy_model(); s <- st_daily_signal_as_issued(m, toy_grid(c("2026-12-31", "2027-01-01")))
  expect_equal(s$st_hr_total_pp[1], s$st_hr_total_pp[2], tolerance = 1e-8)
})

test_that("level draws have median one, the node's spread, and are reproducible", {
  m <- toy_model(); k <- st_level_scale_draws(m, 2026L, 4000L, seed = 3L)
  expect_equal(stats::median(k), 1, tolerance = 0.03)
  expect_equal(stats::sd(log(k)), 0.40, tolerance = 0.03)
  expect_identical(k, st_level_scale_draws(m, 2026L, 4000L, seed = 3L))
  expect_lt(stats::sd(log(st_level_scale_draws(m, 2024L, 4000L))), 0.1)                        # a well-observed year is firm
  m$meta$yr_smooth <- NULL; expect_equal(st_level_scale_draws(m, 2026L, 5L), rep(1, 5))
})

test_that("picking a model never looks past the issue date", {
  ms <- list(`2026-01-01` = "jan", `2026-05-01` = "may", `2026-09-01` = "sep")
  expect_equal(st_as_of_pick(ms, "2026-05-01"), "may")
  expect_equal(st_as_of_pick(ms, "2026-08-15"), "may")
  expect_null(st_as_of_pick(ms, "2025-12-31")); expect_null(st_as_of_pick(NULL, "2026-05-01"))
})

test_that("a per-draw scale on the signal moves the presence predictor by the slope times the change in z", {
  lat <- function(b0, bst, bdg) { x <- matrix(c(b0, bst, bdg), ncol = 1); rownames(x) <- c("(Intercept):1", "st_z:1", "dgr_z:1"); list(latent = x) }
  samp <- list(lat(-3, 1.0, -0.2), lat(-3.2, 0.9, -0.1))
  ma <- list(meta = list(st_mu = 5, st_sd = 4, dgr_mu = 100, dgr_sd = 50))
  nd <- data.frame(st_hr_total_pp = c(2, 10), dist_nearest_private_green = 100)
  base <- inla_ma_fixed_epred(ma, nd, .samples = samp)
  expect_equal(inla_ma_fixed_epred(ma, nd, .samples = samp, st_scale_draws = c(1, 1)), base)
  sc <- inla_ma_fixed_epred(ma, nd, .samples = samp, st_scale_draws = c(2, 0.5))
  expect_equal(qlogis(sc[1, ]) - qlogis(base[1, ]), 1.0 * (2 - 1) * c(2, 10) / 4, tolerance = 1e-10)
  expect_equal(qlogis(sc[2, ]) - qlogis(base[2, ]), 0.9 * (0.5 - 1) * c(2, 10) / 4, tolerance = 1e-10)
})

test_that("no model is returned before the smart-trap record exists", {
  d <- data.frame(date_local = as.Date("2020-07-16") + 0:9, trap_ID = "ASPB 1")
  e <- data.frame(time_utc = as.POSIXct("2020-01-01", tz = "UTC") + 3600 * 0:10)
  expect_message(m <- st_model_as_of("2020-06-01", d, e), "no as-issued model")
  expect_null(m)
})
