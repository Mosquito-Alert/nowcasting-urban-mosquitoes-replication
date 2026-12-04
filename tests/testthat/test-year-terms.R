# Year-specific level terms are nuisance terms: in the fit, out of every prediction.
#
# A citywide year level in the smart-trap model, or a citywide year effect in the presence model, does not measure
# the size of a season. The smart-trap level is the mean over a few devices of year-to-year changes that disagree
# with each other; it is set early in a year by a handful of winter catches and carried into the summer, and for
# 2018-2019 it is the network's start-up level of 2020. The presence effect is the year's reports per unit of
# estimated sampling effort. Predictions that used them would pass both on to the forecasts and to the nowcast of a
# season in progress (a factor of two on the forecast magnitude, 24 days on the season's start). The smart-trap model
# therefore has a device-by-year intercept instead, and the presence model an exchangeable year effect that no
# prediction uses. These tests guard against a year level entering a prediction again.
library(data.table)

# ---- smart-trap model ---------------------------------------------------------------------------------------------
toy_st <- function(yr_smooth = NULL, woy = rep(0, 52)) {
  list(fit = list(summary.fixed = data.frame(mean = c(-6, -0.1), sd = c(0.3, 0.01), row.names = c("(Intercept)", "wind_z"))),
       meta = list(as_issued = TRUE, scalers = list(wind = list(mu = 2, sd = 1), rh_dm = NULL, rh_monthly = NULL),
                   temp_smooth = data.frame(ID = c(5, 15, 25, 35), mean = c(-3, -1, 1, 0.5), sd = 0.1),
                   zt_smooth = data.frame(ID = seq(0.5, 23.5, by = 1), mean = 0, sd = 0.1),
                   woy_smooth = data.frame(ID = 1:52, mean = woy, sd = 0.1),
                   yr_smooth = yr_smooth, year_levels = 2024:2026, year_term = if (is.null(yr_smooth)) "trap_year" else "rw1",
                   pulse_rule = "cadence", cadence = NULL, test_pulse_ref = 1))
}
toy_hours <- function(dates) {
  g <- CJ(date_local = as.Date(dates), hour = 0:23)
  g[, `:=`(temp_2m_c = 25, windspeed = 2, zt24_mid = hour + 0.5, test_pulse = 3.76, trap_ID = "ASPB_1to5_CITY")]
  as.data.frame(g)
}

test_that("without a citywide year level the same weather gives the same signal in every year", {
  m <- toy_st(); expect_false(st_model_has_year_level(m))
  s <- st_daily_signal_as_issued(m, toy_hours(c("2019-07-01", "2024-07-01", "2026-07-01", "2030-07-01")))
  expect_equal(s$st_hr_total_pp, rep(24 * exp(-6 + 1) * 3.76, 4), tolerance = 1e-8)
  # the options that hold or draw a year level are inert on such a model
  expect_equal(st_daily_signal_as_issued(m, toy_hours("2026-07-01"), level_year = 2024L)$st_hr_total_pp, s$st_hr_total_pp[3], tolerance = 1e-10)
  expect_equal(st_level_scale_draws(m, 2026L, 7L), rep(1, 7))
})

test_that("the seasonal curve is applied whether or not the model has a year level", {
  # predict_st_inla() must apply the week-of-year effect whether or not a year level is present
  w <- rep(0, 52); w[27] <- 0.7                                     # ISO week 27 holds 1 July 2026
  expect_equal(lubridate::isoweek(as.Date("2026-07-01")), 27)
  flat <- predict_st_inla(toy_st(), toy_hours("2026-07-01"))$st_hourly_pred
  seas <- predict_st_inla(toy_st(woy = w), toy_hours("2026-07-01"))$st_hourly_pred
  expect_equal(seas / flat, rep(exp(0.7), 24), tolerance = 1e-10)
  lev <- data.frame(ID = 1:3, mean = c(0.5, 0.1, -0.2), sd = 0.1)   # a model with a year level: seasonal curve and year level both
  both <- predict_st_inla(toy_st(yr_smooth = lev, woy = w), toy_hours("2026-07-01"))$st_hourly_pred
  expect_equal(both / flat, rep(exp(0.7 - 0.2), 24), tolerance = 1e-10)
  expect_true(st_model_has_year_level(toy_st(yr_smooth = lev)))
})

test_that("the device-by-year index has one level per device and year, and its table reads back", {
  ty <- .st_trap_year_index(c("ASPB 1", "ASPB 1", "ASPB 7  (Pedralbes 4x4)", "ASPB 1", "ASPB-027"),
                            as.Date(c("2024-06-01", "2024-12-31", "2026-03-01", "2025-01-01", "2026-03-01")))
  expect_equal(length(ty$levels), 4L)
  expect_equal(ty$idx[1], ty$idx[2]); expect_false(ty$idx[1] == ty$idx[4])
  expect_setequal(ty$levels, c("ASPB 1__2024", "ASPB 1__2025", "ASPB 7  (Pedralbes 4x4)__2026", "ASPB-027__2026"))
  sr <- data.frame(ID = seq_along(ty$levels), mean = c(0.1, -0.2, 0.3, 0), sd = 0.2, `0.025quant` = -1, `0.975quant` = 1, check.names = FALSE)
  tb <- .st_trap_year_table(sr, ty$levels)
  expect_equal(tb$trap_ID[tb$year == 2025], "ASPB 1"); expect_equal(sort(unique(tb$year)), 2024:2026)
  expect_true("ASPB 7  (Pedralbes 4x4)" %in% tb$trap_ID)             # a device name with spaces and brackets survives
})

test_that("both smart-trap fit functions default to the device-by-year term and can still fit a citywide year level instead", {
  for (f in list(make_st_model_inla, .st_fit_lfo)) {
    expect_identical(eval(formals(f)$year_term)[1], "trap_year")
    txt <- paste(deparse(f), collapse = "\n")
    expect_true(grepl("f(ty_idx, model = 'iid', hyper = pc)", txt, fixed = TRUE))
    expect_true(grepl("if (use_yr)", txt, fixed = TRUE))             # the citywide level is conditional, never unconditional
    expect_false(grepl("\"+ f(yr_idx, model = 'rw1', scale.model = TRUE, constr = TRUE, hyper = pc)\"\n  )", txt, fixed = TRUE))
  }
  expect_identical(formals(st_model_as_of)$year_term, "trap_year")
})

test_that("as-issued summaries cope with models that have no year level", {
  lv <- st_as_of_levels(list(`2026-05-01` = toy_st()))
  expect_equal(nrow(lv), 0L); expect_true(all(c("issue_date", "year", "level", "sd") %in% names(lv)))
  ch <- list(`2026-05-01` = list(info = list(issue_date = as.Date("2026-05-01"), st_trap_hours = 10L, st_levels = lv, ma_presences = 3L,
                                              ma_pseudoabsences = 9L, ma_fixed = data.frame(mean = c(-3, 1), sd = 0.1, row.names = c("(Intercept)", "st_z")))))
  s <- as_issued_chain_summary(ch)
  expect_equal(nrow(s), 1L); expect_true(is.na(s$st_level_issue_year))
})

# ---- presence model -----------------------------------------------------------------------------------------------
toy_ma <- function(year_in_prediction = NULL) {
  N <- 3L; S <- 2L; Tn <- 2L
  rn <- c("(Intercept):1", "st_z:1", "dgr_z:1", paste0("code_2018:", 1:2), paste0("node1:", 1:(2 * N)), paste0("yr1:", 1:Tn), paste0("kidx:", 1:(S * Tn)))
  lat <- function(yr) { v <- c(-3, 1, -0.2, 0.1, -0.1, 0.5, 0, -0.5, 9, 9, 9, yr, 0.2, -0.2, -0.3, 0.3); x <- matrix(v, ncol = 1); rownames(x) <- rn; list(latent = x) }
  meta <- list(all_ids = c("a", "b", "c"), barri_ids = c("X", "Y"), ylab = 2024:2025, S = S, Tn = Tn, st_mu = 5, st_sd = 4, dgr_mu = 100, dgr_sd = 50)
  if (!is.null(year_in_prediction)) meta$year_in_prediction <- year_in_prediction
  list(model = list(fit = list(summary.random = list(code_2018 = data.frame(ID = c("u", "v")))), meta = meta), lat = lat)
}
toy_nd <- data.frame(grid_ID = c("a", "b", "c", "a"), BARRI = c("X", "X", "Y", "X"), code_2018 = c("u", "v", "u", "u"), year = c(2024, 2024, 2025, 2025),
                     dist_nearest_private_green = c(100, 150, 50, 100), st_hr_total_pp = c(5, 9, 1, 5))

test_that("presence predictions leave the citywide year effect out, whatever its value", {
  t0 <- toy_ma(FALSE)
  a <- inla_ma_epred(t0$model, toy_nd, .samples = list(t0$lat(c(0, 0)), t0$lat(c(0, 0))))
  b <- inla_ma_epred(t0$model, toy_nd, .samples = list(t0$lat(c(2, -3)), t0$lat(c(-1, 5))))
  expect_equal(a, b)                                                  # a year effect of any size changes nothing
  # the neighbourhood-by-year term stays: same cell and neighbourhood, 2024 against 2025 (rows 1 and 4)
  expect_equal(qlogis(a[1, 1]) - qlogis(a[1, 4]), 0.2 - (-0.3), tolerance = 1e-10)
  expect_equal(qlogis(a[1, 1]), -3 + 1 * 0 + (-0.2) * 0 + 0.1 + 0.5 + 0.2, tolerance = 1e-10)
})

test_that("a fit that does not record the choice keeps its year effect in predictions, and the choice can be overridden", {
  old <- toy_ma(NULL); new <- toy_ma(FALSE)
  s <- list(old$lat(c(2, -3)))
  expect_true(.ma_year_in_prediction(old$model$meta)); expect_false(.ma_year_in_prediction(new$model$meta))
  expect_true(.ma_year_in_prediction(new$model$meta, include_year = TRUE)); expect_false(.ma_year_in_prediction(old$model$meta, include_year = FALSE))
  with_year <- inla_ma_epred(old$model, toy_nd, .samples = s); without <- inla_ma_epred(new$model, toy_nd, .samples = s)
  expect_equal(qlogis(with_year[1, ]) - qlogis(without[1, ]), c(2, 2, -3, -3), tolerance = 1e-10)
  expect_equal(inla_ma_epred(new$model, toy_nd, .samples = s, include_year = TRUE), with_year)
})

test_that("the presence fit defaults to an exchangeable year effect that predictions do not use", {
  expect_identical(eval(formals(make_ma_model_inla)$year_term)[1], "iid")
  expect_false(formals(make_ma_model_inla)$year_in_prediction)
  txt <- gsub("[[:space:]]+", " ", paste(deparse(make_ma_model_inla), collapse = " "))   # deparse wraps long calls
  expect_true(grepl("dall$yr1[pred_idx] <- NA_integer_", txt, fixed = TRUE))    # prediction rows of the fit carry no year index
  expect_true(grepl("model = \"iid\", values = yr_values, constr = TRUE", txt, fixed = TRUE))
  # every prediction path reads the rule from one place
  for (f in list(inla_ma_epred, predict_ma_inla_surface)) expect_true(grepl(".ma_year_in_prediction(meta, include_year)", gsub("[[:space:]]+", " ", paste(deparse(f), collapse = " ")), fixed = TRUE))
})

test_that("the posterior-mean surface follows the same rule", {
  mk <- function(yip) list(meta = c(list(all_ids = c("a", "b"), barri_ids = c("X", "Y"), ylab = 2024:2025, S = 2L, dgr_mu = 100, dgr_sd = 50, st_mu = 5, st_sd = 4), if (is.null(yip)) NULL else list(year_in_prediction = yip)),
    fit = list(summary.fixed = data.frame(mean = c(-3, -0.2, 1), sd = 0.1, row.names = c("(Intercept)", "dgr_z", "st_z")),
               summary.random = list(node1 = data.frame(mean = c(0.5, 0, 9, 9), sd = 0.1), yr1 = data.frame(mean = c(1.5, -2), sd = 0.3),
                                     kidx = data.frame(mean = c(0.2, -0.2, -0.3, 0.3), sd = 0.1), code_2018 = data.frame(ID = "u", mean = 0.1, sd = 0.1))))
  pts <- data.frame(grid_ID = c("a", "b"), BARRI = c("X", "Y"), code_2018 = "u", dist_nearest_private_green = 100)
  new <- predict_ma_inla_surface(mk(FALSE), pts, year = 2025); old <- predict_ma_inla_surface(mk(NULL), pts, year = 2025)
  expect_equal(new$eta, c(-3 + 0.5 - 0.3 + 0.1, -3 + 0 + 0.3 + 0.1), tolerance = 1e-10)
  expect_equal(old$eta - new$eta, c(-2, -2), tolerance = 1e-10)
  expect_lt(new$eta_sd[1], old$eta_sd[1])
})

# ---- a small real fit: the terms the default smart-trap model has ---------------------------------------------------
test_that("a fit on synthetic trap-hours has device and device-by-year intercepts and no year level", {
  skip_if_not_installed("INLA")
  set.seed(4)
  n_day <- 120L; dts <- c(as.Date("2024-05-01") + seq_len(n_day) - 1L, as.Date("2025-05-01") + seq_len(n_day) - 1L)
  g <- CJ(date_local = dts, hour = c(2, 8, 14, 20), trap_ID = c("T1", "T2", "T3"))
  g[, `:=`(temp_2m_c = 18 + 8 * sin((hour - 8) / 24 * 2 * pi) + stats::rnorm(.N), windspeed = stats::runif(.N, 0, 5), zt24_mid = hour + 0.5, test_pulse = 2)]
  shift <- c(T1 = 0.6, T2 = -0.4, T3 = 0)[g$trap_ID] + ifelse(g$trap_ID == "T1" & year(g$date_local) == 2025, 1.2, 0)   # one device changes between years
  g[, aedes_female := stats::rnbinom(.N, size = 2, mu = exp(-1 + 0.08 * (temp_2m_c - 18) + shift))]
  cad <- data.frame(trap_ID = c("T1", "T2", "T3"), cadence = 2L)
  m <- suppressWarnings(.st_fit_lfo(as.data.frame(g), era5_hourly = NULL, cadence = cad))
  expect_null(m$meta$yr_smooth); expect_identical(m$meta$year_term, "trap_year")
  expect_equal(nrow(m$meta$trap_year_ri), 6L)
  ty <- as.data.table(m$meta$trap_year_ri)
  expect_gt(ty[trap_ID == "T1" & year == 2025, mean] - ty[trap_ID == "T1" & year == 2024, mean], 0.5)     # the change sits in the device-by-year term
  nd <- data.frame(temp_2m_c = 25, windspeed = 2, zt24_mid = 14.5, test_pulse = 2, date_local = as.Date(c("2024-07-15", "2025-07-15")), trap_ID = "citywide")
  p <- predict_st_inla(m, nd)$st_hourly_pred
  expect_equal(p[1], p[2], tolerance = 1e-10)                                                            # and not in the prediction
  old <- suppressWarnings(.st_fit_lfo(as.data.frame(g), era5_hourly = NULL, cadence = cad, year_term = "rw1"))
  expect_false(is.null(old$meta$yr_smooth)); expect_null(old$meta$trap_year_ri)
  po <- predict_st_inla(old, nd)$st_hourly_pred; expect_false(isTRUE(all.equal(po[1], po[2])))           # the model with a year level does carry one
})
