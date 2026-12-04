# Forecast errors of the backtest beside the benchmark of earlier seasons (R/forecast_error_functions.R), the
# weather-horizon restriction and the peak in season_boundaries_count(), and the backtest figure's marked continuation.
library(data.table)

test_that("with a weather horizon, an event beyond it is not scored; without one, every event to 30 November is scored", {
  fv <- synth_fvbe(shift = 7)
  old <- season_boundaries_count(fv, smooth_days = 1L)
  expect_true(all(old$forecasts[year == 2023, end_scored]))                              # trajectories run to 30 November
  h <- season_boundaries_count(fv, smooth_days = 1L, horizon_days = 180L)
  f <- h$forecasts[year == 2023]
  expect_equal(f[cutoff_month %in% c(2, 4), end_scored], c(FALSE, FALSE))                # day 280 lies beyond 1 Feb / 1 Apr + 180 d
  expect_equal(f[cutoff_month %in% c(6, 8), end_scored], c(TRUE, TRUE))
  expect_equal(f[cutoff_month %in% c(2, 4), start_scored], c(TRUE, TRUE))                # day 120 lies inside both
  expect_equal(f[cutoff_month == 2, horizon_end], as.Date("2023-02-01") + 179L)
  expect_equal(f[cutoff_month == 8, horizon_end], as.Date("2023-11-30"))                 # capped at the trajectory's end
  expect_equal(h$settings$horizon_days, 180L); expect_null(old$settings$horizon_days)
  expect_equal(h$by_cutoff[cutoff_month == 6, end_mae], 7); expect_true(is.na(h$by_cutoff[cutoff_month == 2, n_end]))
})

test_that("the peak is the day of the smoothed maximum, scored like the boundaries; the season in progress has none", {
  b <- season_boundaries_count(synth_fvbe(shift = 7), smooth_days = 1L, horizon_days = 180L)
  expect_equal(yd(b$observed[year == 2023, obs_peak]), 120)                              # first day of the flat top
  expect_true(is.na(b$observed[year == 2025, obs_peak]))
  f <- b$forecasts[year == 2024]
  expect_equal(f[cutoff_month %in% c(2, 4), peak_scored], c(TRUE, TRUE)); expect_equal(f[cutoff_month %in% c(6, 8), peak_scored], c(FALSE, FALSE))
  expect_equal(f[peak_scored == TRUE, peak_err_days], c(7L, 7L))
  expect_equal(b$by_cutoff[cutoff_month == 4, peak_mae], 7); expect_equal(b$by_cutoff[cutoff_month == 4, n_peak], 2L)
  expect_true(all(b$forecasts[year == 2025, peak_scored] == FALSE))
})

test_that("forecast errors carry three series, and the benchmark is the median of the earlier seasons", {
  fv <- synth_fvbe(shift = 7); fv$forecasts[line == "operational", bg_val := bg_val * 2]
  e <- backtest_forecast_errors(fv, smooth_days = 1L)
  expect_setequal(unique(e$timing$series), c("operational", "perfect", "calendar"))
  st <- e$timing[event == "start"]
  expect_true(all(st[series == "operational", err_days] == 7)); expect_true(all(st[series == "perfect", err_days] == 0))
  cal <- st[series == "calendar"]
  expect_true(all(is.na(cal[year == 2023, err_days])))                                   # no earlier season to take a median of
  expect_true(all(abs(cal[year == 2024, err_days]) <= 1)); expect_equal(unique(cal[year == 2024, n_prior]), 1L)   # the same day of the year, up to the leap day
  expect_true(all(abs(cal[year == 2025, err_days]) <= 1)); expect_equal(unique(cal[year == 2025, n_prior]), 2L)
  by <- e$timing_by_cutoff[event == "start" & cutoff_month == 2]
  expect_equal(by[series == "operational", mae], 7); expect_equal(by[series == "operational", n], 3L); expect_equal(by[series == "calendar", n], 2L)
  expect_false(any(e$timing$event == "end" & e$timing$cutoff_month %in% c(2, 4)))        # beyond the weather horizon
  # magnitude: complete years only, over the days the forecast covers
  m <- e$magnitude
  expect_false(any(m$year == 2025)); expect_equal(unique(m[cutoff_month == 2 & year == 2023, to]), as.Date("2023-02-01") + 179L)
  expect_equal(unique(m[cutoff_month == 8 & year == 2023, to]), as.Date("2023-11-30"))
  expect_equal(m[series == "perfect", ratio], rep(1, 8))
  expect_true(all(m[series == "operational" & cutoff_month == 8, ratio] > 1.8 & m[series == "operational" & cutoff_month == 8, ratio] < 2.3))
  expect_equal(nrow(m[series == "calendar"]), 4L); expect_true(all(m[series == "calendar", year] == 2024))
  expect_true(all(abs(log(m[series == "calendar", ratio])) < 0.03))                      # the earlier season has the same level
  mb <- e$magnitude_by_cutoff
  expect_equal(mb[series == "perfect" & cutoff_month == 6, fold_error], 1); expect_true(mb[series == "operational" & cutoff_month == 8, fold_error] > 1.8)
  # the whole trajectory instead of the weather horizon, and a subset of forecast years
  w <- backtest_forecast_errors(fv, smooth_days = 1L, horizon_days = NULL)
  expect_true(any(w$timing$event == "end" & w$timing$cutoff_month == 2)); expect_equal(unique(w$magnitude[cutoff_month == 2 & year == 2023, to]), as.Date("2023-11-30"))
  y <- backtest_forecast_errors(fv, smooth_days = 1L, years = 2024L)
  expect_equal(unique(y$timing$year), 2024L); expect_equal(unique(y$magnitude$year), 2024L)
  expect_equal(unique(y$timing[series == "calendar" & event == "start", n_prior]), 1L)   # the benchmark still sees the earlier seasons
})

test_that("the error figure and the notes are written", {
  e <- backtest_forecast_errors(synth_fvbe(shift = 7), smooth_days = 1L)
  td <- tempfile("fe"); dir.create(td)
  f <- make_forecast_error_fig(e, paste0(td, "/"), min_n = 1L); expect_true(file.exists(f)); expect_gt(file.info(f)$size, 5000)
  md <- write_forecast_error_notes(e, dir = td); txt <- readLines(md)
  expect_true(any(grepl("Season start", txt))); expect_true(any(grepl("Magnitude over the days forecast", txt)))
  expect_true(any(grepl("180 days covered by the weather forecast", txt)))
  expect_true(all(file.exists(file.path(td, c("forecast_errors_timing.csv", "forecast_errors_timing_by_cutoff.csv", "forecast_errors_magnitude.csv", "forecast_errors_magnitude_by_cutoff.csv")))))
})

test_that("the backtest figure marks the continuation beyond the weather forecast, and draws no mark without a horizon", {
  fv <- synth_fvbe(shift = 7); td <- tempfile("bt"); dir.create(td)
  a <- suppressWarnings(make_forecast_vs_best_estimate_fig(fv, td, years = 2023:2024, value = "bg", file = "old.png"))
  b <- suppressWarnings(make_forecast_vs_best_estimate_fig(fv, td, years = 2023:2024, value = "bg", horizon_days = 180L, file = "new.png"))
  expect_true(file.exists(a)); expect_true(file.exists(b)); expect_gt(file.info(b)$size, 5000)
  txt <- gsub("\\s+", " ", paste(deparse(make_forecast_vs_best_estimate_fig, width.cutoff = 500L), collapse = " "))
  expect_true(grepl("op[date >= last_fc]", txt, fixed = TRUE)); expect_true(is.null(formals(make_forecast_vs_best_estimate_fig)$horizon_days))
  cut <- suppressWarnings(make_forecast_vs_best_estimate_fig(fv, td, years = 2023:2024, value = "bg", horizon_days = 180L, show_tail = FALSE, file = "cut.png"))
  expect_true(file.exists(cut)); expect_true(isTRUE(formals(make_forecast_vs_best_estimate_fig)$show_tail))
})

test_that("the pipeline carries the error targets, and the backtest script cannot report a member count it did not use", {
  root <- proj_root(); skip_if(is.na(root), "no _targets.R above the test directory")
  txt <- readLines(file.path(root, "_targets.R")); expect_silent(parse(text = txt))
  for (nm in c("forecast_errors", "forecast_errors_fig", "forecast_errors_notes")) expect_true(any(grepl(sprintf("name = %s,", nm), txt, fixed = TRUE)), info = nm)
  one <- gsub("\\s+", " ", paste(txt, collapse = " "))
  expect_true(grepl('years = 2021:2026, value = "bg", horizon_days = 180L', one, fixed = TRUE))   # the count figure: every scored season and the season in progress
  expect_true(grepl("backtest_forecast_errors(forecast_vs_best_estimate, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, horizon_days = 180L)", one, fixed = TRUE))
  sc <- paste(readLines(file.path(root, "scripts/run_forecast_vs_best_estimate.R")), collapse = "\n")
  expect_silent(parse(text = sc))
  expect_equal(lengths(regmatches(sc, gregexpr("n_members = N_MEMBERS", sc, fixed = TRUE))), 2L)   # the call and the metadata, one variable
  expect_false(grepl("n_members *= *[0-9]+L", sc))
})
