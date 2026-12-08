# Regression tests of several data-handling rules (units, sun times, effort).
suppressMessages(library(data.table))   # the readers use setnames()/setDT() unqualified, as the pipeline attaches data.table
fn_text <- function(f) gsub("\\s+", " ", paste(deparse(f, width.cutoff = 500L), collapse = " "))

test_that("the 2018 BG reader applies the same quality gate as the workbooks", {
  txt <- fn_text(.read_bg_2018)
  expect_true(grepl("is.na(comments_classification) | comments_classification > 1", txt, fixed = TRUE))
  expect_false(grepl("comments_classification := NA_real_", txt, fixed = TRUE))
  csv <- file.path(proj_root(), "data/raw/bg_trap_data/Datos capturas BCN2018_vf.csv")
  skip_if_not(file.exists(csv), "the 2018 BG CSV is not present")
  d <- .read_bg_2018(csv)
  expect_equal(nrow(d), 453)                                   # 464 rows, 11 flagged
  expect_true(all(is.na(d$comments_classification) | d$comments_classification > 1))
})

test_that("population density is in persons per hectare, the effort model's training unit", {
  expect_true(grepl("pop / (.data$AREA/1e4)", fn_text(make_bcn_map_pop), fixed = TRUE) ||
              grepl("pop/(.data$AREA/10000)", fn_text(make_bcn_map_pop), fixed = TRUE))
})

test_that("the night around a date uses the adjacent calendar days' sun times, not the adjacent rows'", {
  tz <- "Europe/Madrid"
  mk <- function(date) {
    hours <- seq(as.POSIXct(paste(date, "00:00"), tz = tz), by = "hour", length.out = 24)
    data.frame(trap_ID = "T", date_local = as.Date(date), date_hour_local = hours,
               sunrise_local = as.POSIXct(paste(date, "07:00"), tz = tz),
               sunset_local  = as.POSIXct(paste(date, "20:00"), tz = tz))
  }
  x <- rbind(mk("2026-09-01"), mk("2026-09-05"))               # a four-day gap, then the series ends
  z <- add_zt24_midpoint(x)
  expect_true(all(is.finite(z$zt24_mid)))                      # the last day's evening and the post-gap night are defined
  night_after_gap <- z[z$date_local == as.Date("2026-09-05") & lubridate::hour(z$date_hour_local) < 7, ]
  expect_true(all(night_after_gap$zt24_mid > 12 & night_after_gap$zt24_mid < 24))   # scaled against yesterday's sunset, not 1 September's
  expect_equal(as.numeric(difftime(z$next_sunrise_local[z$date_local == as.Date("2026-09-05")][1],
                                   z$sunrise_local[z$date_local == as.Date("2026-09-05")][1], units = "hours")), 24)
})

test_that("_targets.R pins the effort data to its version DOI, exposes the freeze switch, and raises the draw counts", {
  root <- proj_root(); skip_if(is.na(root), "no _targets.R above the test directory")
  txt <- readLines(file.path(root, "_targets.R"))
  expect_true(any(grepl('trs_zenodo_doi <- "10.5281/zenodo.24769323"', txt, fixed = TRUE)))
  expect_true(any(grepl("nowcast_freeze_inputs && file.exists(trs_daily_filename)", txt, fixed = TRUE)))
  expect_true(any(grepl("nowcast_freeze_inputs && file.exists(smart_trap_events_filename)", txt, fixed = TRUE)))
  expect_true(any(grepl('TARGETS_PRED_NDRAWS_CITYWIDE", unset = "250"', txt, fixed = TRUE)))
  expect_false(any(grepl("n_members = 15L", c(txt, readLines(file.path(root, "scripts/run_seasonal_eval_sweep.R"))), fixed = TRUE)))
  for (f in list(run_seasonal_eval_sweep, make_seasonal_overlay_extra_year)) expect_equal(eval(formals(f)$n_members), 51L)
})

test_that("BG trap-day weather comes from the ERA5-Land record, on the local calendar day", {
  e <- data.frame(time_utc = as.POSIXct("2018-07-01 00:00", tz = "UTC") + 3600 * 0:47, t2m = 273.15 + 25, d2m = 273.15 + 15, u10 = 3, v10 = 4)
  w <- .era5_daily_weather(e)
  expect_equal(nrow(w), 3)                                     # 48 UTC hours straddle three Madrid calendar days
  expect_equal(unique(round(w$temp_2m_c, 6)), 25)
  expect_equal(unique(round(w$windspeed, 6)), 5)
  expect_true(all(w$rh > 50 & w$rh < 60))
  expect_true("era5_bcn_hourly" %in% names(formals(make_source_coverage_summary)))
})

test_that("_targets.R parses", {
  root <- proj_root(); skip_if(is.na(root), "no project root")
  expect_silent(invisible(parse(file.path(root, "_targets.R"), keep.source = FALSE)))
})

test_that("the refresh_* targets honour NOWCAST_FREEZE_INPUTS", {
  root <- proj_root(); skip_if(is.na(root), "no project root")
  txt <- readLines(file.path(root, "_targets.R"))
  for (nm in c("refresh_trs_daily_file", "refresh_malert_reports_zenodo_file")) {
    i <- grep(paste0("name = ", nm), txt, fixed = TRUE); expect_length(i, 1L)
    blk <- paste(txt[i:(i + 16)], collapse = "\n")
    expect_true(grepl("if (!nowcast_freeze_inputs)", blk, fixed = TRUE), info = nm)
  }
})
