# The row ledger must count what is there and make a silent loss visible.
library(data.table)

toy_bg <- function(n2020 = 4L, n2021 = 3L) data.table(
  date = as.Date(c(rep("2020-07-01", n2020), rep("2021-07-01", n2021))),
  trap_name = paste0("T", seq_len(n2020 + n2021)), females = c(0, 5, 0, 2, 7, 0, 1)[seq_len(n2020 + n2021)],
  trapping_effort = 7)

test_that("BG steps are counted by year with units, signal and zero share", {
  raw <- toy_bg(); L <- make_row_ledger(bg_raw_combined = raw, bg_raw_weather = raw)
  a <- L[step == "bg_raw_combined"]
  expect_equal(a$year, c(2020L, 2021L)); expect_equal(a$rows, c(4L, 3L)); expect_equal(a$units, c(4L, 3L))
  expect_equal(a$signal, c(7, 8)); expect_equal(a$zero_share, c(0.5, 1 / 3))
  expect_equal(nrow(row_ledger_drops(L)[rows_lost != 0]), 0L)
})

test_that("a filter that deletes the zero catches shows up as lost rows with no lost signal", {
  raw <- toy_bg(); filtered <- raw[females > 0]            # a silent loss, in miniature
  D <- row_ledger_drops(make_row_ledger(bg_raw_combined = raw, bg_raw_weather = filtered))
  expect_equal(D$rows_lost, c(2L, 1L)); expect_equal(D$signal_lost, c(0, 0))
})

test_that("pseudo rows are kept out of the real-collection steps and listed on their own", {
  md <- rbind(cbind(toy_bg(), pseudo = FALSE), data.table(date = as.Date("2021-01-10"), trap_name = "T9", females = 0, trapping_effort = 7, pseudo = TRUE))
  L <- make_row_ledger(bg_model_data = md)
  expect_equal(L[step == "bg_model_data (real collections)", sum(rows)], 7L)
  expect_equal(L[step == "bg_model_data (pseudo-zero rows)", rows], 1L)
})

test_that("Mosquito Alert presences and pseudoabsences are tracked as separate chains", {
  ma <- data.table(date = as.Date("2023-06-01") + 0:5, presence = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE), grid_ID = c(1, 1, 2, 3, 3, 4))
  L <- make_row_ledger(mosquito_alert_data = ma, ma_model_frame = ma[-6])
  expect_equal(L[step == "mosquito_alert_data: presences", rows], 2L)
  expect_equal(L[step == "mosquito_alert_data: pseudoabsences", c(rows, units)], c(4L, 3L))
  D <- row_ledger_drops(L)
  expect_equal(D[chain == "pseudoabsences", rows_lost], 1L); expect_equal(D[chain == "presences", rows_lost], 0L)
})

test_that("missing hours inside the weather record are reported", {
  tm <- seq(as.POSIXct("2026-01-01 00:00", tz = "UTC"), by = "hour", length.out = 48)[-c(10, 11, 12)]
  L <- make_row_ledger(era5_bcn_hourly = data.table(time_utc = tm))
  expect_equal(L$rows, 45L); expect_equal(L$units, 48L); expect_equal(L$signal, 3)
})
