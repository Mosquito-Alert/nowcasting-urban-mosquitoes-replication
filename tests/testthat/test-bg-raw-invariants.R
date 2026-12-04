# Structural invariants of the combined BG table, plus a test that rebuilds it
# from the raw workbooks. The rebuild does not depend on the state of the
# targets store, so it guards at once against a reader that drops the
# zero-catch collections and leaves the count model a zero-truncated sample.
library(data.table)

raw_dir <- function() file.path(proj_root(), "data/raw/bg_trap_data")

test_that("rebuilding from the raw workbooks keeps zero-catch collections", {
  skip_if_not(dir.exists(raw_dir()), "raw BG workbooks not present")
  bg <- as.data.table(make_bg_raw_combined(bg_trap_data_dir = raw_dir()))

  # 2018 comes from a separate CSV reader with no species filter; the checks below are on the workbooks
  by_year <- bg[, .(n = .N, zeros = sum(females == 0)), by = year_src][order(year_src)]
  recent <- by_year[year_src != 2018]
  expect_true(all(recent$zeros > 0))                       # every recent year has zeros
  expect_gt(sum(recent$zeros) / sum(recent$n), 0.15)       # about 28%; 2.7% if the species is selected first
  expect_gt(nrow(bg), 1900)                                # 2090; 1662 if the species is selected first
})

test_that("the rebuilt table has one row per trap-date with usable effort", {
  skip_if_not(dir.exists(raw_dir()), "raw BG workbooks not present")
  bg <- as.data.table(make_bg_raw_combined(bg_trap_data_dir = raw_dir()))
  expect_false(any(duplicated(bg[, .(trap_name, date)])))
  expect_true(all(bg$trapping_effort >= 1))
  expect_true(all(bg$trapping_effort < 100))
  expect_false(any(is.na(bg$females)))
  expect_true(all(bg$females >= 0))
  expect_false(any(is.na(bg$date)))
})

test_that("the stored table satisfies the same structural invariants", {
  # Checks the store itself. The number of rows is not asserted here: the store
  # can lag the code until the pipeline is run again.
  skip_without_store("bg_raw_combined")
  bg <- as.data.table(tar_read_store("bg_raw_combined"))
  expect_false(any(duplicated(bg[, .(trap_name, date)])))
  expect_true(all(bg$trapping_effort >= 1 & bg$trapping_effort < 100))
  expect_false(any(is.na(bg$females)))
  expect_true(2018 %in% bg$year_src)
})
