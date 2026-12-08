# Four demonstration smart-trap devices are left out of the hourly series by their labels
# (st_excluded_devices in R/parameters.R), and the row ledger shows what that removed.
# The tests use a few invented events: one agency device and two of the excluded labels.
library(data.table)

toy_events <- function() {
  t0 <- as.POSIXct("2026-10-01 10:05:00", tz = "UTC")
  data.table(
    trap_ID = c("ASPB-025", "ASPB-025", "ASPB-025", "AA-243 (DemoMOBVEC)", "AA-243 (DemoMOBVEC)", "AA-289 (DemoMOBVECwifi)"),
    client_name = c("ASPB-025", "ASPB-025", "ASPB-025", "AA-243 (DemoMOBVEC)", "AA-243 (DemoMOBVEC)", "AA-289 (DemoMOBVECwifi)"),
    record_time = t0 + c(0, 600, 3600, 0, 60, 120),
    classification = c("Aedes female", "Test pulse", "Aedes female", "Aedes female", "Test pulse", "Aedes female"),
    lat = 41.38258, lng = 2.17707, TigacellID = "2.175_41.375")
}

test_that("the excluded labels are the four demonstration devices, exactly", {
  expect_identical(st_excluded_devices, c("AA-243 (DemoMOBVEC)", "AA-244 (DemoMOBVEC)", "AA-246 (DemoMOBVEC)", "AA-289 (DemoMOBVECwifi)"))
})

test_that("excluded devices leave the hourly series and nothing else changes", {
  ev <- toy_events()
  all_h <- as.data.table(make_sts_hourly_from_events(ev))
  expect_warning(cut_h <- as.data.table(make_sts_hourly_from_events(ev, exclude_trap_ids = st_excluded_devices)),
                 "AA-244 \\(DemoMOBVEC\\); AA-246 \\(DemoMOBVEC\\)")   # two of the four are not in the toy events
  expect_false(any(cut_h$trap_ID %in% st_excluded_devices))
  expect_equal(cut_h, all_h[!trap_ID %in% st_excluded_devices])
  expect_equal(sum(cut_h$aedes_female), 2L)
})

test_that("labels match exactly: a device whose label only resembles an excluded one is kept", {
  ev <- toy_events(); ev[4:5, `:=`(trap_ID = "AA-243", client_name = "AA-243")]
  h <- suppressWarnings(as.data.table(make_sts_hourly_from_events(ev, exclude_trap_ids = st_excluded_devices)))
  expect_true("AA-243" %in% h$trap_ID)
})

test_that("no exclusion list leaves the events as they were", {
  ev <- toy_events()
  expect_equal(make_sts_hourly_from_events(ev, exclude_trap_ids = NULL), make_sts_hourly_from_events(ev))
})

test_that("the row ledger lists the exclusion as its own step and the drop is what was excluded", {
  ev <- toy_events()
  h <- suppressWarnings(make_sts_hourly_from_events(ev, exclude_trap_ids = st_excluded_devices))
  L <- make_row_ledger(smart_trap_events = ev, st_excluded_devices = st_excluded_devices, sts_hourly = h)
  ex <- L[step == "smart_trap_events after the device exclusion (by label)"]
  expect_equal(ex$rows, 3L); expect_equal(ex$units, 1L); expect_equal(ex$signal, 2)
  expect_match(ex$note, "AA-243 \\(DemoMOBVEC\\)")
  D <- row_ledger_drops(L)[from_step == "smart_trap_events (all classified signals)"]
  expect_equal(D$to_step, "smart_trap_events after the device exclusion (by label)")
  expect_equal(D$rows_lost, 3L); expect_equal(D$signal_lost, 2)
  expect_equal(L[step == "sts_hourly (trap-hours)", step_order], 3L)
})

test_that("the pipeline passes the list where the hourly series and the ledger are built", {
  root <- proj_root(); skip_if(is.na(root), "project root not found")
  txt <- paste(readLines(file.path(root, "_targets.R")), collapse = "\n")
  expect_true(grepl("make_sts_hourly_from_events(smart_trap_events, exclude_trap_ids = st_excluded_devices)", txt, fixed = TRUE))
  expect_true(grepl("st_excluded_devices = st_excluded_devices, sts_hourly = sts_hourly", txt, fixed = TRUE))
})
