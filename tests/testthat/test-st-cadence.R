# Per-device test-pulse cadence rule for the smart-trap (ST) model.
# Pins: the life-long modal cadence per device, the firmware-change warning, which
# trap-hours the two rules keep and with what offset, the prediction offset on both
# rules, and the rename merge (off by default).

hourly <- function(id, days, pulses) {
  # one row per hour; `pulses` recycled over the hours
  h <- expand.grid(date_local = as.Date(days), hour = 0:23)
  data.frame(trap_ID = id, date_local = h$date_local, test_pulse = rep_len(pulses, nrow(h)),
             aedes_female = 0L, temp_2m_c = 25, windspeed = 2, rh = 60, meanTM14_lag7d = 24,
             zt24_mid = h$hour + 0.5, stringsAsFactors = FALSE)
}
summer <- seq(as.Date("2025-06-01"), as.Date("2025-06-30"), by = "day")

test_that("st_device_cadence() takes the life-long mode among pulse-hours and ignores zero-pulse hours", {
  legacy <- hourly("ASPB 1", summer, c(2, 2, 2, 2, 1, 0))     # mostly 2, some 1, some 0
  new    <- hourly("ASPB-030", summer, c(1, 1, 1, 2, 0))       # mostly 1, ~20% 2-pulse hours
  cad <- st_device_cadence(rbind(legacy, new))
  expect_equal(cad$cadence[cad$trap_ID == "ASPB 1"], 2L)
  expect_equal(cad$cadence[cad$trap_ID == "ASPB-030"], 1L)
  expect_equal(cad$share_operating[cad$trap_ID == "ASPB 1"], mean(legacy$test_pulse >= 2))
  expect_true(all(cad$warn_months == ""))
})

test_that("st_device_cadence() warns when an in-season month's mode departs from the life-long cadence", {
  d <- rbind(hourly("ASPB 1", seq(as.Date("2024-06-01"), as.Date("2024-09-30"), by = "day"), 2),
             hourly("ASPB 1", seq(as.Date("2024-10-01"), as.Date("2024-10-31"), by = "day"), 1))  # a full month at 1 pulse
  expect_warning(cad <- st_device_cadence(d), "differs from the life-long cadence")
  expect_equal(cad$cadence, 2L)
  expect_equal(cad$warn_months, "2024-10")
  # a flaky winter month must not warn (it is outside the in-season months)
  d2 <- rbind(hourly("ASPB 5", seq(as.Date("2024-06-01"), as.Date("2024-09-30"), by = "day"), 2),
              hourly("ASPB 5", seq(as.Date("2024-01-01"), as.Date("2024-01-31"), by = "day"), 1))
  expect_silent(cad2 <- st_device_cadence(d2))
  expect_equal(cad2$cadence, 2L)
})

test_that(".st_apply_pulse_rule(): threshold keeps >= min pulses with a log offset; cadence keeps a device's full hours with offset 0", {
  d <- rbind(hourly("ASPB 1", summer[1:5], c(2, 2, 1, 0)), hourly("ASPB-030", summer[1:5], c(1, 1, 2, 0)))   # no ties in the modes
  cad <- st_device_cadence(d)
  thr <- suppressWarnings(.st_apply_pulse_rule(d, min_test_pulse = 2))   # drops most of the 1-pulse device: warns by design
  expect_equal(attr(thr, "pulse_rule"), "threshold")
  expect_true(all(thr$test_pulse >= 2))
  expect_equal(thr$logpulse, log(thr$test_pulse))
  expect_false("ASPB-030" %in% thr$trap_ID[thr$test_pulse >= 2 & thr$test_pulse < 2])  # the 1-pulse device's 1-pulse hours are gone under a threshold of 2
  rd <- suppressWarnings(.st_apply_pulse_rule(d, cadence = cad))   # the toy data drop > 25% of hours, which warns by design
  expect_equal(attr(rd, "pulse_rule"), "cadence")
  expect_true(all(rd$logpulse == 0))
  expect_equal(sum(rd$trap_ID == "ASPB 1"), sum(d$trap_ID == "ASPB 1" & d$test_pulse >= 2))
  expect_equal(sum(rd$trap_ID == "ASPB-030"), sum(d$trap_ID == "ASPB-030" & d$test_pulse >= 1))
  expect_error(.st_apply_pulse_rule(d, cadence = cad[cad$trap_ID == "ASPB 1", ]), "no cadence for device")
})

test_that(".st_apply_pulse_rule() warns when a rule discards more than a quarter of a year's hours", {
  d <- hourly("ASPB-030", summer, 1)   # a 1-pulse device: threshold 2 drops everything
  expect_warning(.st_apply_pulse_rule(d, min_test_pulse = 2), "more than a quarter")
  expect_silent(.st_apply_pulse_rule(d, cadence = st_device_cadence(d)))
})

test_that(".st_effort_offset(): threshold rule is log(pulses); cadence rule is 0 for an operating device hour and log(trap-equivalents) on a grid", {
  cad <- data.frame(trap_ID = c("ASPB 1", "ASPB-030"), cadence = c(2L, 1L))
  meta_thr <- list(pulse_rule = "threshold", test_pulse_ref = 1.9, cadence = NULL)
  meta_cad <- list(pulse_rule = "cadence", test_pulse_ref = 1, cadence = cad, merge_renames = FALSE)
  nd <- data.frame(trap_ID = c("ASPB 1", "ASPB 1", "ASPB-030", "ASPB_1to5_CITY"), test_pulse = c(2, 1, 1, 3.764))
  expect_equal(.st_effort_offset(meta_thr, nd), log(nd$test_pulse))
  expect_equal(.st_effort_offset(meta_cad, nd), c(0, log(0.5), 0, log(3.764)))
  # no pulse column: threshold falls back to the reference; cadence counts a device hour as operating
  nd0 <- data.frame(trap_ID = c("ASPB 1", "ASPB_1to5_CITY"))
  expect_equal(.st_effort_offset(meta_thr, nd0), rep(log(1.9), 2))
  expect_equal(.st_effort_offset(meta_cad, nd0), c(0, log(1)))
})

test_that("rename merge maps the two 2026 identifiers to their parents and is off by default", {
  expect_equal(.st_merge_renames(c("ASPB 6 (Zoo 4x4)", "ASPB 7  (Pedralbes 4x4)", "ASPB 6", "ASPB-030")),
               c("ASPB 6", "ASPB 7", "ASPB 6", "ASPB-030"))
  d <- rbind(hourly("ASPB 6", summer[1:3], 1), hourly("ASPB 6 (Zoo 4x4)", summer[4:6], 1))
  cad <- st_device_cadence(d)
  expect_equal(sort(unique(.st_apply_pulse_rule(d, cadence = cad)$trap_ID)), c("ASPB 6", "ASPB 6 (Zoo 4x4)"))
  expect_equal(unique(.st_apply_pulse_rule(d, cadence = cad, merge_renames = TRUE)$trap_ID), "ASPB 6")
})
