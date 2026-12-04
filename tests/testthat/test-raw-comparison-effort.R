# The raw cross-source comparison: the smart-trap effort unit.
# A device that pulses every hour sends 24 pulses on a full day, one that pulses every half hour 48; both
# are one operating trap-day. A fixed 48-pulse denominator would count the hourly
# devices (every device installed from 2025) as half a trap-day and double their catch per trap. Pulses
# received measure connectivity rather than operation (one 2026 device fell to 4 a day while catching all
# day), so a device counts one trap-day on every day it pulsed at all.
test_that("raw-comparison smart-trap effort counts a device that pulsed as one trap-day whatever its cadence", {
  d <- as.Date("2025-07-01")
  hours <- seq(as.POSIXct("2025-07-01 00:00", tz = "Europe/Madrid"), by = "hour", length.out = 24)
  sts <- rbind(
    data.frame(date_local = d, date_hour_local = hours, trap_ID = "half-hourly", aedes_female = 1L, test_pulse = 2L),
    data.frame(date_local = d, date_hour_local = hours, trap_ID = "hourly",      aedes_female = 1L, test_pulse = 1L),
    data.frame(date_local = d, date_hour_local = hours, trap_ID = "silent",      aedes_female = 0L, test_pulse = 0L))
  bg <- data.frame(date = d, females = 3, trapping_effort = 1, pseudo = FALSE)
  ma <- data.frame(date = d, presence = TRUE)
  trs <- data.frame(date = d, SE = 0.1)
  out <- build_raw_comparison_weekly(bg, sts, ma, trs)$daily
  expect_equal(out$st_trapping_effort, 2)          # the two devices that pulsed; the silent one is not operating
  expect_equal(out$st_count_adj, 48 / 2)            # 24 females per device per trap-day
  # a device that pulsed only four times still counts one operating day (connectivity, not operation)
  sts2 <- sts[sts$trap_ID == "hourly", ]; sts2$test_pulse <- c(rep(1L, 4), rep(0L, 20))
  one <- build_raw_comparison_weekly(bg, sts2, ma, trs)$daily
  expect_equal(one$st_trapping_effort, 1)
})
