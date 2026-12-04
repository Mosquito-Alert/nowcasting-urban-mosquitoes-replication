# detection_seasons(): the per-source detection-rule seasons behind the supplementary detections figure.
library(data.table)

test_that("each source's detection season follows its rule and the season in progress has no end", {
  days <- seq(as.Date("2024-01-01"), as.Date("2025-06-30"), by = "day")
  # smart traps: one device, a female every day from 10 May to 20 Oct 2024 and from 1 Apr 2025; pulses every hour
  st <- rbindlist(lapply(days, function(d) data.table(trap_ID = "T1", date_local = d, date_hour_utc = as.POSIXct(d) + 3600 * 0:23,
    aedes_female = as.integer((d >= as.Date("2024-05-10") & d <= as.Date("2024-10-20")) | d >= as.Date("2025-04-01")), test_pulse = 1L)))
  # BG traps: weekly deployments in 2024, positive from the one ending 21 June to the one ending 25 October
  ends <- seq(as.Date("2024-05-03"), as.Date("2024-11-29"), by = "7 days")
  bg <- data.table(trap_name = "B1", date = ends, trapping_effort = 7, females = as.integer(ends >= as.Date("2024-06-21") & ends <= as.Date("2024-10-25")))
  # Mosquito Alert: a presence every third day from 2 June to 30 September 2024
  ma <- data.table(date = seq(as.Date("2024-06-02"), as.Date("2024-09-30"), by = "3 days"), presence = TRUE)
  ds <- detection_seasons(st, bg, ma, years = 2024:2025, last_date = as.Date("2025-06-30"), ma_k = 2L)
  s <- ds$seasons
  expect_equal(s[year == 2024 & source == "Smart traps", start], as.Date("2024-05-10"))     # 7 of 14 from the first detection day
  expect_equal(s[year == 2024 & source == "Smart traps", end], as.Date("2024-10-20"))
  expect_equal(s[year == 2024 & source == "BG traps", start], as.Date("2024-06-15"))        # first day of the first positive deployment
  expect_equal(s[year == 2024 & source == "BG traps", end], as.Date("2024-10-25"))
  expect_equal(s[year == 2024 & source == "Mosquito Alert", start], as.Date("2024-06-02"))  # 2 presence days in 14 from the first report
  expect_equal(s[year == 2024 & source == "Mosquito Alert", end], as.Date("2024-09-30"))
  expect_equal(ds$combined[year == 2024, start], as.Date("2024-05-10")); expect_equal(ds$combined[year == 2024, end], as.Date("2024-10-25"))
  expect_equal(s[year == 2025 & source == "Smart traps", start], as.Date("2025-04-01")); expect_true(all(is.na(s[year == 2025, end])))
  expect_true(all(is.na(ds$combined[year == 2025, end])))
})

test_that("a stricter Mosquito Alert rule starts later and the BG share is carried for shading", {
  days <- seq(as.Date("2024-01-01"), as.Date("2024-12-31"), by = "day")
  st <- data.table(trap_ID = "T1", date_local = days, date_hour_utc = as.POSIXct(days), aedes_female = 0L, test_pulse = 1L)
  bg <- data.table(trap_name = c("B1", "B2"), date = as.Date("2024-07-10"), trapping_effort = 7, females = c(3L, 0L))
  ma <- data.table(date = as.Date("2024-06-01") + c(0, 3, 6, 9, 12, 20, 24, 28, 32, 36), presence = TRUE)
  d5 <- detection_seasons(st, bg, ma, years = 2024, last_date = as.Date("2024-12-31"), ma_k = 5L)$seasons[source == "Mosquito Alert"]
  d6 <- detection_seasons(st, bg, ma, years = 2024, last_date = as.Date("2024-12-31"), ma_k = 6L)$seasons[source == "Mosquito Alert"]
  expect_equal(d5$start, as.Date("2024-06-01"))   # 1, 4, 7, 10 and 13 June: five presence days in the window from 1 June
  expect_true(is.na(d6$start))                     # no 14-day window ever holds six
  daily <- detection_seasons(st, bg, ma, years = 2024, last_date = as.Date("2024-12-31"))$daily
  expect_equal(unique(daily[source == "BG traps" & detect == TRUE, share]), 0.5)   # one of the two deployments positive
})
