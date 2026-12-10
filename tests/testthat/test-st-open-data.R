# Open-data release of the smart-trap hours (R/open_data_release_functions.R): device locations are not released,
# so a device label that carries a note in parentheses (a place) is made neutral, and nothing else may change.
library(data.table)

test_that("a label with a note in parentheses becomes the device's label followed by b; the others stay", {
  ids <- c("ASPB 6", "ASPB 6 (Somewhere 4x4)", "ASPB 7  (Elsewhere 4x4)", "ASPB-027", "ASPB 6 (Somewhere 4x4)", "ASPB 1")
  expect_identical(st_open_device_labels(ids), c("ASPB 6", "ASPB 6b", "ASPB 7b", "ASPB-027", "ASPB 6b", "ASPB 1"))
  expect_identical(st_open_device_labels(factor(ids)), st_open_device_labels(ids))
  expect_error(st_open_device_labels(c("ASPB 6b", "ASPB 6 (Somewhere)")), "coincide")
  expect_error(st_open_device_labels(c("ASPB 1", "Depot north")), "unexpected device label")
  expect_error(st_open_device_labels(c("ASPB 1", "ASPB 3 at the park")), "unexpected device label")
})

test_that("the released tables carry the neutral labels and the same counts", {
  h <- data.table(trap_ID = rep(c("ASPB 1", "ASPB 6 (Somewhere 4x4)"), each = 3L),
                  date_hour_utc = as.POSIXct("2026-02-01 00:00:00", tz = "UTC") + 3600 * rep(0:2, 2L),
                  aedes_female = c(0L, 2L, 1L, 4L, 0L, 3L), test_pulse = 1L, TigacellID = "2.175_41.375")
  h[, `:=`(date_hour_local = lubridate::with_tz(date_hour_utc, "Europe/Madrid"), date_local = as.Date(lubridate::with_tz(date_hour_utc, "Europe/Madrid")))]
  before <- copy(h)
  out <- make_st_open_hourly(h, data.table(trap_ID = c("ASPB 1", "ASPB 6 (Somewhere 4x4)"), cadence = c(2L, 1L)))
  expect_identical(h, before)                                                   # the input is not modified by reference
  expect_setequal(out$hourly$device_id, c("ASPB 1", "ASPB 6b")); expect_setequal(out$devices$device_id, c("ASPB 1", "ASPB 6b"))
  expect_identical(out$hourly[device_id == "ASPB 6b", aedes_female], c(4L, 0L, 3L))
  expect_identical(out$devices[device_id == "ASPB 6b", n_aedes_female], 7L); expect_identical(out$devices[device_id == "ASPB 6b", pulses_per_hour], 1L)
  expect_false(any(grepl("Somewhere", unlist(lapply(out, function(d) unlist(lapply(d, as.character)))))))
})

test_that("hours after the last hour given are left out, and the device table follows", {
  h <- data.table(trap_ID = rep(c("ASPB 1", "ASPB-027"), each = 4L),
                  date_hour_utc = as.POSIXct("2026-11-28 21:00:00", tz = "UTC") + 3600 * rep(0:3, 2L),
                  aedes_female = c(1L, 0L, 2L, 5L, 0L, 1L, 1L, 7L), test_pulse = 1L, TigacellID = "2.175_41.375")
  h[, date_hour_local := lubridate::with_tz(date_hour_utc, "Europe/Madrid")]
  h[, date_local := as.Date(format(date_hour_local, "%Y-%m-%d"))]
  cad <- data.table(trap_ID = c("ASPB 1", "ASPB-027"), cadence = c(2L, 1L))
  all_hours <- make_st_open_hourly(h, cad)
  to_23 <- make_st_open_hourly(h, cad, last_hour_utc = as.POSIXct("2026-11-28 23:00:00", tz = "UTC"))
  expect_identical(nrow(all_hours$hourly), 8L); expect_identical(nrow(to_23$hourly), 6L)
  expect_identical(max(to_23$hourly$hour_utc), "2026-11-28T23:00:00Z")
  expect_identical(to_23$devices[device_id == "ASPB 1", n_hours], 3L); expect_identical(to_23$devices[device_id == "ASPB 1", n_aedes_female], 3L)
  expect_identical(to_23$devices[device_id == "ASPB-027", n_aedes_female], 2L)
  expect_identical(to_23$devices[device_id == "ASPB-027", last_day], as.Date("2026-11-29"))   # 23:00 UTC is 00:00 of the next day in Barcelona
})

test_that("the device cell comes from the listed position, not from the placeholder the events carry", {
  h <- data.table(trap_ID = c("ASPB 4", "ASPB 4", "ASPB-029", "ASPB 7 (Pedralbes 4x4)"),
                  date_hour_utc = as.POSIXct("2026-06-01 10:00:00", tz = "UTC") + 3600 * 0:3,
                  aedes_female = 0L, test_pulse = 1L, TigacellID = "2.175_41.375")
  h[, date_hour_local := lubridate::with_tz(date_hour_utc, "Europe/Madrid")]
  h[, date_local := as.Date(format(date_hour_local, "%Y-%m-%d"))]
  cad <- data.table(trap_ID = unique(h$trap_ID), cadence = 1L)
  loc <- data.frame(name = c("ASPB 4 (first site)", "ASPB 4 (second site)", "ASPB-029", "ASPB 7 (Pedralbes 4x4)"),
                    lat = c(41.406460, 41.367406, 41.377279, 41.388301), lon = c(2.150678, 2.156942, 2.167262, 2.117406))
  out <- make_st_open_hourly(h, cad, smart_trap_locations = loc)
  expect_identical(out$devices[device_id == "ASPB 4", cell_025deg], "2.15_41.4")      # first listed site
  expect_identical(out$devices[device_id == "ASPB-029", cell_025deg], "2.15_41.375")
  expect_identical(out$devices[device_id == "ASPB 7b", cell_025deg], "2.1_41.375")    # a 'b' label takes its number's position
  expect_identical(make_st_open_hourly(h, cad)$devices[device_id == "ASPB-029", cell_025deg], "2.175_41.375")
  expect_error(make_st_open_hourly(h, cad, smart_trap_locations = loc[loc$name != "ASPB-029", ]), "no position")
})

test_that("the device table carries the listed position, first site first, in the schema's column order", {
  h <- data.table(trap_ID = c("ASPB 4", "ASPB 7 (Pedralbes 4x4)"), date_hour_utc = as.POSIXct("2026-06-01 10:00:00", tz = "UTC") + 3600 * 0:1,
                  aedes_female = 0L, test_pulse = 1L, TigacellID = "2.175_41.375")
  h[, date_hour_local := lubridate::with_tz(date_hour_utc, "Europe/Madrid")]
  h[, date_local := as.Date(format(date_hour_local, "%Y-%m-%d"))]
  loc <- data.frame(name = c("ASPB 4 (first site)", "ASPB 4 (second site)", "ASPB 7 (Pedralbes 4x4)"),
                    lat = c(41.406460, 41.367406, 41.388301), lon = c(2.150678, 2.156942, 2.117406))
  out <- make_st_open_hourly(h, data.table(trap_ID = unique(h$trap_ID), cadence = 1L), smart_trap_locations = loc)
  expect_identical(names(out$devices), c("device_id", "first_day", "last_day", "n_hours", "n_aedes_female", "lat", "lon", "cell_025deg", "pulses_per_hour"))
  expect_equal(out$devices[device_id == "ASPB 4", c(lat, lon)], c(41.406460, 2.150678))
  expect_equal(out$devices[device_id == "ASPB 7b", c(lat, lon)], c(41.388301, 2.117406))
  expect_false("lat" %in% names(make_st_open_hourly(h, data.table(trap_ID = unique(h$trap_ID), cadence = 1L))$devices))
})
