#!/usr/bin/env Rscript
# Open-data release of the smart-trap hourly table (Frictionless Data Package): one row per device-hour
# with the two columns the models use (female Aedes detections, test pulses) and a device table (first and
# last day, hours, pulse cadence, 0.025-degree cell). No coordinates. Reads the store (sts_hourly, st_cadence).
#   Rscript scripts/make_st_open_data.R [version]
suppressMessages({ library(targets); library(data.table) }); invisible(lapply(list.files("R", "[.]R$", full.names = TRUE), source))
version <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "1.0.0"
# The table stops at the last hour of the weather record: the smart-trap model uses only the hours that have
# weather, and the hourly table of the store can run a few days beyond it.
last_hour <- max(as.POSIXct(tar_read(era5_bcn_hourly)$time_utc, tz = "UTC"))
x <- make_st_open_hourly(tar_read(sts_hourly), tar_read(st_cadence), last_hour_utc = last_hour,
                         smart_trap_locations = read_smart_trap_locations("data/smart_trap_locations.csv"))
last_local <- as.POSIXlt(last_hour, tz = "Europe/Madrid"); day_month <- function(t) sprintf("%d %s", t$mday, month.name[t$mon + 1L])
last_utc <- as.POSIXlt(last_hour, tz = "UTC")
f <- .frictionless_field
schemas <- list(
  smart_trap_hourly = list(
    f("device_id", "string", "Smart-trap device label (not a location). A label ending in 'b' is the later series of the device of that number, listed separately in the source and treated as a separate trap in the article.", constraints = list(required = TRUE)),
    f("hour_utc", "datetime", "Start of the hour, UTC (ISO 8601).", constraints = list(required = TRUE)),
    f("hour_local", "datetime", "Start of the hour, Europe/Madrid local time."),
    f("aedes_female", "integer", "Insects the device classified as female Aedes during the hour (treated as Ae. albopictus in the article).", constraints = list(required = TRUE, minimum = 0)),
    f("test_pulse", "integer", "Test signals (pulses) the device sent during the hour; its full hourly complement is given in the device table.", constraints = list(required = TRUE, minimum = 0))),
  smart_trap_devices = list(
    f("device_id", "string", "Device identifier.", constraints = list(required = TRUE, unique = TRUE)),
    f("first_day", "date", "First local day with any record."), f("last_day", "date", "Last local day with any record."),
    f("n_hours", "integer", "Device-hours in the hourly table."), f("n_aedes_female", "integer", "Female Aedes detections in the hourly table."),
    f("cell_025deg", "string", "0.025-degree cell (lon_lat of the lower-left corner) containing the device's site (its first site, for a device that moved), the resolution at which Mosquito Alert publishes sampling effort."),
    f("pulses_per_hour", "integer", "Characteristic test-pulse cadence: 2 (every 30 min) for the five devices installed in 2020-2021, 1 (hourly) for the devices installed from 2025.")))
readme <- c("# Smart-trap hourly detections, Barcelona (Vectrack devices, 2020-2026)", "",
  "One row per device-hour: female Aedes detections and test pulses, the two variables the smart-trap model of",
  "the article uses; a device table gives each device's period of operation, pulse cadence and 0.025-degree cell.",
  "Hours with no detection and no pulse do not appear. Device coordinates are not released.",
  sprintf("The table ends with the hour that starts at %s UTC on %s %d (%s on %s, local time):", format(last_utc, "%H:%M"), day_month(last_utc), last_utc$year + 1900L, format(last_local, "%H:%M"), day_month(last_local)),
  "the last hour of the weather record that the article uses. The smart-trap model uses no later hour.",
  "A device label ending in `b` is the later series of the device of that number, which the source lists under a",
  "separate label and the article's model treats as a separate trap.",
  "", sprintf("Version %s. Built by `scripts/make_st_open_data.R` of the replication code (https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication).", version),
  "Licence: CC BY 4.0. Cite the article ('Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making') and this package.", "",
  frictionless_loading_section(c(hourly = "smart_trap_hourly", devices = "smart_trap_devices"),
    note = "`hour_utc` is read as a time in UTC. `hour_local` is the same hour on the local clock (Europe/Madrid) and is written without a time zone: R labels it UTC and pandas leaves it without one."))
dir <- sprintf("data/open/smart_trap_hourly_v%s", version)
write_frictionless_package(list(smart_trap_hourly = x$hourly, smart_trap_devices = x$devices), schemas, dir,
  name = "smart-trap-hourly-barcelona", title = "Smart-trap hourly female Aedes detections and test pulses, Barcelona 2020-2026",
  description = "Hourly female Aedes detections and test pulses from the Vectrack smart-trap network in Barcelona, as used in the article 'Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making'.",
  version = version, readme = paste(readme, collapse = "\n"), provenance = list(generated_by = "scripts/make_st_open_data.R", code_repository = "https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication"))
cat(sprintf("wrote %s: %d device-hours, %d devices, to %s UTC\n", dir, nrow(x$hourly), nrow(x$devices), format(last_utc, "%Y-%m-%d %H:%M"))); print(x$devices[, .(device_id, first_day, last_day, n_hours, pulses_per_hour)])
