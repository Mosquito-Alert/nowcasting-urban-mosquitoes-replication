# ============================================================================
# Open-data releases beyond the BG collections (see bg_open_data_functions.R):
#   - the smart-trap hourly table the models use (device, hour, female Aedes, test pulses),
#   - the Mosquito Alert presence records the models use (the public Zenodo dataset covers
#     967 of the 1,106: the 2026 reports and the AI-classified recent reports postdate its
#     last release, v1.055.2026 of 24 Feb 2026).
# Both are written as Frictionless Data Packages (datapackage.json + CSV + README). Neither
# carries participant identifiers. The smart-trap device table gives each device's position from
# data/smart_trap_locations.csv; the presence table's location columns are chosen with the
# `location` argument of make_ma_open_presences().
# ============================================================================

#' Device labels for release. Some labels of the source carry a note in
#' parentheses that names a place (a later deployment of a numbered device, which the source lists, and the
#' smart-trap model treats, as a separate trap). Such a label is released as the device's label followed by "b".
#' A label of any other form, or two labels that would coincide, stops the build.
#' @param ids Device labels of the source (`trap_ID`).
#' @return Character vector of the same length.
st_open_device_labels <- function(ids) {
  ids <- as.character(ids); u <- unique(ids)
  new <- sub("[[:space:]]*[(][^)]*[)][[:space:]]*$", "b", u)
  bad <- new[!grepl("^ASPB[ -][0-9]+b?$", new)]
  if (length(bad)) stop("st_open_device_labels(): unexpected device label(s) for release: ", paste(bad, collapse = "; "))
  if (anyDuplicated(new)) stop("st_open_device_labels(): two device labels coincide after relabelling")
  unname(stats::setNames(new, u)[ids])
}

#' Smart-trap hourly table for release: one row per device-hour, the columns the models use.
#' @param sts_hourly target `sts_hourly`.
#' @param st_cadence target `st_cadence` (device pulse cadence).
#' @param last_hour_utc last hour to release (POSIXct), or NULL to release every hour. The script passes the
#'   last hour of the weather record: the smart-trap model uses only the hours that have weather, and the
#'   hourly table can run a few days beyond it.
#' @param smart_trap_locations Table read by read_smart_trap_locations() (name, lat, lon). When given, each
#'   device's position (lat, lon) and 0.025-degree cell come from its listed position (the first listed, for a
#'   device with more than one; a label ending in 'b' takes the position of its device number), because the
#'   newer devices send a placeholder position with their events. A device without a listed position stops the
#'   build. NULL keeps the cell of each device's first event and adds no position.
#' @return list(hourly = data.table, devices = data.table).
make_st_open_hourly <- function(sts_hourly, st_cadence, last_hour_utc = NULL, smart_trap_locations = NULL) {
  h <- data.table::copy(data.table::as.data.table(sts_hourly))
  need <- c("trap_ID", "date_hour_utc", "date_hour_local", "aedes_female", "test_pulse", "TigacellID")
  miss <- setdiff(need, names(h)); if (length(miss)) stop("make_st_open_hourly(): missing columns: ", paste(miss, collapse = ", "))
  if (!is.null(last_hour_utc)) h <- h[date_hour_utc <= as.POSIXct(last_hour_utc, tz = "UTC")]
  h[, trap_ID := st_open_device_labels(trap_ID)]
  hourly <- h[, .(device_id = as.character(trap_ID),
                  hour_utc = format(lubridate::with_tz(date_hour_utc, "UTC"), "%Y-%m-%dT%H:00:00Z"),
                  hour_local = format(date_hour_local, "%Y-%m-%dT%H:00:00"),
                  aedes_female = as.integer(aedes_female), test_pulse = as.integer(test_pulse))][order(device_id, hour_utc)]
  cad <- data.table::as.data.table(st_cadence)[, .(device_id = st_open_device_labels(trap_ID), pulses_per_hour = as.integer(cadence))]
  devices <- h[, .(first_day = min(as.Date(date_local)), last_day = max(as.Date(date_local)), n_hours = .N,
                   n_aedes_female = sum(aedes_female, na.rm = TRUE), cell_025deg = as.character(TigacellID[1])), by = .(device_id = as.character(trap_ID))]
  if (!is.null(smart_trap_locations) && nrow(smart_trap_locations)) {
    loc <- data.table::as.data.table(smart_trap_locations)[, .(lat = lat[1], lon = lon[1]), by = .(label = smart_trap_label(name))]
    cell <- stats::setNames(paste(round(floor(loc$lon / 0.025) * 0.025, 3), round(floor(loc$lat / 0.025) * 0.025, 3), sep = "_"), loc$label)
    base <- sub("b$", "", devices$device_id)
    miss <- setdiff(base, names(cell))
    if (length(miss)) stop("make_st_open_hourly(): no position in the location table for ", paste(miss, collapse = ", "))
    devices[, `:=`(cell_025deg = unname(cell[base]), lat = loc$lat[match(base, loc$label)], lon = loc$lon[match(base, loc$label)])]
  }
  devices <- merge(devices, cad, by = "device_id", all.x = TRUE)[order(first_day)]
  if ("lat" %in% names(devices)) data.table::setcolorder(devices, c("device_id", "first_day", "last_day", "n_hours", "n_aedes_female", "lat", "lon", "cell_025deg", "pulses_per_hour"))
  list(hourly = hourly, devices = devices)
}

#' Mosquito Alert presence records for release: the rows the models treat as presences.
#' `location` chooses what is released about where the report was made: "exact" (lon/lat as used by the
#' models), "cell" (the 0.025-degree sampling cell plus the 400 m hexagon and neighbourhood), or "both".
#' @param mosquito_alert_data target `mosquito_alert_data`.
#' @param location "cell" (the default), "exact" or "both", as above.
make_ma_open_presences <- function(mosquito_alert_data, location = c("cell", "exact", "both")) {
  location <- match.arg(location)
  m <- data.table::as.data.table(mosquito_alert_data)[presence %in% TRUE]
  out <- m[, .(report_id = as.character(version_uuid),
               date = as.Date(date), creation_time_utc = format(lubridate::with_tz(lubridate::as_datetime(creation_time_utc), "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
               validation = c("1" = "ai_high_confidence", "2" = "expert")[as.character(tiger_certainty)],
               cell_025deg = as.character(TigacellID), grid_id_400m = as.character(grid_ID), neighbourhood = as.character(BARRI),
               landcover_ua_code = as.character(code_2018), dist_private_green_m = round(as.numeric(dist_nearest_private_green), 0),
               lon = as.numeric(lon), lat = as.numeric(lat))]
  if (location == "cell") out[, c("lon", "lat") := NULL]
  if (location == "exact") out[, c("cell_025deg", "grid_id_400m", "neighbourhood") := NULL]
  out[order(date, report_id)]
}

.frictionless_field <- function(name, type, description, ...) c(list(name = name, type = type, description = description), list(...))

#' Section "Loading the data" of a package README: how to read the package with the Frictionless tools for R and
#' Python. The lines of code were run as printed, from inside a package folder, with the versions named at the end.
#' @param vars Named character vector: the name of each object = the name of the resource it is read from.
#' @param note Optional sentence(s) put before the versions.
#' @return Character vector of README lines.
frictionless_loading_section <- function(vars, note = NULL) {
  one <- length(vars) == 1L
  c("## Loading the data", "",
    sprintf("The CSV file%s in any software. `datapackage.json` describes %s in the Frictionless Data Package format (https://frictionlessdata.io): every field, with its type and its meaning. Software that reads the format applies the types on loading (dates, times, whole numbers, missing values).",
            if (one) " opens" else "s open", if (one) "it" else "them"), "",
    "In R, with the frictionless package (`install.packages(\"frictionless\")`), from the folder that holds the files:", "",
    "```r", "library(frictionless)", "package <- read_package(\"datapackage.json\")",
    sprintf("%s <- read_resource(package, \"%s\")", names(vars), vars), "```", "",
    "In Python, with frictionless and pandas (`pip install \"frictionless[pandas]\"`):", "",
    "```python", "from frictionless import Package", "package = Package(\"datapackage.json\")",
    sprintf("%s = package.get_resource(\"%s\").to_pandas()", names(vars), vars), "```", "",
    paste(c(note, "Checked with frictionless 1.2.1 for R and frictionless 5.21.0 for Python."), collapse = " "))
}

#' Write tables as one Frictionless Data Package (datapackage.json, one CSV per table, README).
#' @param tables Named list of data.frames, one per table.
#' @param schemas Named list (same names) of field lists, the tables' schemas.
#' @param dir Folder to write into (created if needed).
#' @param name,title,description,version The package's metadata in datapackage.json.
#' @param readme Lines of the README.md written beside it.
#' @param licence The licence entry of datapackage.json (name and path).
#' @param provenance The provenance entry of datapackage.json.
write_frictionless_package <- function(tables, schemas, dir, name, title, description, version, readme,
                                       licence = list(name = "CC-BY-4.0", path = "https://creativecommons.org/licenses/by/4.0/"),
                                       provenance = list()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  resources <- lapply(names(tables), function(nm) {
    f <- file.path(dir, paste0(nm, ".csv")); data.table::fwrite(data.table::as.data.table(tables[[nm]]), f, na = "")
    list(name = nm, path = basename(f), profile = "tabular-data-resource", format = "csv", mediatype = "text/csv", encoding = "utf-8",
         bytes = file.size(f), hash = paste0("sha256:", digest::digest(f, algo = "sha256", file = TRUE)),
         schema = list(fields = schemas[[nm]], missingValues = list("")))
  })
  pkg <- list(profile = "tabular-data-package", name = name, title = title, description = description, version = version,
              created = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), licenses = list(licence),
              provenance = provenance, resources = resources)
  jsonlite::write_json(pkg, file.path(dir, "datapackage.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
  writeLines(readme, file.path(dir, "README.md"))
  invisible(dir)
}
