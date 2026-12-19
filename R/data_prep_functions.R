# data_prep_functions.R
#
# Functions that read the inputs and build the tables the three models are fitted to. After the municipal
# perimeter, the sections are:
#   - drain data: buffers around the storm drains with recorded Aedes activity;
#   - smart trap data: the key and the device list of the smart-trap platform;
#   - Mosquito Alert sampling effort: the download of the daily estimates from Zenodo;
#   - smart trap events and hourly tables: the download of the events, their counts by trap and hour joined
#     to ERA5-Land weather (the data of the smart-trap model), and an earlier daily table;
#   - bg trap data: an earlier daily table of the BG traps (the collections the BG trap model is fitted to
#     are read in R/bg_data_functions.R);
#   - mosquito alert data: the download of the public reports;
#   - land cover: the Urban Atlas layers, and the land-cover class of a point at its date;
#   - mosquito alert presences and pseudoabsences: the table the Mosquito Alert model is fitted to;
#   - spatial weights: the adjacency matrix of the neighbourhoods;
#   - BG trap model data: the BG collections joined to the predictions of the other two models;
#   - hourly smart trap data: zeitgeber time, the time-of-day covariate of the smart-trap model;
#   - mosquito alert data, smart-trap signal and report extract: the smart-trap signal joined to the
#     presences and pseudoabsences, and the reader of the extract of reports the presences come from.
# docs/data-inputs.md lists the input files, their sources and where the pipeline expects them.

#' The municipal perimeter of Barcelona as a single-row sf object
#'
#' Unions all polygons of the administrative-units layer. The layer holds the city's units at more than
#' one level (census sections and neighbourhoods among them), so `Area`, the sum of `AREA` over all its
#' rows, counts the city more than once.
#' @param bcn_map sf object of the administrative units of Barcelona, with an `AREA` column
#' @return single-row sf object: the union of the polygons, with `Area`
make_bcn_map_perimeter = function(bcn_map){
  bcn_map %>% summarise(Area = sum(AREA))
} 

# drain data ####

#' Buffers of 500 m around the storm drains in which Aedes activity was recorded, by year
#' @param drain_locations sf object of drain locations
#' @param drains_table_yearly yearly table of drain activity, with `year` and the logical `aedes_activity`
#' @return sf polygons in EPSG:3035: a 500 m buffer for each row of the yearly table with
#'   `aedes_activity`, with `year` and `aedes_activity_drain_500m` (TRUE in every row)
make_drains_yearly_water_buff500 = function(drain_locations, drains_table_yearly){
  
  drains_yearly_water = drain_locations %>% right_join(drains_table_yearly, multiple = "all") %>% filter(aedes_activity) 

  drains_yearly_water_buff500 = drains_yearly_water %>% dplyr::select(year, aedes_activity_drain_500m = aedes_activity) %>% st_transform(3035) %>% st_buffer(dist = 500) 
  
  return(drains_yearly_water_buff500)
  
}

#' Buffers of 200 m around the storm drains in which Aedes activity was recorded, by year
#' @param drain_locations sf object of drain locations
#' @param drains_table_yearly yearly table of drain activity, with `year` and the logical `aedes_activity`
#' @return sf polygons in EPSG:3035: a 200 m buffer for each row of the yearly table with
#'   `aedes_activity`, with `year` and `aedes_activity_drain_200m` (TRUE in every row)
make_drains_yearly_water_buff200 = function(drain_locations, drains_table_yearly){
  
  drains_yearly_water = drain_locations %>% right_join(drains_table_yearly, multiple = "all") %>% filter(aedes_activity) 
  
  drains_yearly_water_buff200 = drains_yearly_water %>% dplyr::select(year, aedes_activity_drain_200m = aedes_activity) %>% st_transform(3035) %>% st_buffer(dist = 200)
  
  return(drains_yearly_water_buff200)

  
}


# smart trap data ####

read_senscape_api_key <- function(
  env_var = "SENSCAPE_API_KEY",
  auth_file = "auth/senscape_api_key.txt"
) {
  key <- Sys.getenv(env_var, unset = "")
  if (nzchar(key)) return(key)

  if (file.exists(auth_file)) {
    key2 <- trimws(readLines(auth_file, warn = FALSE))
    key2 <- key2[nzchar(key2)][1]
    if (!is.na(key2) && nzchar(key2)) return(key2)
  }

  stop(
    "Senscape API key not found. Set env var ", env_var,
    " or create ", auth_file,
    " (this repo ignores auth/ via .gitignore)."
  )
}

senscape_get_devices_paged <- function(
  api_key,
  page_size = 100,
  max_pages = 2000,
  quiet = FALSE
) {
  stopifnot(is.character(api_key), length(api_key) == 1, nzchar(api_key))
  stopifnot(is.numeric(page_size), length(page_size) == 1, page_size >= 1)

  httr::set_config(httr::config(ssl_verifypeer = 0L))

  base_url <- "https://senscape.eu/api/devices"
  all_devices <- NULL

  repair_record_names <- function(x) {
    x <- as.list(x)
    nms <- names(x)
    if (is.null(nms)) nms <- rep("", length(x))

    empty <- is.na(nms) | !nzchar(nms)
    if (any(empty)) {
      nms[empty] <- paste0("...", seq_len(sum(empty)))
    }
    nms <- make.unique(nms)
    names(x) <- nms
    x
  }

  for (page_number in 0:(max_pages - 1)) {
    resp <- httr::GET(
      base_url,
      httr::add_headers(authorization = api_key),
      query = list(pageNumber = page_number, pageSize = page_size)
    )
    httr::stop_for_status(resp)

    payload <- jsonlite::fromJSON(httr::content(resp, "text"), simplifyVector = FALSE)
    devices <- payload$devices
    if (is.null(devices) || !length(devices)) break

    devices_tbl <- dplyr::bind_rows(purrr::map(devices, repair_record_names))
    all_devices <- dplyr::bind_rows(all_devices, devices_tbl)

    if (!quiet) {
      n_ids <- if ("_id" %in% names(all_devices)) dplyr::n_distinct(all_devices$`_id`) else nrow(all_devices)
      message("senscape devices: fetched page ", page_number, ", total distinct _id ", n_ids)
    }

    if (!is.null(payload$count) && is.numeric(payload$count)) {
      if (nrow(all_devices) >= payload$count) break
    }

    if (nrow(devices_tbl) < page_size) break
  }

  if (is.null(all_devices)) {
    return(tibble::tibble())
  }

  if ("_id" %in% names(all_devices)) {
    all_devices <- dplyr::distinct(all_devices, `_id`, .keep_all = TRUE)
  }
  all_devices
}

senscape_get_device_ids_by_tag_or_name <- function(
  api_key,
  name_prefix = "ASPB",
  tag = "ASPB",
  page_size = 100,
  quiet = TRUE
) {
  devices <- senscape_get_devices_paged(api_key = api_key, page_size = page_size, quiet = quiet)
  if (!nrow(devices)) return(character())

  has_name <- "name" %in% names(devices)
  has_tags <- "tags" %in% names(devices)

  keep <- rep(FALSE, nrow(devices))
  if (has_name) {
    keep <- keep | startsWith(as.character(devices$name), name_prefix)
  }
  if (has_tags) {
    keep <- keep | vapply(
      devices$tags,
      function(x) {
        if (is.null(x)) return(FALSE)
        any(as.character(x) %in% tag)
      },
      logical(1)
    )
  }

  devices <- devices[keep, , drop = FALSE]
  if (!"_id" %in% names(devices)) {
    stop("Devices payload did not include '_id'; cannot build device ID list")
  }
  unique(as.character(devices$`_id`))
}

infer_trap_id_from_client_name <- function(client_name) {
  client_name <- as.character(client_name)
  dplyr::case_when(
    startsWith(client_name, "ASPB 1") ~ "ASPB 1",
    startsWith(client_name, "ASPB 2") ~ "ASPB 2",
    startsWith(client_name, "ASPB 3") ~ "ASPB 3",
    startsWith(client_name, "ASPB 4") ~ "ASPB 4",
    startsWith(client_name, "ASPB 5") ~ "ASPB 5",
    TRUE ~ NA_character_
  )
}

# Mosquito Alert sampling effort (Zenodo) ####

#' Download Mosquito Alert sampling effort (daily) from Zenodo
#'
#' Uses `mosquitoR::download_zenodo()` to fetch the Zenodo record and then reads
#' the required file `sampling_effort_daily_cellres_025.csv.gz`.
#'
#' @param outfile Path to write an `.Rds`.
#' @param doi Zenodo DOI (default: 10.5281/zenodo.5802476).
#' @param zenodo_filename Name of the file inside the Zenodo record.
#' @param cache_dir Directory to store downloaded Zenodo files.
#' @param keep_cols Columns to keep (NULL: all); a column missing from the file is an error.
#' @param quiet Passed to `download_zenodo()`.
#'
#' @return `outfile` (invisibly), for use with `targets` `format = "file"`.
download_trs_daily_zenodo <- function(
  outfile,
  doi = "10.5281/zenodo.5802476",
  zenodo_filename = "sampling_effort_daily_cellres_025.csv.gz",
  cache_dir = "data/proc/zenodo_5802476",
  keep_cols = NULL,
  quiet = TRUE
) {
  stopifnot(is.character(outfile), length(outfile) == 1)
  stopifnot(is.character(doi), length(doi) == 1, nzchar(doi))
  stopifnot(is.character(zenodo_filename), length(zenodo_filename) == 1, nzchar(zenodo_filename))
  stopifnot(is.character(cache_dir), length(cache_dir) == 1, nzchar(cache_dir))

  dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  # Resolve the concept DOI to the current version first, so that the file
  # extracted is tied to a specific record rather than to whatever happens to be
  # lying in the cache directory (extracting the first zip found in the cache
  # directory would keep re-extracting an old version once one is there).
  record_id <- sub("^10\\.5281/zenodo\\.", "", doi)
  record <- jsonlite::fromJSON(rawToChar(curl::curl_fetch_memory(
    paste0("https://zenodo.org/api/records/", record_id))$content))
  resolved_doi <- record$doi
  resolved_version <- record$metadata$version
  if (!quiet) message("Zenodo ", doi, " resolves to ", resolved_doi, " (", resolved_version, ")")

  # One sub-directory per resolved version: downloads and extraction never mix
  # versions, and old versions can be deleted safely.
  version_dir <- file.path(cache_dir, gsub("[^A-Za-z0-9._-]", "_", resolved_doi))
  dir.create(version_dir, recursive = TRUE, showWarnings = FALSE)

  mosquitoR::download_zenodo(doi = resolved_doi, path = version_dir, parallel = TRUE, quiet = quiet)

  csv_path <- file.path(version_dir, zenodo_filename)

  # Zenodo GitHub-integration records ship a ZIP of the tagged repository;
  # extract this version's zip into a fresh directory and look for the file.
  if (!file.exists(csv_path)) {
    zip_files <- list.files(version_dir, pattern = "\\.zip$", full.names = TRUE)
    if (length(zip_files) != 1) {
      stop("Expected exactly one zip in ", version_dir, ", found ", length(zip_files))
    }
    unzip_dir <- file.path(version_dir, "unzipped")
    unlink(unzip_dir, recursive = TRUE)
    dir.create(unzip_dir, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(zip_files[[1]], exdir = unzip_dir)

    hits <- list.files(unzip_dir, pattern = paste0("^", zenodo_filename, "$"), recursive = TRUE, full.names = TRUE)
    if (length(hits) != 1) {
      stop("Expected exactly one '", zenodo_filename, "' in ", zip_files[[1]], ", found ", length(hits))
    }
    csv_path <- hits[[1]]
  }

  if (!file.exists(csv_path)) {
    files <- list.files(cache_dir, recursive = TRUE)
    stop(
      "Expected file '", zenodo_filename, "' not found under '", cache_dir, "'. ",
      "Downloaded files include: ", paste(utils::head(files, 30), collapse = ", ")
    )
  }

  x <- readr::read_csv(csv_path, show_col_types = FALSE, progress = FALSE)

  # Minimal normalization to keep downstream joins stable.
  if ("date" %in% names(x)) x$date <- lubridate::as_date(x$date)
  if ("TigacellID" %in% names(x)) x$TigacellID <- as.character(x$TigacellID)

  # Optionally subset to the canonical column set (the v2 "open" dataset ships
  # extra tenure-bin columns that the pipeline does not use).
  if (!is.null(keep_cols)) {
    missing <- setdiff(keep_cols, names(x))
    if (length(missing)) stop("Zenodo effort file is missing expected columns: ",
                              paste(missing, collapse = ", "))
    x <- x[, keep_cols]
  }

  # Record the specific Zenodo version this concept DOI resolved to, alongside the
  # data, as a reproducibility record: concept DOIs always point to the latest
  # version, so this pins the exact version and the retrieval date.
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    meta_path <- file.path(dirname(outfile),
      paste0(tools::file_path_sans_ext(basename(outfile)), "_zenodo_source.json"))
    src <- list(concept_doi = doi, zenodo_filename = zenodo_filename,
                retrieved_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
    src <- c(src, tryCatch({
      cid <- sub(".*zenodo\\.", "", doi)
      rec <- jsonlite::fromJSON(paste0("https://zenodo.org/api/records/", cid))
      pick <- function(v) if (!is.null(v) && length(v)) as.character(v)[[1]] else NA_character_
      list(resolved_version_doi = pick(rec$doi), zenodo_record_id = pick(rec$id),
           version = pick(rec$metadata$version),
           publication_date = pick(rec$metadata$publication_date))
    }, error = function(e) list(resolve_error = substr(conditionMessage(e), 1, 200))))
    tryCatch(jsonlite::write_json(src, meta_path, auto_unbox = TRUE, pretty = TRUE),
             error = function(e) NULL)
  }

  readr::write_rds(x, outfile)
  invisible(outfile)
}

download_senscape_smart_trap_events <- function(
  outfile,
  api_key = NULL,
  device_prefix = "ASPB",
  device_tag = "ASPB",
  devices_page_size = 100,
  start_datetime = NULL,
  end_datetime = lubridate::now(tzone = "UTC"),
  backfill = FALSE,
  backfill_start_datetime = lubridate::as_datetime("2020-01-01T00:00:00", tz = "UTC"),
  cell_mask = 0.025
) {
  stopifnot(is.character(outfile), length(outfile) == 1)
  dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)

  if (is.null(api_key)) {
    api_key <- read_senscape_api_key()
  }

  # Incremental fetch: resume from last record_time if outfile exists.
  stored <- NULL
  if (file.exists(outfile)) {
    stored <- readr::read_rds(outfile)
    if (!is.null(stored) && nrow(stored)) {
      if ("record_time" %in% names(stored)) stored$record_time <- as.character(stored$record_time)
      if ("processed" %in% names(stored)) stored$processed <- as.character(stored$processed)
    }
  }

  stored_min <- NULL
  stored_max <- NULL
  if (!is.null(stored) && nrow(stored) && "record_time" %in% names(stored)) {
    stored_min <- suppressWarnings(min(lubridate::as_datetime(stored$record_time), na.rm = TRUE))
    stored_max <- suppressWarnings(max(lubridate::as_datetime(stored$record_time), na.rm = TRUE))
    if (!is.finite(stored_min)) stored_min <- NULL
    if (!is.finite(stored_max)) stored_max <- NULL
  }

  # If a file exists and start_datetime is not supplied, default to appending from the latest timestamp.
  append_start_datetime <- start_datetime
  if (is.null(append_start_datetime) && !is.null(stored_max)) {
    append_start_datetime <- stored_max
  }

  if (is.null(append_start_datetime)) {
    append_start_datetime <- backfill_start_datetime
  }

  device_ids <- senscape_get_device_ids_by_tag_or_name(
    api_key = api_key,
    name_prefix = device_prefix,
    tag = device_tag,
    page_size = devices_page_size,
    quiet = TRUE
  )

  if (!length(device_ids)) {
    stop("No Senscape devices matched prefix '", device_prefix, "' or tag '", device_tag, "'.")
  }

  pulls <- list()

  # Optional historical backfill (only if we have a stored_min to backfill up to).
  if (isTRUE(backfill) && !is.null(stored_min) && !is.null(backfill_start_datetime)) {
    if (lubridate::as_datetime(backfill_start_datetime) < stored_min) {
      pulls$backfill <- mosquitoR::get_senscape_data(
        api_key = api_key,
        start_datetime = lubridate::as_datetime(backfill_start_datetime),
        end_datetime = lubridate::as_datetime(stored_min),
        deviceIds = device_ids
      )
    }
  }

  # Forward append (skip if interval is empty).
  if (!is.null(append_start_datetime) && lubridate::as_datetime(append_start_datetime) <= lubridate::as_datetime(end_datetime)) {
    pulls$append <- mosquitoR::get_senscape_data(
      api_key = api_key,
      start_datetime = lubridate::as_datetime(append_start_datetime),
      end_datetime = lubridate::as_datetime(end_datetime),
      deviceIds = device_ids
    )
  }

  out <- dplyr::bind_rows(c(list(stored), pulls))

  # De-duplicate by event id if present.
  if (!is.null(out) && nrow(out) && "_id" %in% names(out)) {
    out <- dplyr::distinct(out, `_id`, .keep_all = TRUE)
  }

  # Minimal cleaning: numeric coordinates and timestamps as date-times.
  if (nrow(out)) {
    if (!"processed" %in% names(out)) {
      out$processed <- NA
    }
    out <- out %>%
      dplyr::mutate(
        lat = suppressWarnings(as.numeric(.data$lat)),
        lng = suppressWarnings(as.numeric(.data$lng)),
        record_time = lubridate::as_datetime(.data$record_time),
        processed = lubridate::as_datetime(.data$processed)
      )

    # Fix missing locations using most common non-missing per client_name.
    if (all(c("client_name", "lat", "lng") %in% names(out))) {
      fixed <- out %>%
        dplyr::filter(!is.na(.data$lng), .data$lng != 0, !is.na(.data$lat), .data$lat != 0) %>%
        dplyr::select(client_name, lat, lng) %>%
        dplyr::group_by(.data$client_name, .data$lng, .data$lat) %>%
        dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
        dplyr::group_by(.data$client_name) %>%
        dplyr::slice_max(.data$n, n = 1, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::rename(fixed_lng = lng, fixed_lat = lat)

      out <- out %>%
        dplyr::left_join(fixed, by = "client_name") %>%
        dplyr::mutate(
          lng = dplyr::if_else((!is.na(.data$lng) & .data$lng != 0), .data$lng, .data$fixed_lng),
          lat = dplyr::if_else((!is.na(.data$lat) & .data$lat != 0), .data$lat, .data$fixed_lat)
        ) %>%
        dplyr::select(-dplyr::any_of(c("fixed_lng", "fixed_lat")))
    }

    # Add helper columns for hourly modeling.
    out <- out %>%
      dplyr::mutate(
        trap_ID = dplyr::coalesce(
          if ("trap_ID" %in% names(.)) .data$trap_ID else NA_character_,
          infer_trap_id_from_client_name(.data$client_name),
          as.character(.data$client_name)
        ),
        record_time_local = lubridate::with_tz(.data$record_time, tzone = "Europe/Madrid"),
        date = as.Date(.data$record_time_local),
        date_hour = lubridate::floor_date(.data$record_time_local, unit = "hour"),
        hour = lubridate::hour(.data$record_time_local),
        year = lubridate::year(.data$record_time_local),
        masked_lon = floor(.data$lng / cell_mask) * cell_mask,
        masked_lat = floor(.data$lat / cell_mask) * cell_mask,
        TigacellID = paste(.data$masked_lon, .data$masked_lat, sep = "_")
      )
  }

  readr::write_rds(out, outfile)
  return(outfile)
}

make_sts_hourly_from_events <- function(
  smart_trap_events,
  tz_local = "Europe/Madrid",
  end_date = NULL,
  exclude_trap_ids = NULL   # device labels (exact trap_ID) to leave out; see st_excluded_devices in R/parameters.R
) {
  if (is.null(smart_trap_events) || !nrow(smart_trap_events)) {
    return(tibble::tibble())
  }

  x <- smart_trap_events
  if (!"trap_ID" %in% names(x) && "client_name" %in% names(x)) {
    x <- x %>% dplyr::mutate(trap_ID = infer_trap_id_from_client_name(.data$client_name))
  }
  # Devices left out by label, before the hours are counted. A label that is not in the events is reported with a
  # warning, so that a renamed device does not come back in unnoticed.
  if (length(exclude_trap_ids)) {
    absent <- setdiff(exclude_trap_ids, unique(as.character(x$trap_ID)))
    if (length(absent)) {
      warning("make_sts_hourly_from_events(): excluded device label(s) not in the events: ",
              paste(absent, collapse = "; "), call. = FALSE)
    }
    x <- x[!(as.character(x$trap_ID) %in% exclude_trap_ids), , drop = FALSE]
  }

  x %>%
    dplyr::mutate(
      record_time_utc = lubridate::as_datetime(.data$record_time, tz = "UTC"),
      date_hour_utc = lubridate::floor_date(.data$record_time_utc, unit = "hour"),
      record_time_local = lubridate::with_tz(.data$record_time_utc, tzone = tz_local),
      date_hour_local = lubridate::floor_date(.data$record_time_local, unit = "hour"),
      date_local = lubridate::as_date(.data$record_time_local)
    ) %>%
    { if (is.null(end_date)) . else dplyr::filter(., .data$date_local <= end_date) } %>%
    dplyr::group_by(.data$trap_ID, .data$date_hour_utc, .data$date_hour_local, .data$date_local) %>%
    dplyr::summarise(
      aedes_female = sum(.data$classification == "Aedes female", na.rm = TRUE),
      aedes_male = sum(.data$classification == "Aedes male", na.rm = TRUE),
      culex_female = sum(.data$classification == "Culex female", na.rm = TRUE),
      culex_male = sum(.data$classification == "Culex male", na.rm = TRUE),
      test_pulse = sum(.data$classification == "Test pulse", na.rm = TRUE),
      any_aedes_female = aedes_female > 0,
      # Carry a representative location for sunrise/sunset features.
      # smart_trap_events is pre-cleaned to have lat/lng filled per device.
      lat = dplyr::first(stats::na.omit(.data$lat)),
      lng = dplyr::first(stats::na.omit(.data$lng)),
      TigacellID = dplyr::first(stats::na.omit(.data$TigacellID)),
      .groups = "drop"
    ) %>%
    dplyr::filter(!is.na(.data$trap_ID)) %>%
    dplyr::arrange(.data$trap_ID, .data$date_hour_utc)
}

#' Aggregate hourly smart-trap data to a single citywide series
#'
#' Sums mosquito counts and `test_pulse` across traps by hour, producing a
#' single time series suitable for citywide modeling.
#'
#' The output includes a synthetic `trap_ID` (default: "CITY") so that
#' downstream helpers (e.g., sunrise/sunset features and `add_zt24_midpoint()`)
#' can run unchanged.
#'
#' @param sts_hourly Output of `make_sts_hourly_from_events()`.
#' @param trap_ids Optional character vector of trap IDs to include (e.g. `paste0("ASPB ", 1:5)`).
#'   If `NULL`, uses all traps.
#' @param city_trap_id Synthetic trap id label for the aggregated series.
#'
#' @return Tibble aggregated by `date_hour_utc` / `date_hour_local`.
#'
#' @export
make_sts_hourly_citywide_from_traps <- function(
  sts_hourly,
  trap_ids = NULL,
  city_trap_id = "CITY"
) {
  if (is.null(sts_hourly) || !nrow(sts_hourly)) {
    return(tibble::tibble())
  }

  x <- sts_hourly
  if (!is.null(trap_ids)) {
    x <- x %>% dplyr::filter(.data$trap_ID %in% trap_ids)
  }
  if (!nrow(x)) {
    return(tibble::tibble())
  }

  # Use a fixed representative location for the aggregated series (so that
  # sunrise/sunset features are stable and do not depend on which traps happen
  # to report in a given hour).
  rep_loc <- x %>%
    dplyr::transmute(
      lat = suppressWarnings(as.numeric(.data$lat)),
      lng = suppressWarnings(as.numeric(.data$lng))
    ) %>%
    dplyr::filter(!is.na(.data$lng), .data$lng != 0, !is.na(.data$lat), .data$lat != 0) %>%
    dplyr::distinct(.data$lng, .data$lat)

  if (nrow(rep_loc)) {
    rep_lat <- mean(rep_loc$lat, na.rm = TRUE)
    rep_lng <- mean(rep_loc$lng, na.rm = TRUE)
  } else {
    rep_lat <- NA_real_
    rep_lng <- NA_real_
  }

  out <- x %>%
    dplyr::group_by(.data$date_hour_utc, .data$date_hour_local, .data$date_local) %>%
    dplyr::summarise(
      trap_ID = city_trap_id,
      aedes_female = sum(.data$aedes_female, na.rm = TRUE),
      aedes_male = sum(.data$aedes_male, na.rm = TRUE),
      culex_female = sum(.data$culex_female, na.rm = TRUE),
      culex_male = sum(.data$culex_male, na.rm = TRUE),
      test_pulse = sum(.data$test_pulse, na.rm = TRUE),
      any_aedes_female = aedes_female > 0,
      # Representative location for sunrise/sunset calculations.
      lat = rep_lat,
      lng = rep_lng,
      TigacellID = {
        v <- stats::na.omit(.data$TigacellID)
        if (length(v)) as.character(v[[1]]) else NA_character_
      },
      .groups = "drop"
    ) %>%
    dplyr::mutate(trap_ID = as.factor(.data$trap_ID)) %>%
    dplyr::arrange(.data$date_hour_utc)

  out
}

merge_era5_hourly_with_sts_hourly <- function(sts_hourly, era5_bcn_hourly) {
  if (!nrow(sts_hourly)) return(sts_hourly)
  if (!nrow(era5_bcn_hourly)) return(sts_hourly)

  era5 <- era5_bcn_hourly %>%
    dplyr::mutate(time_utc = lubridate::as_datetime(.data$time_utc, tz = "UTC"))

  sts <- sts_hourly %>%
    dplyr::mutate(date_hour_utc = lubridate::as_datetime(.data$date_hour_utc, tz = "UTC"))

  sts %>%
    dplyr::left_join(era5, by = c("date_hour_utc" = "time_utc"))
}

make_sts_hourly_era5_model_data <- function(
  sts_hourly_era5,
  outcome = c("aedes_female"),
  require_complete_era5 = TRUE
) {
  outcome <- match.arg(outcome)

  if (is.null(sts_hourly_era5) || !nrow(sts_hourly_era5)) {
    return(tibble::tibble())
  }

  x <- sts_hourly_era5 %>%
    dplyr::mutate(
      trap_ID = as.factor(.data$trap_ID),
      hour_local = as.numeric(lubridate::hour(.data$date_hour_local)),
      doy_local = lubridate::yday(.data$date_local),
      any_aedes_female = as.integer(.data$aedes_female > 0),
      total_mosquito = .data$aedes_female + .data$aedes_male + .data$culex_female + .data$culex_male,
      temp_2m_c = K2C(.data$t2m),
      dewpoint_2m_c = K2C(.data$d2m),
      rh = rh_magnus(dewpoint_2m_c = .data$dewpoint_2m_c, temp_2m_c = .data$temp_2m_c),
      rh = pmin(100, pmax(0, .data$rh)),
      windspeed = windspeed_from_components(.data$u10, .data$v10)
    )

  # Add sunrise/sunset derived features (hours since sunrise / until sunset),
  # so that time of day can be modelled in solar time rather than clock time.
  if (!all(c("sunrise_local", "sunset_local", "hrs_since_sunrise", "hrs_until_sunset") %in% names(x))) {
    if (!requireNamespace("suncalc", quietly = TRUE)) {
      stop("Package 'suncalc' is required to compute sunrise/sunset features.")
    }

    tz_local <- lubridate::tz(x$date_hour_local)
    if (is.null(tz_local) || !nzchar(tz_local)) {
      tz_local <- "Europe/Madrid"
    }

    # Ensure we have a location to compute sun times. If lat/lng are absent,
    # fall back to the masked cell id (approximate, but fine at city scale).
    if (!all(c("lat", "lng") %in% names(x)) && "TigacellID" %in% names(x)) {
      parts <- strsplit(as.character(x$TigacellID), "_", fixed = TRUE)
      x$lng <- suppressWarnings(as.numeric(vapply(parts, function(p) if (length(p) >= 1) p[[1]] else NA_character_, character(1))))
      x$lat <- suppressWarnings(as.numeric(vapply(parts, function(p) if (length(p) >= 2) p[[2]] else NA_character_, character(1))))
    }

    if (all(c("lat", "lng") %in% names(x))) {
      # Ensure one (lat, lng) per trap-date. Location can jitter within a day;
      # sunrise/sunset won't, so we just pick the first non-missing location.
      sun_key <- x %>%
        dplyr::mutate(lat = as.numeric(.data$lat), lng = as.numeric(.data$lng)) %>%
        dplyr::group_by(.data$trap_ID, .data$date_local) %>%
        dplyr::summarise(
          lat = dplyr::first(stats::na.omit(.data$lat)),
          lng = dplyr::first(stats::na.omit(.data$lng)),
          .groups = "drop"
        ) %>%
        dplyr::filter(!is.na(.data$lat), !is.na(.data$lng))

      if (nrow(sun_key)) {
        # getSunlightTimes() is not reliably vectorized over lat/lon in
        # all suncalc versions; compute per trap-date row.
        sun_times_list <- Map(
          f = function(date, lat, lon) {
            suncalc::getSunlightTimes(
              date = as.Date(date),
              lat = lat,
              lon = lon,
              tz = tz_local
            )[1, c("sunrise", "sunset")]
          },
          date = sun_key$date_local,
          lat = sun_key$lat,
          lon = sun_key$lng
        )

        sun_times <- dplyr::bind_rows(lapply(sun_times_list, as.data.frame))
        sun_key <- sun_key %>%
          dplyr::mutate(
            sunrise_local = lubridate::as_datetime(sun_times$sunrise, tz = tz_local),
            sunset_local = lubridate::as_datetime(sun_times$sunset, tz = tz_local)
          )

        x <- x %>%
          dplyr::left_join(
            sun_key %>% dplyr::select("trap_ID", "date_local", "sunrise_local", "sunset_local"),
            by = c("trap_ID", "date_local")
          )
      }
    }

    if (!"sunrise_local" %in% names(x)) x$sunrise_local <- as.POSIXct(NA)
    if (!"sunset_local" %in% names(x)) x$sunset_local <- as.POSIXct(NA)

    # Express relative-to-sun times on a 0..24 scale for cyclic splines.
    # Using modulo keeps night-time hours well-defined.
    since <- as.numeric(difftime(x$date_hour_local, x$sunrise_local, units = "hours"))
    until <- as.numeric(difftime(x$sunset_local, x$date_hour_local, units = "hours"))

    x <- x %>%
      dplyr::mutate(
        hrs_since_sunrise = dplyr::if_else(is.na(.data$sunrise_local), NA_real_, since %% 24),
        hrs_until_sunset = dplyr::if_else(is.na(.data$sunset_local), NA_real_, until %% 24)
      )
  }

  # Night indicator: 1 if time is after sunset or before sunrise (local time).
  # Uses same-day sunrise/sunset; early-morning hours are correctly classified
  # as night because date_hour_local < sunrise_local.
  if (!"night" %in% names(x)) {
    x <- x %>%
      dplyr::mutate(
        night = dplyr::case_when(
          is.na(.data$sunrise_local) | is.na(.data$sunset_local) ~ NA_integer_,
          .data$date_hour_local < .data$sunrise_local ~ 1L,
          .data$date_hour_local > .data$sunset_local ~ 1L,
          TRUE ~ 0L
        )
      )
  }

  # Add 14-day mean temperature based on ERA5 hourly temperature.
  # We compute a rolling mean over the *preceding* 14 days (336 hours).
  # This is computed on a complete hourly time grid to be robust to gaps.
  if (!"meanTM14" %in% names(x) && all(c("date_hour_utc", "temp_2m_c") %in% names(x))) {
    if (!requireNamespace("RcppRoll", quietly = TRUE)) {
      stop("Package 'RcppRoll' is required to compute 14-day hourly rolling means.")
    }

    era5_key <- x %>%
      dplyr::distinct(.data$date_hour_utc, .data$temp_2m_c) %>%
      dplyr::filter(!is.na(.data$date_hour_utc)) %>%
      dplyr::arrange(.data$date_hour_utc)

    if (nrow(era5_key) >= 2) {
      t_min <- min(era5_key$date_hour_utc)
      t_max <- max(era5_key$date_hour_utc)

      full_hours <- tibble::tibble(
        date_hour_utc = seq(from = t_min, to = t_max, by = "1 hour")
      ) %>%
        dplyr::left_join(era5_key, by = "date_hour_utc")

      window_hours <- 24L * 14L
      min_nonmissing <- ceiling(0.8 * window_hours)

      temp_prev <- dplyr::lag(full_hours$temp_2m_c, 1)

      n_ok <- RcppRoll::roll_sumr(!is.na(temp_prev), n = window_hours, fill = NA_real_)
      mean_tm14 <- RcppRoll::roll_meanr(temp_prev, n = window_hours, fill = NA_real_, na.rm = TRUE)
      mean_tm14 <- dplyr::if_else(is.na(n_ok) | n_ok < min_nonmissing, NA_real_, mean_tm14)

      full_hours$meanTM14 <- mean_tm14

      x <- x %>%
        dplyr::left_join(
          full_hours %>% dplyr::select("date_hour_utc", "meanTM14"),
          by = "date_hour_utc"
        )
    }
  }

  # Add a lagged multiday temperature covariate: 14-day mean ending 7 days ago.
  # This corresponds to a 14-day window shifted back by 7 days relative to the observation.
  if (!"meanTM14_lag7d" %in% names(x) && all(c("date_hour_utc", "meanTM14") %in% names(x))) {
    tm14_key <- x %>%
      dplyr::distinct(.data$date_hour_utc, .data$meanTM14) %>%
      dplyr::filter(!is.na(.data$date_hour_utc)) %>%
      dplyr::arrange(.data$date_hour_utc)

    if (nrow(tm14_key) >= 2) {
      t_min <- min(tm14_key$date_hour_utc)
      t_max <- max(tm14_key$date_hour_utc)

      full_hours <- tibble::tibble(
        date_hour_utc = seq(from = t_min, to = t_max, by = "1 hour")
      ) %>%
        dplyr::left_join(tm14_key, by = "date_hour_utc")

      full_hours$meanTM14_lag7d <- dplyr::lag(full_hours$meanTM14, 24L * 7L)

      x <- x %>%
        dplyr::left_join(
          full_hours %>% dplyr::select("date_hour_utc", "meanTM14_lag7d"),
          by = "date_hour_utc"
        )
    }
  }

  # Drop trap-hours with neither (a) any trap activity nor (b) any mosquitoes.
  # This is meant to exclude periods where the trap is plausibly offline.
  x <- x %>%
    dplyr::filter(!(.data$test_pulse == 0 & .data$total_mosquito == 0))

  if (require_complete_era5) {
    needed <- intersect(c("t2m", "d2m", "u10", "v10", "sp", "tp"), names(x))
    if (length(needed)) {
      x <- x %>% tidyr::drop_na(dplyr::all_of(needed))
    }
  }

  # Ensure count response is integer-ish.
  x[[outcome]] <- as.integer(x[[outcome]])
  x
}

#' Prepare daily smart trap data, filter for pulses > 0, and add seasonality info
#' @param smart_trap_data data frame of smart trap observations
#' @param start_date reference date for nday calculation
#' @return processed data frame with season info
make_sts_daily_D = function(smart_trap_data, start_date){
  
  sts_daily_D = smart_trap_data %>% mutate(nday = make_nday(date, start_date), trap_year = paste0(trap_ID, year), RH_cat = case_when(minHRM<40~"low", minHRM>90~"high", (minHRM >= 40 & minHRM<=90)~"medium")) %>% dplyr::select(count, pulses, date, nday, sea_days, hours_of_sunlight, maxHRX, maxTX, maxPPT24H, minTN, minHRM, meanTM, minTM, maxTM, meanHRM, meanHRM7, meanHRM14, meanHRM30, meanHRM21, meanTM7, meanTM14, meanTM30, meanTM21, PPT_7d, PPT_30d, PPT_7d_8daysago, RH_cat, mean_14d_st_count, mean_14d_st_count_last_week, trap_ID, trap_year, year) %>% drop_na() %>%
filter(date <= as_date("2025-12-31"))
  
  season_start = sts_daily_D %>% mutate(cot = count>2) %>% filter(cot) %>% pull(sea_days) %>% min()
  season_end = sts_daily_D %>% mutate(cot = count>2) %>% filter(cot) %>% pull(sea_days) %>% max()
  
  
  sts_daily_D = sts_daily_D %>% mutate(in_season = (sea_days >= season_start & sea_days <= season_end)) %>% filter(pulses >0)
  
  
  
  return(sts_daily_D)
  
}


# bg trap data ####

#' Join BG trap data with private green areas and the hexagon lattice, calculate proximity metrics
#' @param bg_trap_data data frame of BG trap observations
#' @param private_green sf object of private green areas
#' @param car_grid sf object of the lattice of 400 m hexagons on which the Mosquito Alert model has its spatial effect
#' @return processed sf object with proximity columns
make_bg_st = function(bg_trap_data, private_green, car_grid){
  
  
  bg_st = bg_trap_data %>% filter(year(date) <= 2025) %>% st_join(private_green %>% dplyr::select(id_ndvi) %>% st_transform(st_crs(bg_trap_data))) %>% mutate(private_green = !is.na(id_ndvi)) %>% dplyr::select(-id_ndvi) %>% st_join(car_grid)
  
  nearest_private_green_indexes = bg_st %>% st_nearest_feature(private_green %>% st_transform(st_crs(bg_st)))
  
  dist_nearest_private_green = bg_st %>% st_distance(private_green[nearest_private_green_indexes,]%>% st_transform(st_crs(bg_st)), by_element = TRUE)
  
  
  bg_st = bg_st %>% mutate(dist_nearest_private_green = as.numeric(dist_nearest_private_green), dist_nearest_private_green_neg_exp = -exp(dist_nearest_private_green), ddf_proximity = ddf(dist_nearest_private_green))
  
  
  bg_st = bg_st %>% rowid_to_column("id")
  
  return(bg_st)
  
}

#' Add drain buffer zone info to BG trap data
#' @param bg_st processed BG trap data
#' @param drains_yearly_water_buff200 200m drain buffer polygons
#' @param drains_yearly_water_buff500 500m drain buffer polygons
#' @return data frame with drain zone columns
make_bg = function(bg_st, drains_yearly_water_buff200, drains_yearly_water_buff500){
  
  bg_st_drain_buffers = bind_rows(lapply(unique(bg_st$year), function(this_year){
    this_bg = bg_st %>% filter(year == this_year) 
    these_activity_ids = this_bg %>% st_filter(drains_yearly_water_buff200 %>% filter(year==this_year & aedes_activity_drain_200m)) %>% pull(id) %>% unique()
    these_no_activity_ids = this_bg %>% st_filter(drains_yearly_water_buff200 %>% filter(year==this_year & !aedes_activity_drain_200m)) %>% pull(id) %>% unique()
    these_water200_ids = this_bg %>% st_filter(drains_yearly_water_buff200 %>% filter(year==this_year)) %>% pull(id) %>% unique()
    these_water500_ids = this_bg %>% st_filter(drains_yearly_water_buff500 %>% filter(year==this_year)) %>% pull(id) %>% unique()
    this_bg %>% mutate(aedes_drain_zone = case_when( id %in% these_activity_ids~"yes", (!id %in% these_activity_ids & id %in% these_no_activity_ids)~"no", .default = "unknown"), water_drain_zone200 = id %in% these_water200_ids, water_drain_zone500 = id %in% these_water500_ids)
  }))
  
  bg = bg_st_drain_buffers %>% st_drop_geometry()
  
  return(bg)
  
}

# mosquito alert data ####

#' Download raw Mosquito Alert reports from Zenodo via mosquitoR
#'
#' Downloads the most recent Mosquito Alert report dataset from Zenodo using
#' `mosquitoR::get_malert_data()` and stores it as an RDS file.
#'
#' This helper is intended for targets pipelines where you want a lightweight,
#' reproducible on-disk cache of the raw reports, including the `creation_time`
#' field needed for aligning with hourly weather.
#'
#' @param outfile Path to write the downloaded dataset (`.Rds`).
#' @param doi Zenodo DOI to use. Default is the "latest" DOI used by mosquitoR:
#'   `"10.5281/zenodo.597466"`.
#' @param refresh_days Integer; if the existing file is newer than this many
#'   days, it will be reused. This is meant to avoid repeated downloads.
#' @param quiet Logical; if `TRUE`, suppresses some messages.
#'
#' @return The `outfile` path (invisibly), suitable for `targets` with
#'   `format = "file"`.
#'
#' @examples
#' \dontrun{
#'   f <- download_malert_reports_zenodo("data/proc/malert_reports_zenodo.Rds")
#'   reports <- readRDS(f)
#' }
#'
#' @export
download_malert_reports_zenodo <- function(
    outfile,
    doi = "10.5281/zenodo.597466",
    refresh_days = 7L,
    quiet = TRUE
) {
  stopifnot(is.character(outfile), length(outfile) == 1)
  refresh_days <- as.integer(refresh_days)
  if (!is.finite(refresh_days) || refresh_days < 0) {
    stop("refresh_days must be a non-negative integer")
  }

  dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)

  if (file.exists(outfile) && refresh_days > 0) {
    age_days <- as.numeric(difftime(Sys.time(), file.info(outfile)$mtime, units = "days"))
    if (is.finite(age_days) && age_days < refresh_days) {
      return(invisible(outfile))
    }
  }

  if (!requireNamespace("mosquitoR", quietly = TRUE)) {
    stop("Package 'mosquitoR' is required to download Mosquito Alert data.")
  }

  if (!isTRUE(quiet)) {
    message("Downloading Mosquito Alert reports from Zenodo (doi=", doi, ")")
  }

  x <- mosquitoR::get_malert_data(source = "zenodo", doi = doi)

  # Keep creation_time as delivered (character); downstream code can parse it.
  readr::write_rds(x, outfile)
  invisible(outfile)
}

#' Read a UA status layer directly from a raw zip package (fgb/gpkg)
#'
#' Extracts the zip (if needed), scans vector layers, and returns a harmonized
#' `sf` with `code_2018` and optional class labels.
#'
#' @param zip_file Path to downloaded Urban Atlas zip file.
#' @param reference_year 2018 or 2021.
#' @param extract_dir Optional extraction directory. Defaults to sibling `unzipped/`.
#' @return sf object in EPSG:3035 with `code_2018` and `class_name` columns.
read_urban_atlas_status_from_raw_zip <- function(zip_file,
                                                 reference_year,
                                                 extract_dir = NULL) {
  stopifnot(file.exists(zip_file))
  stopifnot(reference_year %in% c(2018L, 2021L, 2018, 2021))

  reference_year <- as.integer(reference_year)
  if (is.null(extract_dir)) {
    extract_dir <- file.path(dirname(zip_file), "unzipped")
  }
  dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

  vec_files <- list.files(extract_dir, pattern = "\\.(fgb|gpkg)$", full.names = TRUE, recursive = TRUE)
  if (!length(vec_files)) {
    utils::unzip(zip_file, exdir = extract_dir)
    vec_files <- list.files(extract_dir, pattern = "\\.(fgb|gpkg)$", full.names = TRUE, recursive = TRUE)
  }
  if (!length(vec_files)) {
    stop("No .fgb or .gpkg files found after extracting: ", zip_file)
  }

  code_col <- if (reference_year == 2018L) "code_2018" else "code_2021"
  class_col <- if (reference_year == 2018L) "class_2018" else "class_2021"

  for (vf in vec_files) {
    x <- try(sf::st_read(vf, quiet = TRUE), silent = TRUE)
    if (inherits(x, "try-error") || is.null(x) || !inherits(x, "sf")) {
      next
    }
    if (!(code_col %in% names(x))) {
      next
    }

    keep_cols <- c(code_col, "geometry")
    if (class_col %in% names(x)) keep_cols <- c(code_col, class_col, "geometry")

    out <- x[, keep_cols, drop = FALSE]
    names(out)[names(out) == code_col] <- "code_2018"
    if (class_col %in% names(out)) {
      names(out)[names(out) == class_col] <- "class_name"
    } else {
      out$class_name <- NA_character_
    }

    out <- out %>%
      dplyr::mutate(code_2018 = as.character(.data$code_2018)) %>%
      dplyr::filter(!is.na(.data$code_2018), !(.data$code_2018 %in% c("91000", "92000")))

    if (is.na(sf::st_crs(out))) sf::st_crs(out) <- 3035
    return(sf::st_transform(out, 3035))
  }

  stop(
    "Could not find a usable Urban Atlas status layer with column '", code_col,
    "' in extracted files from: ", zip_file,
    ". The package appears to contain a different product (e.g., STL/UM)."
  )
}

#' Assign UA class code to points using a date cutoff between UA2018 and UA2021
#' @param points_sf sf points object
#' @param date_col Name of date column in `points_sf`
#' @param ua_2018 Urban Atlas 2018 status polygons (must contain code_2018)
#' @param ua_2021 Urban Atlas 2021 status polygons (must contain code_2018)
#' @param cutoff_date Date threshold; <= cutoff uses 2018, > cutoff uses 2021
#' @return points_sf with `code_2018` assigned via polygon intersection
assign_urban_atlas_code_by_date <- function(points_sf,
                                            date_col = "date",
                                            ua_2018,
                                            ua_2021,
                                            cutoff_date = as.Date("2019-07-01")) {
  stopifnot(inherits(points_sf, "sf"))
  stopifnot(date_col %in% names(points_sf))
  stopifnot(inherits(ua_2018, "sf"), "code_2018" %in% names(ua_2018))
  stopifnot(inherits(ua_2021, "sf"), "code_2018" %in% names(ua_2021))

  d <- lubridate::as_date(points_sf[[date_col]])
  use_2018 <- is.na(d) | d <= as.Date(cutoff_date)

  ua18 <- sf::st_transform(ua_2018, sf::st_crs(points_sf)) %>% dplyr::select(.data$code_2018)
  ua21 <- sf::st_transform(ua_2021, sf::st_crs(points_sf)) %>% dplyr::select(.data$code_2018)

  points_sf$..row_id <- seq_len(nrow(points_sf))

  p18 <- points_sf[use_2018, , drop = FALSE]
  p21 <- points_sf[!use_2018, , drop = FALSE]

  if (nrow(p18)) p18 <- sf::st_join(p18, ua18, join = sf::st_intersects, left = TRUE)
  if (nrow(p21)) p21 <- sf::st_join(p21, ua21, join = sf::st_intersects, left = TRUE)

  out <- dplyr::bind_rows(p18, p21)
  out <- out[order(out$..row_id), , drop = FALSE]
  out$..row_id <- NULL

  # Harmonize the UA2021 green-urban-areas subdivision back to the UA2018
  # parent class: the 2021 edition splits 14100 into 14110 (public access) and
  # 14130 (unknown access) as a nomenclature refinement, not a land change.
  # Without this recode, the land-cover random intercept splits urban green
  # areas into two era-defined levels (pre/post cutoff), and the dateless
  # prediction lattices (2018-edition codes) only ever use the level estimated
  # from the small pre-cutoff sample.
  out$code_2018 <- as.character(out$code_2018)
  out$code_2018[out$code_2018 %in% c("14110", "14130")] <- "14100"
  out
}

#' Build land-cover code lookup table from UA status layers
#' @param urban_atlas_2018 Urban Atlas 2018 status sf with `code_2018` and optional `class_name`
#' @param urban_atlas_2021 Urban Atlas 2021 status sf with `code_2018` and optional `class_name`
#' @return tibble with columns `Code` and `Name`
make_landcover_codes_from_ua <- function(urban_atlas_2018, urban_atlas_2021 = NULL) {
  stopifnot(inherits(urban_atlas_2018, "sf"), "code_2018" %in% names(urban_atlas_2018))

  x18 <- urban_atlas_2018 %>%
    sf::st_drop_geometry() %>%
    dplyr::transmute(
      Code = as.character(.data$code_2018),
      Name = if ("class_name" %in% names(.)) as.character(.data$class_name) else NA_character_
    )

  x <- x18
  if (!is.null(urban_atlas_2021) && inherits(urban_atlas_2021, "sf") && "code_2018" %in% names(urban_atlas_2021)) {
    x21 <- urban_atlas_2021 %>%
      sf::st_drop_geometry() %>%
      dplyr::transmute(
        Code = as.character(.data$code_2018),
        Name = if ("class_name" %in% names(.)) as.character(.data$class_name) else NA_character_
      )
    x <- dplyr::bind_rows(x18, x21)
  }

  x %>%
    dplyr::filter(!is.na(.data$Code), .data$Code != "") %>%
    dplyr::group_by(.data$Code) %>%
    dplyr::summarise(
      Name = {
        nz <- stats::na.omit(.data$Name)
        if (length(nz)) as.character(nz[[1]]) else NA_character_
      },
      .groups = "drop"
    )
}

#' Build the Barcelona presences and pseudoabsences of the Mosquito Alert model from Zenodo reports
#'
#' Constructs the `mosquito_alert_data` table directly from the Zenodo reports
#' downloaded via {mosquitoR}:
#' - Uses `movelab_annotation.tiger_certainty_category` from Zenodo as the
#'   reliability filter (user-level reliability is not available in the Zenodo
#'   extract).
#' - Uses the 20m lattice `prediction_points_20m` as a dense covariate lookup
#'   (nearest-neighbour) to assign neighbourhood and socio-economic covariates.
#'
#' @param malert_reports_zenodo Tibble from `mosquitoR::get_malert_data(source = "zenodo")`.
#' @param prediction_points_20m 20m lattice (`sf`) with Barcelona covariates.
#' @param urban_atlas_2018 Urban Atlas 2018 status polygons (`sf`) with `code_2018`.
#' @param urban_atlas_2021 Urban Atlas 2021 status polygons (`sf`) with `code_2018` (renamed from `code_2021`).
#' @param bcn_cells Character vector of Barcelona sampling cell IDs (0.025°).
#' @param bcn_perimeter Optional `sf` polygon/multipolygon used to spatially filter presences and pseudoabsence sampling points.
#' @param trs_daily Sampling effort daily table with `TigacellID`, `date`, `SE`, `SE_expected`.
#' @param private_green `sf` polygons of private green areas.
#' @param drains_yearly_all `sf` points with yearly drain activity (`year`, `aedes_activity`, `water`).
#' @param drains_yearly_water_buff200 `sf` yearly 200m buffers with `aedes_activity_drain_200m`.
#' @param drains_yearly_water_buff500 `sf` yearly 500m buffers.
#' @param car_grid `sf` grid polygons with `grid_ID`.
#' @param asdm_main `brmsfit` used to predict `asdm_sampling_effort`.
#' @param start_date,end_date Date bounds to include.
#' @param cell_mask Sampling-cell resolution in degrees.
#' @param tiger_certainty_min Minimum value of `movelab_annotation.tiger_certainty_category` to treat as reliable.
#' @param sampling_factor Pseudoabsence multiplier relative to number of presences.
#' @param seed Random seed for pseudoabsence sampling.
#' @param ndraws_asdm Posterior draws to use for `asdm_sampling_effort` prediction.
#' @param landcover_cutoff_date Date threshold for assigning UA status:
#'   dates <= cutoff use `urban_atlas_2018`, dates > cutoff use `urban_atlas_2021`.
#' @param effort_floor_quantile `NULL` (the default), or a quantile of the positive spatial
#'   sampling weights to which every lower weight is raised (a sensitivity variant, explained
#'   where it is applied below).
#'
#' @return A data.frame (no geometry) suitable for downstream `make_D_mod_df()`.
#'
#' @export
make_mosquito_alert_data_from_zenodo_bcn <- function(
    malert_reports_zenodo,
    prediction_points_20m,
  urban_atlas_2018,
  urban_atlas_2021,
    bcn_cells,
  bcn_perimeter = NULL,
    trs_daily,
    private_green,
    drains_yearly_all,
    drains_yearly_water_buff200,
    drains_yearly_water_buff500,
    car_grid,
    asdm_main,
    start_date = as.Date("2018-01-01"),
    end_date = as.Date("2025-12-31"),
    cell_mask = 0.025,
    tiger_certainty_min = 1,
    sampling_factor = 10,
    seed = 20231205L,
    ndraws_asdm = 200L,
    landcover_cutoff_date = as.Date("2019-07-01"),
    effort_floor_quantile = NULL
) {
  stopifnot(!is.null(malert_reports_zenodo))
  stopifnot(!is.null(prediction_points_20m) && inherits(prediction_points_20m, "sf"))
  stopifnot(!is.null(urban_atlas_2018) && inherits(urban_atlas_2018, "sf"))
  stopifnot(!is.null(urban_atlas_2021) && inherits(urban_atlas_2021, "sf"))
  stopifnot(!is.null(bcn_cells))
  stopifnot(is.null(bcn_perimeter) || inherits(bcn_perimeter, "sf"))
  stopifnot(!is.null(trs_daily))
  stopifnot(!is.null(private_green) && inherits(private_green, "sf"))
  stopifnot(!is.null(drains_yearly_all) && inherits(drains_yearly_all, "sf"))
  stopifnot(!is.null(drains_yearly_water_buff200) && inherits(drains_yearly_water_buff200, "sf"))
  stopifnot(!is.null(drains_yearly_water_buff500) && inherits(drains_yearly_water_buff500, "sf"))
  stopifnot(!is.null(car_grid) && inherits(car_grid, "sf"))

  tiger_certainty_min <- as.numeric(tiger_certainty_min)
  sampling_factor <- as.integer(sampling_factor)
  ndraws_asdm <- as.integer(ndraws_asdm)

  # --- Presences from Zenodo
  x <- malert_reports_zenodo %>%
    dplyr::filter(.data$type == "adult")

  # Parse creation_time robustly (Zenodo delivers ISO-8601 strings).
  x <- x %>%
    dplyr::mutate(
      creation_time_str = sub("([+-]\\d\\d):(\\d\\d)$", "\\1\\2", .data$creation_time),
      creation_time_utc = suppressWarnings(as.POSIXct(.data$creation_time_str, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OSZ")),
      creation_time_utc = dplyr::coalesce(
        .data$creation_time_utc,
        suppressWarnings(as.POSIXct(.data$creation_time_str, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OS%z"))
      ),
      creation_time_utc = dplyr::coalesce(
        .data$creation_time_utc,
        suppressWarnings(as.POSIXct(.data$creation_time_str, tz = "UTC", format = "%Y-%m-%d %H:%M:%OS"))
      ),
      creation_time_local = lubridate::with_tz(.data$creation_time_utc, tzone = "Europe/Madrid"),
      date = lubridate::as_date(.data$creation_time_local),
      year = lubridate::year(.data$date),
      sea_days = lubridate::yday(.data$date)
    ) %>%
    dplyr::filter(.data$date >= as.Date(start_date), .data$date <= as.Date(end_date))

  # Reliability filter (no user history available in Zenodo extract).
  if (!"movelab_annotation.tiger_certainty_category" %in% names(x)) {
    stop("Zenodo dataset is missing movelab_annotation.tiger_certainty_category")
  }
  x <- x %>%
    dplyr::mutate(tiger_certainty = suppressWarnings(as.numeric(.data$`movelab_annotation.tiger_certainty_category`))) %>%
    dplyr::filter(!is.na(.data$tiger_certainty), .data$tiger_certainty >= tiger_certainty_min)

  x <- x %>%
    dplyr::mutate(
      TigacellID = mosquitoR::make_samplingcell_ids(.data$lon, .data$lat, cell_mask)
    ) %>%
    dplyr::filter(.data$TigacellID %in% bcn_cells)

  # Convert to sf for spatial operations.
  pts_crs <- sf::st_crs(prediction_points_20m)
  pres_sf <- sf::st_as_sf(x, coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>%
    sf::st_transform(pts_crs)

  # Explicit spatial filter: keep only points within the Barcelona perimeter.
  if (!is.null(bcn_perimeter)) {
    bcn_perim_pts_crs <- sf::st_transform(bcn_perimeter, pts_crs)
    pres_sf <- sf::st_filter(pres_sf, bcn_perim_pts_crs)
  }

  # Assign land-cover class by polygon containment using year-aware UA status layers.
  pres_sf <- assign_urban_atlas_code_by_date(
    points_sf = pres_sf,
    date_col = "date",
    ua_2018 = urban_atlas_2018,
    ua_2021 = urban_atlas_2021,
    cutoff_date = landcover_cutoff_date
  )

  # Assign neighborhood + socio-economic covariates via nearest 20m lattice point.
  idx <- sf::st_nearest_feature(pres_sf, prediction_points_20m)
  cov_cols <- c(
    "pop_density",
    "DISTRICTE",
    "BARRI",
    "SEC_CENS",
    "GRANBARRI",
    "census_section",
    "average_income_per_person",
    "average_income_per_household",
    "mediana_de_la_renta_por_unidad_de_consumo",
    "renta_bruta_media_por_persona",
    "renta_bruta_media_por_hogar",
    "average_age_of_the_population",
    "percentage_of_the_population_under_the_age_of_18",
    "percentage_of_the_population_over_the_age_of_65",
    "tamano_medio_del_hogar",
    "porcentaje_de_hogares_unipersonales",
    "indice_de_gini",
    "distribucion_de_la_renta_p80_p20"
  )
  cov_cols <- cov_cols[cov_cols %in% names(prediction_points_20m)]
  pres_cov <- prediction_points_20m[idx, cov_cols, drop = FALSE] %>%
    sf::st_drop_geometry()
  pres_sf <- dplyr::bind_cols(pres_sf, pres_cov)

  # Join car grid.
  pres_sf <- sf::st_join(pres_sf, car_grid %>% dplyr::select(dplyr::any_of(c("grid_ID"))), left = TRUE)

  # Join sampling effort by date-cell.
  trs_join <- trs_daily %>%
    dplyr::rename(
      SE_expected_trs = SE_expected,
      SE_trs = SE
    )

  pres_df <- pres_sf %>%
    sf::st_drop_geometry() %>%
    dplyr::left_join(trs_join, by = c("TigacellID", "date"))

  pres_df <- pres_df %>%
    dplyr::mutate(
      presence = TRUE,
      SE_expected = dplyr::coalesce(.data$SE_expected_trs, 0),
      SE = dplyr::coalesce(.data$SE_trs, 0)
    ) %>%
    dplyr::select(-dplyr::any_of(c("SE_expected_trs", "SE_trs")))

  # --- Pseudoabsences (sample dates from effort distribution; sample space from ASDM predicted effort)
  set.seed(seed)
  trs_bcn <- trs_daily %>%
    dplyr::filter(.data$TigacellID %in% bcn_cells, .data$date >= as.Date(start_date), .data$date <= as.Date(end_date))

  trs_yearly <- trs_bcn %>%
    dplyr::mutate(year = lubridate::year(.data$date)) %>%
    dplyr::group_by(.data$year) %>%
    dplyr::summarise(SE_expected_year = sum(.data$SE_expected, na.rm = TRUE), .groups = "drop")

  n_absences <- sampling_factor * nrow(pres_df)

  years_sampled <- sample(
    trs_yearly$year,
    size = n_absences,
    replace = TRUE,
    prob = trs_yearly$SE_expected_year
  )
  n_absences_per_year <- tibble::tibble(year = years_sampled) %>%
    dplyr::count(.data$year, name = "n")

  # Spatial frame for pseudoabsences: the 20m lattice.
  pred_frame <- prediction_points_20m
  if (!is.null(bcn_perimeter)) {
    pred_frame <- sf::st_filter(pred_frame, sf::st_transform(bcn_perimeter, pts_crs))
  }

  # Predict year-specific ASDM sampling effort on the pseudoabsence lattice so
  # spatial pseudoabsence density follows expected reporting effort rather than
  # a uniform draw over the city.
  pred_frame_asdm_base <- pred_frame %>%
    dplyr::rename(
      p_singlehh = porcentaje_de_hogares_unipersonales,
      mean_age = average_age_of_the_population,
      mean_rent_consumption_unit = mediana_de_la_renta_por_unidad_de_consumo,
      popd = pop_density
    ) %>%
    dplyr::mutate(
      id_item = "X",
      TigacellID = mosquitoR::make_samplingcell_ids(.data$lon, .data$lat, cell_mask)
    ) %>%
    dplyr::select(-dplyr::any_of("SE"))

  # SE_expected must be the annual sum of daily expected effort, because that is
  # the scale the sampling-effort model was trained on (make_asdm_training_data_local()
  # in R/asdm_local_functions.R aggregates with sum() per TigacellID x year).
  # A mean, the same quantity divided by the number of observed days, would sit
  # far below the training range: the effort term would then barely move the
  # logit, and pseudoabsences would be placed by the socio-economic terms alone.
  # Effort enters the Mosquito Alert model only through where pseudoabsences
  # land, so that would remove the model's correction for uneven
  # citizen-science reporting effort.
  #
  # SE stays a mean: it is not a covariate of the sampling-effort model;
  # make_D_mod_df_M10_base() uses it as a per-day rate
  # (asdm_sampling_effort = SE * asdm_sampling_effort).
  malert_se_yearly <- trs_bcn %>%
    dplyr::mutate(year = lubridate::year(.data$date)) %>%
    dplyr::group_by(.data$TigacellID, .data$year) %>%
    dplyr::summarise(
      SE_expected = sum(.data$SE_expected, na.rm = TRUE),
      SE = mean(.data$SE, na.rm = TRUE),
      .groups = "drop"
    )

  years_needed <- sort(unique(n_absences_per_year$year))
  pred_frame_weighted_by_year <- stats::setNames(vector("list", length(years_needed)), years_needed)

  for (this_year in years_needed) {
    this_year_pred_frame <- pred_frame_asdm_base %>%
      dplyr::mutate(year = this_year) %>%
      dplyr::left_join(malert_se_yearly, by = c("TigacellID", "year"))

    this_year_pred_frame$SE[which(is.na(this_year_pred_frame$SE))] <- 0
    this_year_pred_frame$SE_expected[which(is.na(this_year_pred_frame$SE_expected))] <- 0

    # Scale guard: predicting from asdm_main with SE_expected on a different
    # scale than it was trained on fails silently -- the prediction simply stops
    # responding to effort. Compare against the fitted model's own training
    # column once, and warn if the two are not in the same range.
    if (identical(this_year, years_needed[[1]])) {
      .train_se <- tryCatch(as.numeric(asdm_main$data$SE_expected), error = function(e) NULL)
      if (length(.train_se)) {
        .rt <- stats::median(.train_se[is.finite(.train_se) & .train_se > 0], na.rm = TRUE)
        .rp <- stats::median(this_year_pred_frame$SE_expected[this_year_pred_frame$SE_expected > 0], na.rm = TRUE)
        if (is.finite(.rt) && is.finite(.rp) && (.rp / .rt > 10 || .rp / .rt < 0.1)) {
          warning(sprintf(paste0(
            "ASDM effort scale mismatch: prediction-frame SE_expected median %.4g vs ",
            "asdm_main training median %.4g (ratio %.3g). The ASDM effort term is ",
            "probably inert, so pseudoabsences are NOT being placed by reporting ",
            "effort. Check the aggregation in malert_se_yearly (must match ",
            "make_asdm_training_data_local: sum per TigacellID x year)."),
            .rp, .rt, .rp / .rt), call. = FALSE)
        }
      }
    }

    this_asdm_pred <- apply(
      brms::posterior_epred(
        asdm_main,
        newdata = this_year_pred_frame,
        allow_new_levels = TRUE,
        re_formula = NA,
        ndraws = ndraws_asdm
      ),
      2,
      mean
    )

    this_year_pred_frame$asdm_sampling_effort <- this_asdm_pred
    this_year_pred_frame$asdm_sampling_effort[is.na(this_year_pred_frame$asdm_sampling_effort)] <- 0

    pred_frame_weighted_by_year[[as.character(this_year)]] <- this_year_pred_frame
  }

  pa_list <- lapply(n_absences_per_year$year, function(this_year) {
    this_n <- n_absences_per_year %>% dplyr::filter(.data$year == this_year) %>% dplyr::pull(.data$n)
    these_trs <- trs_bcn %>% dplyr::filter(lubridate::year(.data$date) == this_year)

    if (!nrow(these_trs) || this_n == 0) return(NULL)

    pred_frame_this_year <- pred_frame_weighted_by_year[[as.character(this_year)]]
    if (is.null(pred_frame_this_year) || !nrow(pred_frame_this_year)) return(NULL)

    spatial_weights <- pred_frame_this_year$asdm_sampling_effort
    # Sensitivity variant (effort_floor_quantile non-NULL): raise every point's
    # spatial sampling weight to at least the given quantile of the positive
    # weights, i.e. pretend nobody-looks-here places were watched at least as
    # much as a typical place. Pseudoabsences then land in low-effort cells at
    # the typical rate, so a cell that stays credibly elevated under the floor
    # is robust to effort being underestimated there by up to that factor;
    # a cell that loses credibility is "effort-fragile". Within the model,
    # low effort + few reports is indistinguishable from underestimated effort,
    # so this bound is the only handle on that non-identifiability.
    if (!is.null(effort_floor_quantile) && length(spatial_weights)) {
      pos <- spatial_weights[is.finite(spatial_weights) & spatial_weights > 0]
      if (length(pos)) {
        floor_w <- stats::quantile(pos, effort_floor_quantile, names = FALSE)
        spatial_weights[!is.finite(spatial_weights)] <- 0
        spatial_weights <- pmax(spatial_weights, floor_w)
      }
    }
    if (!length(spatial_weights) || !any(is.finite(spatial_weights) & spatial_weights > 0)) {
      spatial_weights <- NULL
    }

    this_n <- min(this_n, nrow(pred_frame_this_year))
    this_sample <- dplyr::slice_sample(
      pred_frame_this_year,
      n = this_n,
      replace = FALSE,
      weight_by = spatial_weights
    )

    these_dates <- dplyr::slice_sample(
      these_trs,
      n = this_n,
      replace = TRUE,
      weight_by = .data$SE_expected
    )

    this_sample <- this_sample %>%
      dplyr::mutate(
        date = these_dates$date,
        year = lubridate::year(.data$date),
        sea_days = lubridate::yday(.data$date),
        presence = FALSE,
        lon = .data$lon,
        lat = .data$lat,
        TigacellID = mosquitoR::make_samplingcell_ids(.data$lon, .data$lat, cell_mask)
      )

    this_sample
  })

  pa_sf <- dplyr::bind_rows(pa_list)
  if (is.null(pa_sf) || !nrow(pa_sf)) {
    stop("Failed to generate pseudoabsences; check trs_daily coverage and date bounds.")
  }

  # For pseudoabsences, reassign land-cover by polygon containment.
  pa_sf <- pa_sf %>% dplyr::select(-dplyr::any_of("code_2018"))

  # Join buffers + drains + effort for pseudoabsences.
  pa_sf <- pa_sf %>%
    sf::st_as_sf() %>%
    sf::st_transform(pts_crs) %>%
    assign_urban_atlas_code_by_date(
      date_col = "date",
      ua_2018 = urban_atlas_2018,
      ua_2021 = urban_atlas_2021,
      cutoff_date = landcover_cutoff_date
    ) %>%
    sf::st_join(car_grid %>% dplyr::select(dplyr::any_of(c("grid_ID"))), left = TRUE)

  pa_df <- pa_sf %>%
    sf::st_drop_geometry() %>%
    dplyr::left_join(trs_join, by = c("TigacellID", "date")) %>%
    dplyr::mutate(
      SE_expected = dplyr::coalesce(.data$SE_expected_trs, 0),
      SE = dplyr::coalesce(.data$SE_trs, 0)
    ) %>%
    dplyr::select(-dplyr::any_of(c("SE_expected_trs", "SE_trs")))

  # Combine, then compute spatial proximity covariates that depend on geometry.
  # Recreate geometry for both presences and pseudoabsences.
  comb <- dplyr::bind_rows(
    pres_df %>% dplyr::mutate(lon = .data$lon, lat = .data$lat),
    pa_df
  )

  comb_sf <- sf::st_as_sf(comb, coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>%
    sf::st_transform(pts_crs)

  # Private green distance.
  pg <- sf::st_transform(private_green, pts_crs)
  pg_idx <- sf::st_nearest_feature(comb_sf, pg)
  d_pg <- sf::st_distance(comb_sf, pg[pg_idx, ], by_element = TRUE)
  comb_sf <- comb_sf %>%
    dplyr::mutate(
      private_green = !is.na(pg_idx),
      dist_nearest_private_green = as.numeric(d_pg),
      dist_nearest_private_green_neg_exp = -exp(as.numeric(d_pg)),
      ddf_proximity = ddf(as.numeric(d_pg))
    )

  # Drain distances (year-specific).
  years <- sort(unique(comb_sf$year))
  comb_sf$dist_nearest_water_drain <- NA_real_
  comb_sf$dist_nearest_aedes_drain <- NA_real_
  comb_sf$aedes_drain_zone <- NA_character_
  comb_sf$water_drain_zone200 <- NA
  comb_sf$water_drain_zone500 <- NA

  drains <- sf::st_transform(drains_yearly_all, pts_crs)
  buff200 <- sf::st_transform(drains_yearly_water_buff200, pts_crs)
  buff500 <- sf::st_transform(drains_yearly_water_buff500, pts_crs)

  for (yy in years) {
    rows <- which(comb_sf$year == yy)
    if (!length(rows)) next
    pts_y <- comb_sf[rows, ]

    dw <- drains %>% dplyr::filter(.data$year == yy, .data$aedes_activity)
    da <- drains %>% dplyr::filter(.data$year == yy, .data$water)

    if (nrow(dw)) {
      idx_w <- sf::st_nearest_feature(pts_y, dw)
      comb_sf$dist_nearest_water_drain[rows] <- as.numeric(sf::st_distance(pts_y, dw[idx_w, ], by_element = TRUE))
    }
    if (nrow(da)) {
      idx_a <- sf::st_nearest_feature(pts_y, da)
      comb_sf$dist_nearest_aedes_drain[rows] <- as.numeric(sf::st_distance(pts_y, da[idx_a, ], by_element = TRUE))
    }

    b200_y <- buff200 %>% dplyr::filter(.data$year == yy)
    b500_y <- buff500 %>% dplyr::filter(.data$year == yy)

    # aedes_drain_zone: yes/no/unknown using 200m buffers (activity-coded)
    zone_yes <- rep(FALSE, length(rows))
    zone_no <- rep(FALSE, length(rows))
    if (nrow(b200_y) && "aedes_activity_drain_200m" %in% names(b200_y)) {
      yes_polys <- b200_y %>% dplyr::filter(.data$aedes_activity_drain_200m)
      no_polys <- b200_y %>% dplyr::filter(!.data$aedes_activity_drain_200m)
      if (nrow(yes_polys)) zone_yes <- lengths(sf::st_intersects(pts_y, yes_polys)) > 0
      if (nrow(no_polys)) zone_no <- lengths(sf::st_intersects(pts_y, no_polys)) > 0
    }
    comb_sf$aedes_drain_zone[rows] <- dplyr::case_when(
      zone_yes ~ "yes",
      (!zone_yes & zone_no) ~ "no",
      TRUE ~ "unknown"
    )

    comb_sf$water_drain_zone200[rows] <- if (nrow(b200_y)) lengths(sf::st_intersects(pts_y, b200_y)) > 0 else FALSE
    comb_sf$water_drain_zone500[rows] <- if (nrow(b500_y)) lengths(sf::st_intersects(pts_y, b500_y)) > 0 else FALSE
  }

  out <- comb_sf %>%
    sf::st_drop_geometry() %>%
    dplyr::mutate(
      id = dplyr::row_number(),
      barri_date = paste0(.data$BARRI, .data$date),
      id_item = "X",
      # rename to match downstream expectations
      p_singlehh = .data$porcentaje_de_hogares_unipersonales,
      mean_age = .data$average_age_of_the_population,
      mean_rent_consumption_unit = .data$mediana_de_la_renta_por_unidad_de_consumo,
      popd = .data$pop_density
    ) %>%
    dplyr::mutate(
      # asdm_se: a diagnostic column, NA for presences and 1 for pseudoabsences
      asdm_se = dplyr::if_else(.data$presence, NA_real_, 1)
    )

  # Exclude barri-date pairs with zero effort and zero reports.
  barri_dates_0SE <- out %>%
    dplyr::group_by(.data$BARRI, .data$date) %>%
    dplyr::summarise(SE = sum(.data$SE, na.rm = TRUE), reports = sum(.data$presence, na.rm = TRUE), .groups = "drop") %>%
    dplyr::filter(.data$SE == 0 & .data$reports == 0) %>%
    dplyr::mutate(barri_date = paste0(.data$BARRI, .data$date)) %>%
    dplyr::pull(.data$barri_date)

  out <- out %>%
    dplyr::filter(!(.data$barri_date %in% barri_dates_0SE))

  # Predict spatial sampling effort (the sampling-effort model) on the final dataset.
  # This can be slow, hence the limited number of posterior draws (ndraws_asdm).
  ep <- brms::posterior_epred(
    asdm_main,
    newdata = out,
    allow_new_levels = TRUE,
    re_formula = NA,
    ndraws = ndraws_asdm
  )
  out$asdm_sampling_effort <- apply(ep, 2, mean)
  out$asdm_sampling_effort[is.na(out$asdm_sampling_effort)] <- 0

  out
}

#' Write the Zenodo-derived Barcelona MA modeling data to disk
#'
#' @param outfile Path to write an `.Rds`.
#' @inheritParams make_mosquito_alert_data_from_zenodo_bcn
#'
#' @return `outfile` (invisibly), for use with `targets` `format = "file"`.
#'
#' @export
write_mosquito_alert_data_from_zenodo_bcn <- function(
    outfile,
    malert_reports_zenodo,
    prediction_points_20m,
  urban_atlas_2018,
  urban_atlas_2021,
    bcn_cells,
  bcn_perimeter = NULL,
    trs_daily,
    private_green,
    drains_yearly_all,
    drains_yearly_water_buff200,
    drains_yearly_water_buff500,
    car_grid,
    asdm_main,
    start_date = as.Date("2018-01-01"),
    end_date = as.Date("2025-12-31"),
    cell_mask = 0.025,
    tiger_certainty_min = 1,
    sampling_factor = 10,
    seed = 20231205L,
    ndraws_asdm = 200L,
    landcover_cutoff_date = as.Date("2019-07-01"),
    effort_floor_quantile = NULL
) {
  stopifnot(is.character(outfile), length(outfile) == 1)
  dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)

  x <- make_mosquito_alert_data_from_zenodo_bcn(
    malert_reports_zenodo = malert_reports_zenodo,
    prediction_points_20m = prediction_points_20m,
    urban_atlas_2018 = urban_atlas_2018,
    urban_atlas_2021 = urban_atlas_2021,
    bcn_cells = bcn_cells,
    bcn_perimeter = bcn_perimeter,
    trs_daily = trs_daily,
    private_green = private_green,
    drains_yearly_all = drains_yearly_all,
    drains_yearly_water_buff200 = drains_yearly_water_buff200,
    drains_yearly_water_buff500 = drains_yearly_water_buff500,
    car_grid = car_grid,
    asdm_main = asdm_main,
    start_date = start_date,
    end_date = end_date,
    cell_mask = cell_mask,
    tiger_certainty_min = tiger_certainty_min,
    sampling_factor = sampling_factor,
    seed = seed,
    ndraws_asdm = ndraws_asdm,
    landcover_cutoff_date = landcover_cutoff_date,
    effort_floor_quantile = effort_floor_quantile
  )

  readr::write_rds(x, outfile)
  invisible(outfile)
}

#' Summarise mosquito alert data by date
#' @param mosquito_alert_data data frame of mosquito alert observations
#' @return data frame with daily totals
make_MA_daily_total = function(mosquito_alert_data){
  
  mosquito_alert_data %>% group_by(date) %>% summarise(MA_total = sum(presence)) 
  
}

#' Add derived columns to mosquito alert data
#' @param mosquito_alert_data data frame
#' @return data frame with new columns
make_D_mod_df = function(mosquito_alert_data){
  
  mosquito_alert_data %>% mutate(trapping_effort = 7) %>% mutate(code_2018_3d = str_sub(code_2018, 1, 3), code_2018_2d = str_sub(code_2018, 1, 2), code_2018_1d = str_sub(code_2018, 1, 1)) 

}

#' Build the MA modelling data frame without smart-trap covariates
#'
#' This creates the core Mosquito Alert modelling table from `D_mod_df` and adds
#' derived columns (seasonality, offsets, IDs), without any smart-trap covariates.
#'
#' @param D_mod_df processed mosquito alert data
#' @return data frame with derived columns and no smart-trap columns
make_D_mod_df_M10_base <- function(D_mod_df) {

  D_mod_df_M10 <- D_mod_df %>%
    dplyr::select(
      date, grid_ID, presence,
      dist_nearest_water_drain, dist_nearest_aedes_drain, aedes_drain_zone,
      water_drain_zone200, water_drain_zone500,
      dist_nearest_private_green, dist_nearest_private_green_neg_exp,
      ddf_proximity,
      popd, p_singlehh, mean_age, indice_de_gini, mean_rent_consumption_unit,
      SE_expected, id_item, average_income_per_person,
      BARRI, SEC_CENS, year, code_2018, code_2018_2d, code_2018_3d,
      SE, asdm_sampling_effort
    ) %>%
    dplyr::filter(!is.na(code_2018))

  D_mod_df_M10$SE[which(is.na(D_mod_df_M10$SE))] <- 0
  D_mod_df_M10 <- D_mod_df_M10 %>%
    dplyr::mutate(
      asdm_sampling_effort = SE * asdm_sampling_effort,
      barri_tract = paste0(BARRI, "_", SEC_CENS),
      sea_days = yday(date)
    )

  MA_season <- D_mod_df_M10 %>%
    group_by(year) %>%
    filter(presence) %>%
    summarise(MA_season_start = min(date), MA_season_end = max(date), .groups = "drop")

  D_mod_df_M10 <- D_mod_df_M10 %>%
    left_join(MA_season, by = "year") %>%
    mutate(MA_season = (date >= MA_season_start & date <= MA_season_end))

  D_mod_df_M10
}

#' Join D_mod_df with (optional) daily smart-trap covariates and add season flags
#' @param D_mod_df processed mosquito alert data
#' @param sts_daily_preds_agg aggregated daily smart trap predictions. Optional.
#' @return data frame with joined and derived columns
make_D_mod_df_M10 = function(D_mod_df, sts_daily_preds_agg = NULL){

  D_mod_df_M10 <- make_D_mod_df_M10_base(D_mod_df)

  if (!is.null(sts_daily_preds_agg) && nrow(sts_daily_preds_agg)) {
    D_mod_df_M10 <- D_mod_df_M10 %>%
      left_join(sts_daily_preds_agg, by = "date")
  }

  # Ensure the daily smart-trap columns exist for downstream code that expects them.
  if (!"st_imp" %in% names(D_mod_df_M10)) D_mod_df_M10$st_imp <- NA_real_
  if (!"st_imp_se" %in% names(D_mod_df_M10)) D_mod_df_M10$st_imp_se <- NA_real_
  if (!"st_imp_mean_xd_zero" %in% names(D_mod_df_M10)) D_mod_df_M10$st_imp_mean_xd_zero <- FALSE

  # Standard errors that are present but not positive are set to 0.01.
  D_mod_df_M10 <- D_mod_df_M10 %>%
    mutate(st_imp_se = if_else(is.na(st_imp_se) | st_imp_se > 0, st_imp_se, .01))

  # Season flag: TRUE unless the smart-trap zero indicator is set and the date
  # falls inside the Mosquito Alert season. Without the smart-trap columns the
  # indicator is FALSE, so every row is flagged as in season.
  D_mod_df_M10 <- D_mod_df_M10 %>%
    mutate(season = !st_imp_mean_xd_zero | !MA_season)

  return(D_mod_df_M10)

}

# spatial weights ####

#' Create spatial weights matrix for barri polygons
#' @param barri_polys sf object
#' @param D_mod_df_M10 data frame with BARRI
#' @return spatial weights matrix
make_W_barri = function(barri_polys, D_mod_df_M10){
  
  BARRIS_in_data = barri_polys %>% filter(BARRI %in% unique(D_mod_df_M10$BARRI))

  W_barri <- 1*st_queen(BARRIS_in_data)
rownames(W_barri) = BARRIS_in_data$BARRI
colnames(W_barri) = BARRIS_in_data$BARRI
diag(W_barri) = 1

  return(W_barri)
}

# BG trap model data ####

#' Prepare BG trap model data, join predictions, add lagged counts and features
#' @param bg data frame of BG trap data
#' @param ma_bg_preds_sds model predictions for BG traps
#' @param M10 the Mosquito Alert model, with its data (they give fixed values of some covariates)
#' @param MA_daily_total daily mosquito alert totals
#' @param sts_hourly_citywide_daily_preds_predictive daily citywide smart-trap signal (posterior predictive)
#' @return processed BG model data frame
make_bg_model_data = function(bg, ma_bg_preds_sds, M10, MA_daily_total = NULL, sts_hourly_citywide_daily_preds_predictive){

  fixed_asdm_se <- 0.5
  if (!is.null(M10$data) && "asdm_sampling_effort" %in% names(M10$data)) {
    fixed_asdm_se <- suppressWarnings(stats::median(as.numeric(M10$data$asdm_sampling_effort), na.rm = TRUE))
    if (length(fixed_asdm_se) != 1 || !is.finite(fixed_asdm_se)) fixed_asdm_se <- 0.5
  }

  fixed_st_imp <- 0
  if (!is.null(M10$data) && "st_imp" %in% names(M10$data)) {
    fixed_st_imp <- suppressWarnings(mean(as.numeric(M10$data$st_imp), na.rm = TRUE))
    if (length(fixed_st_imp) != 1 || !is.finite(fixed_st_imp)) fixed_st_imp <- 0
  }

  ma_bg_preds_sds_clean = ma_bg_preds_sds %>%
    dplyr::distinct(trap_name_lon_lat, date, .keep_all = TRUE)

  sts_citywide_pp_clean <- sts_hourly_citywide_daily_preds_predictive
  if (!is.null(sts_citywide_pp_clean) && nrow(sts_citywide_pp_clean)) {
    sts_citywide_pp_clean <- sts_citywide_pp_clean %>%
      dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
      dplyr::distinct(date, .keep_all = TRUE)
  }

  # Which Mosquito Alert signal feeds the BG trap model:
  # its Mosquito Alert covariate is `mean_ma_mean_eta`, and it comes from here:
  # `ma_bg_preds_sds` (make_ma_bg_preds_sds), which is the Mosquito Alert model's
  # full point-day prediction -- spatial and temporal (the smart-trap signal is
  # joined in per date). This is the "local Mosquito Alert probability" (on the
  # logit scale). It is not `ma_spatial_pred`, computed further below via
  # predict_ma_inla_surface(): that is a separate, spatial-only (smart-trap
  # signal excluded) column used only for the decomposition test (how much of
  # the BG traps' spatial pattern the Mosquito Alert model explains).
  # `ma_spatial_pred` does not feed BG_MODEL_MAIN.
  bg_model_data = bg %>%
    left_join(ma_bg_preds_sds_clean, by = c("trap_name_lon_lat", "date"))

  if (!is.null(sts_citywide_pp_clean) && nrow(sts_citywide_pp_clean)) {
    add <- sts_citywide_pp_clean

    if (all(c("st_daily_total", "st_daily_total_sd") %in% names(add))) {
      cols_keep <- intersect(
        c("date", "st_daily_mean", "st_daily_mean_sd", "st_daily_total", "st_daily_total_sd"),
        names(add)
      )

      add <- add %>%
        dplyr::select(dplyr::all_of(cols_keep)) %>%
        dplyr::rename(
          st_hr_mean_pp = dplyr::any_of("st_daily_mean"),
          st_hr_mean_pp_sd = dplyr::any_of("st_daily_mean_sd"),
          st_hr_total_pp = dplyr::any_of("st_daily_total"),
          st_hr_total_pp_sd = dplyr::any_of("st_daily_total_sd")
        )
    } else if (all(c("st_daily_total_pp", "st_daily_total_pp_sd") %in% names(add))) {
      cols_keep <- intersect(
        c(
          "date",
          "st_daily_mean_pp", "st_daily_mean_pp_sd", "st_daily_mean_pp_q05", "st_daily_mean_pp_q95",
          "st_daily_total_pp", "st_daily_total_pp_sd", "st_daily_total_pp_q05", "st_daily_total_pp_q95"
        ),
        names(add)
      )

      add <- add %>%
        dplyr::select(dplyr::all_of(cols_keep)) %>%
        dplyr::rename(
          st_hr_mean_pp = dplyr::any_of("st_daily_mean_pp"),
          st_hr_mean_pp_sd = dplyr::any_of("st_daily_mean_pp_sd"),
          st_hr_mean_pp_q05 = dplyr::any_of("st_daily_mean_pp_q05"),
          st_hr_mean_pp_q95 = dplyr::any_of("st_daily_mean_pp_q95"),
          st_hr_total_pp = dplyr::any_of("st_daily_total_pp"),
          st_hr_total_pp_sd = dplyr::any_of("st_daily_total_pp_sd"),
          st_hr_total_pp_q05 = dplyr::any_of("st_daily_total_pp_q05"),
          st_hr_total_pp_q95 = dplyr::any_of("st_daily_total_pp_q95")
        )
    } else {
      add <- add %>% dplyr::transmute(date = .data$date)
    }

    bg_model_data <- bg_model_data %>%
      dplyr::left_join(add, by = "date")

    if (!"st_hr_total_pp_sd" %in% names(bg_model_data)) bg_model_data$st_hr_total_pp_sd <- NA_real_
    if (!"st_hr_mean_pp_sd" %in% names(bg_model_data)) bg_model_data$st_hr_mean_pp_sd <- NA_real_
    bg_model_data <- bg_model_data %>%
      dplyr::mutate(
        st_hr_total_pp_sd = dplyr::if_else(is.na(.data$st_hr_total_pp_sd) | .data$st_hr_total_pp_sd <= 0, 0.01, .data$st_hr_total_pp_sd),
        st_hr_mean_pp_sd = dplyr::if_else(is.na(.data$st_hr_mean_pp_sd) | .data$st_hr_mean_pp_sd <= 0, 0.01, .data$st_hr_mean_pp_sd)
      )
  }

  # Citywide smart-trap signal averaged over each deployment (the covariate of the count model's
  # zero-inflation part; see R/bg_zero_inflation_functions.R). st_hr_total_pp above is the end-date value.
  if (!is.null(sts_citywide_pp_clean) && nrow(sts_citywide_pp_clean) && all(c("date", "trapping_effort") %in% names(bg_model_data))) {
    bg_model_data$st_hr_total_pp_deploy <- bg_deployment_mean_signal(bg_model_data$date, bg_model_data$trapping_effort, sts_citywide_pp_clean)
  }

  if (!is.null(MA_daily_total) && nrow(MA_daily_total) > 0) {
    # MA_daily_total may only contain dates with reports.
    # For lagged totals we need a complete daily series (missing days = 0),
    # otherwise joining will create lots of NA MA_total_7d values.
    ma_daily <- MA_daily_total %>%
      dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
      dplyr::mutate(MA_total = dplyr::coalesce(.data$MA_total, 0)) %>%
      dplyr::group_by(.data$date) %>%
      dplyr::summarise(MA_total = sum(.data$MA_total, na.rm = TRUE), .groups = "drop")

    bg_dates <- bg_model_data %>%
      dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
      dplyr::distinct(.data$date) %>%
      dplyr::arrange(.data$date)

    if (nrow(bg_dates) > 0) {
      date_grid <- tibble::tibble(
        date = seq(min(bg_dates$date, na.rm = TRUE), max(bg_dates$date, na.rm = TRUE), by = "day")
      )

      ma_covs <- date_grid %>%
        dplyr::left_join(ma_daily, by = "date") %>%
        dplyr::mutate(MA_total = tidyr::replace_na(.data$MA_total, 0)) %>%
        dplyr::arrange(.data$date) %>%
        dplyr::mutate(
          MA_total_7d = RcppRoll::roll_sum(.data$MA_total, n = 7, fill = 0, align = "right")
        ) %>%
        dplyr::select(date, MA_total_7d)

      bg_model_data <- bg_model_data %>% dplyr::left_join(ma_covs, by = "date")
    }
  }

  # Spatial-only Mosquito Alert log-odds predictions at each trap-year.
  bg_synth = bg_model_data %>%
    mutate(
      presence = 1,
      st_imp = fixed_st_imp,
      st_imp_zero = FALSE,
      st_imp_mean_xd_zero = FALSE,
      SE = .5,
      asdm_sampling_effort = fixed_asdm_se,
      `code_2018:st_imp_mean_xd_zero` = paste0(code_2018, "_", st_imp_mean_xd_zero),
      `grid_ID:year` = paste0(grid_ID, "_", year)
    )

  # === Separate test variable (does not feed the BG trap model) ===============
  # `ma_spatial_pred` below is the spatial-only Mosquito Alert prediction (the
  # smart-trap temporal signal excluded, one value per trap-year). It exists only
  # so downstream analysis can test how much of the BG traps' spatial pattern the
  # Mosquito Alert model explains on its own. The BG trap model itself uses
  # `mean_ma_mean_eta` (the full point-day prediction joined above from
  # ma_bg_preds_sds), not this column.
  # Add transformed predictors required by the Mosquito Alert model (e.g., *_z columns, offsets).
  if (is_inla_ma_model(M10)) {
    # INLA Mosquito Alert model: the spatial-only prediction at each trap-year is
    # its linear predictor with the smart-trap covariate left out (purely spatial + annual).
    # predict_ma_inla_surface() returns eta and an approximate eta_sd per point.
    bg_synth <- bg_synth %>%
      dplyr::select(trap_name_lon_lat, year, grid_ID, BARRI, code_2018,
                    dist_nearest_private_green) %>%
      dplyr::distinct(trap_name_lon_lat, year, .keep_all = TRUE)

    ylab <- M10$meta$ylab
    bg_synth$ma_spatial_pred <- NA_real_
    bg_synth$ma_spatial_pred_sd <- NA_real_
    yr_groups <- split(seq_len(nrow(bg_synth)), as.integer(as.character(bg_synth$year)))
    for (yr_chr in names(yr_groups)) {
      yr <- as.integer(yr_chr)
      idx <- yr_groups[[yr_chr]]
      if (!yr %in% ylab) next   # year outside the model range -> leave NA
      pr <- predict_ma_inla_surface(M10, bg_synth[idx, , drop = FALSE], year = yr)
      bg_synth$ma_spatial_pred[idx] <- pr$eta
      bg_synth$ma_spatial_pred_sd[idx] <- pr$eta_sd
    }
  } else {
    bg_synth = prepare_newdata_for_ma_model(M10, bg_synth)

    bg_synth = bg_synth %>%
      dplyr::select(trap_name_lon_lat, year, dplyr::any_of(names(M10$data))) %>%
      dplyr::select(-presence) %>%
      dplyr::distinct(trap_name_lon_lat, year, .keep_all = TRUE)

    bg_synth$ma_spatial_pred = apply(posterior_linpred(M10, newdata = bg_synth, allow_new_levels = TRUE), 2, mean)
    bg_synth$ma_spatial_pred_sd = apply(posterior_linpred(M10, newdata = bg_synth, allow_new_levels = TRUE), 2, sd)
  }
  
  # Join on character keys so a numeric vs factor `year` (space-time smooth models
  # use numeric year) does not break the join.
  bg_model_data = bg_model_data %>%
    dplyr::mutate(.yr_key = as.character(.data$year)) %>%
    dplyr::left_join(
      bg_synth %>% dplyr::transmute(
        trap_name_lon_lat = as.character(.data$trap_name_lon_lat),
        .yr_key = as.character(.data$year),
        ma_spatial_pred = .data$ma_spatial_pred,
        ma_spatial_pred_sd = .data$ma_spatial_pred_sd
      ),
      by = c("trap_name_lon_lat", ".yr_key")
    ) %>%
    dplyr::select(-.yr_key)

  # adding lagged counts
  
  bg_model_data = bg_model_data %>% mutate(trap_year = paste0(trap_name, year)) %>% group_by(trap_year) %>% arrange(date) %>% mutate(females_lag1 = lag(females, 1)) %>% ungroup()
  
  if (!"MA_total_7d" %in% names(bg_model_data)) bg_model_data$MA_total_7d <- NA_real_
  bg_model_data <- bg_model_data %>%
    dplyr::mutate(MA_total_7d_zero = dplyr::coalesce(.data$MA_total_7d, 0) == 0)
  

  return(bg_model_data)
  
}

# hourly smart trap data ####

#' Add Zeitgeber time (ZT24) using local sunrise/sunset
#'
#' Computes Zeitgeber time (ZT24) on a 0–24 hour scale, where ZT0 aligns with local sunrise
#' and ZT12 aligns with local sunset. Hours are scaled proportionally within each day/night phase.
#' The ZT midpoint is computed for each hour (time of observation + 30 minutes).
#'
#' @param sts_hourly_era5_model_data data frame with hourly observations.
#'   Required columns: `trap_ID`, `date_local`, `date_hour_local`, `sunrise_local`, `sunset_local`.
#'
#' @return data frame with added column `zt24_mid` (numeric ZT24 value, 0–24 scale).
#'   Returns unchanged data frame if input is `NULL` or empty.
#'
#' @details
#' For each hour, the algorithm:
#' 1. Computes the midpoint of the hour (time + 30 minutes).
#' 2. If the midpoint falls during daylight (sunrise to sunset), scales ZT0–ZT12 proportionally.
#' 3. If the midpoint is after sunset (same date), scales ZT12–ZT24 using the next day's sunrise.
#' 4. If the midpoint is before sunrise (early morning), scales ZT12–ZT24 using the previous day's sunset.
#' 5. Wraps any value ≥ 24 back to 0–24 range.
#'
#' Missing or invalid sunrise/sunset values result in `NA_real_` for that observation.
#'
#' @examples
#' \dontrun{
#'   sts_with_zt24 <- add_zt24_midpoint(sts_hourly_era5_model_data)
#' }
#'
#' @export
add_zt24_midpoint <- function(sts_hourly_era5_model_data) {
  x <- sts_hourly_era5_model_data
  if (is.null(x) || !nrow(x)) return(x)

  needed <- c("trap_ID", "date_local", "date_hour_local", "sunrise_local", "sunset_local")
  missing_needed <- setdiff(needed, names(x))
  if (length(missing_needed) > 0) {
    stop("Missing required columns for ZT24: ", paste(missing_needed, collapse = ", "))
  }

  # Midpoint of the hour (recommended for hourly aggregates).
  t_mid <- lubridate::as_datetime(x$date_hour_local, tz = lubridate::tz(x$date_hour_local)) + lubridate::minutes(30)

  # One sunrise/sunset record per trap-date, plus previous sunset and next sunrise
  # to handle the night segment that spans midnight.
  sun_tbl <- x[, c("trap_ID", "date_local", "sunrise_local", "sunset_local"), drop = FALSE]
  sun_tbl <- unique(sun_tbl)
  sun_tbl <- sun_tbl[order(sun_tbl$trap_ID, sun_tbl$date_local), , drop = FALSE]

  # The night around a date runs from the previous calendar day's sunset to the next calendar day's
  # sunrise. Both are taken from the calendar, not from the neighbouring rows of the trap-date table:
  # with rows, the last date of every series would have no next sunrise (its post-sunset hours would
  # get NA and be dropped), and a day after a gap would scale its
  # pre-sunrise hours against a sunset several days old. When the neighbouring
  # row is not the adjacent calendar day, the sun time is taken from the date itself shifted by one
  # day; sunrise and sunset drift by a minute or two a day, so the error is negligible on a 24-hour scale.
  split_idx <- split(seq_len(nrow(sun_tbl)), sun_tbl$trap_ID)
  sun_tbl$prev_sunset_local <- sun_tbl$sunset_local - lubridate::days(1)
  sun_tbl$next_sunrise_local <- sun_tbl$sunrise_local + lubridate::days(1)
  for (idx in split_idx) {
    if (length(idx) <= 1) next
    d <- as.Date(sun_tbl$date_local[idx])
    prev_adj <- c(FALSE, diff(d) == 1)                 # the previous row is yesterday
    next_adj <- c(diff(d) == 1, FALSE)                 # the next row is tomorrow
    prev_vals <- c(as.POSIXct(NA), sun_tbl$sunset_local[idx][-length(idx)])
    next_vals <- c(sun_tbl$sunrise_local[idx][-1], as.POSIXct(NA))
    sun_tbl$prev_sunset_local[idx][prev_adj] <- prev_vals[prev_adj]
    sun_tbl$next_sunrise_local[idx][next_adj] <- next_vals[next_adj]
  }

  x <- dplyr::left_join(
    x,
    sun_tbl[, c("trap_ID", "date_local", "prev_sunset_local", "next_sunrise_local"), drop = FALSE],
    by = c("trap_ID", "date_local")
  )

  zt <- rep(NA_real_, nrow(x))

  ok_day <- !is.na(x$sunrise_local) & !is.na(x$sunset_local)
  is_day <- ok_day & (t_mid >= x$sunrise_local) & (t_mid < x$sunset_local)
  day_len <- as.numeric(difftime(x$sunset_local, x$sunrise_local, units = "hours"))
  day_len_ok <- is.finite(day_len) & day_len > 0

  idx_day <- which(is_day & day_len_ok)
  if (length(idx_day)) {
    elapsed <- as.numeric(difftime(t_mid[idx_day], x$sunrise_local[idx_day], units = "hours"))
    zt[idx_day] <- 12 * elapsed / day_len[idx_day]
  }

  # Night after sunset on the same date: use next day's sunrise to scale.
  idx_after_sunset <- which(
    !is_day & !is.na(x$sunset_local) & (t_mid >= x$sunset_local) & !is.na(x$next_sunrise_local)
  )
  if (length(idx_after_sunset)) {
    night_len <- as.numeric(difftime(x$next_sunrise_local[idx_after_sunset], x$sunset_local[idx_after_sunset], units = "hours"))
    ok <- is.finite(night_len) & night_len > 0
    idx2 <- idx_after_sunset[ok]
    if (length(idx2)) {
      elapsed <- as.numeric(difftime(t_mid[idx2], x$sunset_local[idx2], units = "hours"))
      zt[idx2] <- 12 + 12 * elapsed / night_len[ok]
    }
  }

  # Night before sunrise (early morning): use previous day's sunset to scale.
  idx_before_sunrise <- which(
    !is_day & !is.na(x$sunrise_local) & (t_mid < x$sunrise_local) & !is.na(x$prev_sunset_local)
  )
  if (length(idx_before_sunrise)) {
    night_len <- as.numeric(difftime(x$sunrise_local[idx_before_sunrise], x$prev_sunset_local[idx_before_sunrise], units = "hours"))
    ok <- is.finite(night_len) & night_len > 0
    idx2 <- idx_before_sunrise[ok]
    if (length(idx2)) {
      elapsed <- as.numeric(difftime(t_mid[idx2], x$prev_sunset_local[idx2], units = "hours"))
      zt[idx2] <- 12 + 12 * elapsed / night_len[ok]
    }
  }

  # Wrap 24 back to 0.
  zt <- zt %% 24

  x$zt24_mid <- zt
  x
}

#' Join posterior predictive daily hourly smart-trap aggregates into MA model data
#'
#' Adds daily aggregated predictions from the hourly smart-trap model (ASPB 1–5)
#' including posterior predictive uncertainty (from `posterior_predict()`).
#'
#' This is intended for fitting Mosquito Alert models using the hourly-model daily
#' predicted totals/means as covariates.
#'
#' @param D_mod_df MA model data frame (output from `make_D_mod_df()`).
#' @param sts_daily_preds_agg Optional daily smart trap predictions, passed to `make_D_mod_df_M10()` to build `D_mod_df_M10`.
#' @param sts_hourly_aspb_1to5_daily_preds_predictive Daily predictions from the hourly model
#'   created with `include_predictive = TRUE`. Expected columns include
#'   `date`, `st_daily_mean_pp`, `st_daily_mean_pp_sd`, `st_daily_total_pp`, `st_daily_total_pp_sd`.
#' @param uncertainty_source Which uncertainty columns to map into MA covariates.
#'   `"predictive"` uses `*_pp` columns from `posterior_predict()` summaries;
#'   `"epred"` uses `st_daily_mean/st_daily_mean_sd` and
#'   `st_daily_total/st_daily_total_sd` from `posterior_epred()` summaries.
#'
#' @return Data frame like `D_mod_df_M10` with additional columns:
#'   `st_hr_mean_pp`, `st_hr_mean_pp_sd`, `st_hr_total_pp`, `st_hr_total_pp_sd`,
#'   and (if present) predictive quantiles such as `st_hr_total_pp_q05/q95`.
#'
#' @export
make_D_mod_df_M10_with_sts_hourly_predictive <- function(
    D_mod_df,
    sts_daily_preds_agg = NULL,
    sts_hourly_aspb_1to5_daily_preds_predictive,
    uncertainty_source = c("predictive", "epred")
) {
  uncertainty_source <- match.arg(uncertainty_source)
  x <- make_D_mod_df_M10(D_mod_df, sts_daily_preds_agg = sts_daily_preds_agg)

  if (is.null(sts_hourly_aspb_1to5_daily_preds_predictive) || !nrow(sts_hourly_aspb_1to5_daily_preds_predictive)) {
    x$st_hr_mean_pp <- NA_real_
    x$st_hr_mean_pp_sd <- NA_real_
    x$st_hr_total_pp <- NA_real_
    x$st_hr_total_pp_sd <- NA_real_
    return(x)
  }

  add <- sts_hourly_aspb_1to5_daily_preds_predictive %>%
    dplyr::mutate(date = lubridate::as_date(.data$date))

  if (identical(uncertainty_source, "epred")) {
    cols_keep <- intersect(
      c("date", "st_daily_mean", "st_daily_mean_sd", "st_daily_total", "st_daily_total_sd"),
      names(add)
    )

    add <- add %>%
      dplyr::select(dplyr::all_of(cols_keep)) %>%
      dplyr::rename(
        st_hr_mean_pp = dplyr::any_of("st_daily_mean"),
        st_hr_mean_pp_sd = dplyr::any_of("st_daily_mean_sd"),
        st_hr_total_pp = dplyr::any_of("st_daily_total"),
        st_hr_total_pp_sd = dplyr::any_of("st_daily_total_sd")
      )
  } else {
    cols_keep <- intersect(
      c(
        "date",
        "st_daily_mean_pp", "st_daily_mean_pp_sd", "st_daily_mean_pp_q05", "st_daily_mean_pp_q95",
        "st_daily_total_pp", "st_daily_total_pp_sd", "st_daily_total_pp_q05", "st_daily_total_pp_q95"
      ),
      names(add)
    )

    add <- add %>%
      dplyr::select(dplyr::all_of(cols_keep)) %>%
      dplyr::rename(
        st_hr_mean_pp = dplyr::any_of("st_daily_mean_pp"),
        st_hr_mean_pp_sd = dplyr::any_of("st_daily_mean_pp_sd"),
        st_hr_mean_pp_q05 = dplyr::any_of("st_daily_mean_pp_q05"),
        st_hr_mean_pp_q95 = dplyr::any_of("st_daily_mean_pp_q95"),
        st_hr_total_pp = dplyr::any_of("st_daily_total_pp"),
        st_hr_total_pp_sd = dplyr::any_of("st_daily_total_pp_sd"),
        st_hr_total_pp_q05 = dplyr::any_of("st_daily_total_pp_q05"),
        st_hr_total_pp_q95 = dplyr::any_of("st_daily_total_pp_q95")
      )
  }

  x <- x %>%
    dplyr::left_join(add, by = "date")

  # For measurement-error terms me(mean, sd), sd must be > 0.
  if (!"st_hr_total_pp_sd" %in% names(x)) x$st_hr_total_pp_sd <- NA_real_
  if (!"st_hr_mean_pp_sd" %in% names(x)) x$st_hr_mean_pp_sd <- NA_real_
  x <- x %>%
    dplyr::mutate(
      st_hr_total_pp_sd = dplyr::if_else(is.na(.data$st_hr_total_pp_sd) | .data$st_hr_total_pp_sd <= 0, 0.01, .data$st_hr_total_pp_sd),
      st_hr_mean_pp_sd = dplyr::if_else(is.na(.data$st_hr_mean_pp_sd) | .data$st_hr_mean_pp_sd <= 0, 0.01, .data$st_hr_mean_pp_sd)
    )

  x
}

#' Build a Zenodo-schema Mosquito Alert reports table from the extract of reports.
#'
#' Reads the extract of Mosquito Alert reports from the project's internal interface
#' (`data/proc/malert_reports_api.csv`; see docs/data-inputs.md: it holds participant
#' identifiers and is not distributed) and lets make_mosquito_alert_data_from_zenodo_bcn()
#' consume it unchanged: the output has exactly the columns that function reads
#' (type, creation_time, lon, lat, movelab_annotation.tiger_certainty_category), plus user_uuid.
#'
#' Presence rule:
#'   expert-validated Ae. albopictus (result_source == "expert"), OR
#'   AI-classified albopictus with high confidence (source == "ai" & is_high_confidence)
#'   for the recent, not-yet-expert-reviewed tail.
#' A synthetic movelab certainty encodes this so the tiger_certainty_min
#' filter keeps exactly these: expert -> 2, AI-high-confidence -> 1.
#'
#' The extract already holds resolved current observations (uuid-keyed, published
#' only, versions/deletions handled server-side), so no version logic is needed here.
#'
#' @param malert_api_file Path to the CSV extract of reports.
#' @param car_grid 400 m hexagonal grid (sf); required only when dedup is TRUE.
#' @param dedup_user_cell_day Shorthand: TRUE is equivalent to
#'   `dedup_unit = "day"`.
#' @param dedup_unit Collapse presences to at most one report per (user, 400 m
#'   cell, period), where period is "day", "week" (ISO week) or "year"; "none"
#'   keeps every report. This makes a reporter-period the unit of evidence, so a
#'   participant reporting repeatedly from one location counts once per period
#'   (expert preferred over AI on ties). Used for the reporter-concentration
#'   robustness refits.
#' @return A tibble with Zenodo-compatible columns + user_uuid + version_uuid (= uuid).
#' @export
make_malert_reports_from_api <- function(malert_api_file, car_grid = NULL,
                                         dedup_user_cell_day = FALSE,
                                         dedup_unit = c("none", "day", "week", "year")) {
  dedup_unit <- match.arg(dedup_unit)
  if (isTRUE(dedup_user_cell_day) && dedup_unit == "none") dedup_unit <- "day"
  d <- data.table::fread(malert_api_file)
  d <- unique(d, by = "uuid")                       # resolved current obs are uuid-keyed
  hi <- d$result_is_high_confidence %in% c(TRUE, "True", "true")
  keep <- d$result_taxon_id == 112 &
    (d$result_source == "expert" | (d$result_source == "ai" & hi))
  d <- d[keep & !is.na(d$lon) & !is.na(d$lat)]
  d[, tc := data.table::fifelse(result_source == "expert", 2, 1)]

  if (dedup_unit != "none") {
    stopifnot(!is.null(car_grid))
    sfp <- sf::st_join(
      sf::st_transform(sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326, remove = FALSE),
                       sf::st_crs(car_grid)),
      car_grid["grid_ID"])
    dd <- data.table::as.data.table(sf::st_drop_geometry(sfp))
    dd[, day := as.Date(substr(as.character(created_at), 1, 10))]
    dd[, period := switch(dedup_unit,
      day  = as.character(day),
      week = format(day, "%G-W%V"),                  # ISO year-week
      year = format(day, "%Y"))]
    dd <- dd[order(-tc)]                             # prefer expert over AI on ties
    dd <- dd[!is.na(grid_ID), .SD[1], by = .(user_uuid, grid_ID, period)]
    dd[, period := NULL]
    d <- dd
  }

  # fread parses created_at to a UTC POSIXct; re-read robustly as UTC.
  ct <- lubridate::ymd_hms(as.character(d$created_at), tz = "UTC")

  tibble::tibble(
    type = "adult",
    creation_time = format(ct, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    lon = d$lon, lat = d$lat,
    `movelab_annotation.tiger_certainty_category` = d$tc,
    user_uuid = d$user_uuid,
    version_uuid = d$uuid
  )
}
