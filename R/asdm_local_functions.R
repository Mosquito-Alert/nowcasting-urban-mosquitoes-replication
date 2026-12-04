# asdm_local_functions.R
#
# A refit, inside the pipeline, of the model of Mosquito Alert's spatial sampling bias (asdm), trained on the
# agency's storm-drain inspections. The pipeline uses the fitted model read from
# data/asdm_main_model_from_citsci_spatial_bias.Rds; these functions build the alternative, and are run only when
# the targets `build_asdm_local` (and, to use it downstream, `use_asdm_main_local`) are set to TRUE. Both are FALSE.

asdm_yesno_to_logical <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x %in% c("yes", "y", "true", "t", "1")
}

#' Read ASPB drains revisions Excel
#' @param file Path to `data/revisions_items_2019_2025_per_data.xlsx`.
#' @param sheet Sheet name, default "dades".
#' @return Tibble.
read_drains_revisions_xlsx <- function(file, sheet = "dades") {
  readxl::read_excel(file, sheet = sheet)
}

#' Build yearly drains table + drain locations from revisions data
#' @param drains_raw Output of `read_drains_revisions_xlsx()`
#' @param crs_epsg EPSG for `x`/`y` columns. Defaults to 25831.
#' @return List with `drain_locations` (`sf`) and `drains_table_yearly` (tibble).
make_drains_yearly_from_revisions <- function(drains_raw, crs_epsg = 25831) {
  stopifnot(!is.null(drains_raw))

  req <- c("yyear", "codi_svipla", "x", "y", "aigua", "activitat", "activitat_aedes")
  miss <- setdiff(req, names(drains_raw))
  if (length(miss)) {
    stop("Drains revisions sheet is missing columns: ", paste(miss, collapse = ", "))
  }

  x <- drains_raw %>%
    dplyr::transmute(
      year = as.integer(.data$yyear),
      id_item = as.character(.data$codi_svipla),
      x = suppressWarnings(as.numeric(.data$x)),
      y = suppressWarnings(as.numeric(.data$y)),
      aigua = .data$aigua,
      activitat = .data$activitat,
      activitat_aedes = .data$activitat_aedes
    ) %>%
    dplyr::filter(!is.na(.data$year), !is.na(.data$id_item), !is.na(.data$x), !is.na(.data$y))

  drain_locations <- x %>%
    dplyr::distinct(.data$id_item, .data$x, .data$y) %>%
    sf::st_as_sf(coords = c("x", "y"), crs = crs_epsg, remove = FALSE)

  drains_table_yearly <- x %>%
    dplyr::mutate(
      water_yes = asdm_yesno_to_logical(.data$aigua),
      activity_yes = asdm_yesno_to_logical(.data$activitat),
      aedes_yes = asdm_yesno_to_logical(.data$activitat_aedes)
    ) %>%
    dplyr::group_by(.data$id_item, .data$year) %>%
    dplyr::summarise(
      n_activity_detections = sum(.data$activity_yes, na.rm = TRUE),
      n_water_detections = sum(.data$water_yes, na.rm = TRUE),
      activity = .data$n_activity_detections > 0,
      water = .data$n_water_detections > 0,
      aedes_activity = any(.data$aedes_yes, na.rm = TRUE),
      .groups = "drop"
    )

  list(
    drain_locations = drain_locations,
    drains_table_yearly = drains_table_yearly
  )
}

asdm_parse_zenodo_dates <- function(malert_reports_zenodo, tz_local = "Europe/Madrid") {
  x <- malert_reports_zenodo

  if (!"creation_time" %in% names(x)) {
    stop("Expected Zenodo reports to have a 'creation_time' column")
  }

  x %>%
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
      creation_time_local = lubridate::with_tz(.data$creation_time_utc, tzone = tz_local),
      date = lubridate::as_date(.data$creation_time_local),
      year = lubridate::year(.data$date)
    )
}

#' Prepare local ASDM training data (drain-year)
#'
#' One row per active drain and year: whether any Mosquito Alert report fell
#' within `buffer_m` of the drain that year, with the year's sampling effort in
#' the drain's sampling cell and the census covariates of the nearest point of
#' the 20 m lattice.
#'
#' @param drains_yearly_list Output of `make_drains_yearly_from_revisions()`.
#' @param malert_reports_zenodo Tibble from `mosquitoR::get_malert_data(source = "zenodo")`.
#' @param trs_daily Sampling effort daily table.
#' @param prediction_points_20m 20 m lattice (`sf`) with BCN covariates.
#' @param bcn_perimeter Optional Barcelona perimeter polygon; reports outside it are dropped.
#' @param buffer_m Buffer radius in metres (default 200).
#' @param cell_mask Sampling cell resolution in degrees.
#' @param tiger_certainty_min Minimum Zenodo certainty category.
#' @param start_date,end_date Date bounds.
#'
#' @return Data frame suitable for `fit_asdm_main_local()`.
make_asdm_training_data_local <- function(
    drains_yearly_list,
    malert_reports_zenodo,
    trs_daily,
    prediction_points_20m,
    bcn_perimeter = NULL,
    buffer_m = 200,
    cell_mask = 0.025,
    tiger_certainty_min = 1,
    start_date = as.Date("2018-01-01"),
    end_date = as.Date("2025-12-31")
) {
  stopifnot(!is.null(drains_yearly_list$drain_locations) && inherits(drains_yearly_list$drain_locations, "sf"))
  stopifnot(!is.null(drains_yearly_list$drains_table_yearly))
  stopifnot(!is.null(malert_reports_zenodo))
  stopifnot(!is.null(trs_daily))
  stopifnot(!is.null(prediction_points_20m) && inherits(prediction_points_20m, "sf"))
  stopifnot(is.null(bcn_perimeter) || inherits(bcn_perimeter, "sf"))

  drain_locations <- drains_yearly_list$drain_locations
  drains_table_yearly <- drains_yearly_list$drains_table_yearly

  # Join covariates via nearest 20m lattice point.
  pts_crs <- sf::st_crs(prediction_points_20m)
  drains_sf <- drain_locations %>% sf::st_transform(pts_crs)
  idx <- sf::st_nearest_feature(drains_sf, prediction_points_20m)

  cov_cols <- c(
    "porcentaje_de_hogares_unipersonales",
    "average_age_of_the_population",
    "mediana_de_la_renta_por_unidad_de_consumo",
    "pop_density"
  )
  cov_cols <- cov_cols[cov_cols %in% names(prediction_points_20m)]
  if (length(cov_cols) < 4) {
    stop("prediction_points_20m is missing required ASDM covariate columns")
  }

  drains_cov <- prediction_points_20m[idx, cov_cols, drop = FALSE] %>% sf::st_drop_geometry()

  drains_sf <- dplyr::bind_cols(drains_sf, drains_cov)

  # TigacellID for joining yearly sampling effort.
  drains_lonlat <- sf::st_transform(drains_sf, 4326)
  coords <- sf::st_coordinates(drains_lonlat)
  drains_sf$lon <- coords[, 1]
  drains_sf$lat <- coords[, 2]
  drains_sf$TigacellID <- mosquitoR::make_samplingcell_ids(drains_sf$lon, drains_sf$lat, cell_mask)

  malert_se <- trs_daily %>%
    dplyr::mutate(year = lubridate::year(.data$date)) %>%
    dplyr::group_by(.data$TigacellID, .data$year) %>%
    dplyr::summarise(SE_expected = sum(.data$SE_expected, na.rm = TRUE), .groups = "drop")

  drains_yearly <- drains_sf %>%
    dplyr::select(.data$id_item, .data$TigacellID, dplyr::all_of(cov_cols)) %>%
    dplyr::right_join(drains_table_yearly, by = "id_item", multiple = "all") %>%
    dplyr::left_join(malert_se, by = c("TigacellID", "year")) %>%
    dplyr::mutate(SE_expected = dplyr::coalesce(.data$SE_expected, 0))

  # Build report points (adult + bite) and apply certainty filter.
  reports <- malert_reports_zenodo %>%
    dplyr::filter(.data$type %in% c("adult", "bite")) %>%
    asdm_parse_zenodo_dates(tz_local = "Europe/Madrid") %>%
    dplyr::filter(.data$date >= as.Date(start_date), .data$date <= as.Date(end_date))

  if (!"movelab_annotation.tiger_certainty_category" %in% names(reports)) {
    stop("Zenodo dataset is missing movelab_annotation.tiger_certainty_category")
  }

  reports <- reports %>%
    dplyr::mutate(tiger_certainty = suppressWarnings(as.numeric(.data$`movelab_annotation.tiger_certainty_category`))) %>%
    dplyr::filter(!is.na(.data$tiger_certainty), .data$tiger_certainty >= tiger_certainty_min)

  reports_sf <- sf::st_as_sf(reports, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

  if (!is.null(bcn_perimeter)) {
    reports_sf <- sf::st_filter(reports_sf, sf::st_transform(bcn_perimeter, 4326))
  }

  # Buffer drains in a projected CRS so 'buffer_m' is in metres.
  drains_proj <- sf::st_transform(drains_yearly, 25831)
  drains_buff <- drains_proj %>% sf::st_buffer(dist = buffer_m)

  reports_proj <- sf::st_transform(reports_sf, 25831) %>% dplyr::select(.data$year)

  # For each drain-year, did we observe any report in its buffer in that year?
  joined <- sf::st_join(drains_buff %>% dplyr::select(.data$id_item, .data$year, .data$SE_expected, .data$activity, .data$water, .data$n_activity_detections,
                                                     p_singlehh = .data$porcentaje_de_hogares_unipersonales,
                                                     mean_age = .data$average_age_of_the_population,
                                                     mean_rent_consumption_unit = .data$mediana_de_la_renta_por_unidad_de_consumo,
                                                     popd = .data$pop_density),
                       reports_proj, left = TRUE)

  out <- joined %>%
    sf::st_drop_geometry() %>%
    dplyr::mutate(report_same_year = !is.na(.data$year.y) & (.data$year.x == .data$year.y)) %>%
    dplyr::rename(year = .data$year.x) %>%
    dplyr::group_by(.data$id_item, .data$year, .data$SE_expected, .data$activity, .data$water, .data$n_activity_detections,
                    .data$p_singlehh, .data$mean_age, .data$mean_rent_consumption_unit, .data$popd) %>%
    dplyr::summarise(any_reports = any(.data$report_same_year, na.rm = TRUE), .groups = "drop")

  # The model is fitted on active drains only, as the model in data/ is.
  out <- out %>% dplyr::filter(.data$activity)

  out
}

#' Fit the local ASDM main model
#' @param asdm_training_data Output of `make_asdm_training_data_local()`
#' @param nchains Number of MCMC chains (also the number of cores).
#' @param threads_per_chain Threads per chain (within-chain parallelism).
#' @param iter Iterations per chain.
#' @return brmsfit
fit_asdm_main_local <- function(asdm_training_data, nchains, threads_per_chain, iter) {
  stopifnot(!is.null(asdm_training_data), nrow(asdm_training_data) > 0)

  brms::brm(
    any_reports ~ SE_expected + poly(mean_rent_consumption_unit, 2) + log(popd) + p_singlehh + mean_age + (1 | id_item),
    data = asdm_training_data,
    family = brms::bernoulli(link = "logit"),
    chains = nchains,
    cores = nchains,
    backend = "cmdstanr",
    threads = brms::threading(threads_per_chain),
    iter = iter,
    control = list(adapt_delta = 0.97),
    silent = 0,
    save_pars = brms::save_pars(all = TRUE)
  )
}

