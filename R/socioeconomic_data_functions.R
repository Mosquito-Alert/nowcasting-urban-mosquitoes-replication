#' Build Barcelona socio-economic and population inputs from raw public sources.
#'
#' These functions build the census-section population, demographic and income
#' tables directly from the downloaded files, so that this part of the pipeline
#' starts from public raw inputs.
#'
#' Raw sources:
#' - Barcelona administrative units GeoJSON (census-section polygons + area):
#'   Ajuntament de Barcelona "UNITATS ADMINISTRATIVES".
#' - Municipal padrón census-section population table (HOMES/DONES by section).
#' - INE census-section indicator tables (demography 30904; income 30896;
#'   Gini/income-distribution 37686), semicolon-delimited, `.` as NA.

#' Census-section polygons with population density.
#' @param bcn_units_adm_file Path to the raw admin-units GeoJSON (polygons).
#' @param padron_file Path to the raw padrón census-section CSV.
#' @return sf (EPSG:3035) of SEC_CENS polygons with `pop` and `pop_density`.
make_bcn_map_pop <- function(bcn_units_adm_file, padron_file) {
  bcn_map <- sf::st_read(bcn_units_adm_file, quiet = TRUE) %>%
    sf::st_transform(3035)

  padron <- readr::read_csv(padron_file, show_col_types = FALSE) %>%
    dplyr::mutate(pop = .data$HOMES + .data$DONES) %>%
    dplyr::select(.data$SECCIO_CENSAL, .data$pop)

  bcn_map %>%
    dplyr::filter(.data$TIPUS_UA == "SEC_CENS") %>%
    dplyr::mutate(SECCIO_CENSAL = paste0(.data$DISTRICTE, .data$SEC_CENS)) %>%
    dplyr::left_join(padron, by = "SECCIO_CENSAL") %>%
    # Persons per hectare: the sampling-effort model (Padilla-Pozo et al. 2024) was trained on
    # `popd` in persons per hectare (its training range 4-842). AREA is the polygon area in m2
    # (EPSG:3035), so dividing by it alone gives persons per m2, 10,000 times smaller, which would put
    # every tract's placement logit 1.00 below the training unit.
    dplyr::mutate(pop_density = .data$pop / (.data$AREA / 1e4))
}

#' Census-section demographic indicators (INE table 30904), wide by indicator.
#' @param demog_file Path to the raw semicolon-delimited demography CSV.
#' @return tibble keyed by `census_section`.
make_bcn_demog <- function(demog_file) {
  readr::read_delim(demog_file, delim = ";", escape_double = FALSE,
                    trim_ws = TRUE, na = ".", show_col_types = FALSE) %>%
    janitor::clean_names() %>%
    dplyr::filter(stringr::str_detect(.data$municipalities, "Barcelona"),
                  stringr::str_detect(.data$municipalities, "secci\u00f3n")) %>%
    tidyr::separate(.data$municipalities, into = c(NA, NA, NA, "census_section"), sep = " ") %>%
    dplyr::filter(.data$period == 2017, .data$indicadores_demograficos != "Population") %>%
    dplyr::select(-.data$period) %>%
    tidyr::pivot_wider(id_cols = "census_section",
                       names_from = "indicadores_demograficos",
                       values_from = "total") %>%
    janitor::clean_names()
}

#' Census-section income / Gini indicators (INE tables 30896 / 37686), wide.
#'
#' Both INE "renta media" tables share the same layout, so this single reader
#' builds both `bcn_income` (30896) and `bcn_gini` (37686).
#' @param renta_file Path to the raw semicolon-delimited renta CSV.
#' @return tibble keyed by `census_section`.
make_bcn_renta_wide <- function(renta_file) {
  readr::read_delim(renta_file, delim = ";", escape_double = FALSE,
                    trim_ws = TRUE, na = ".", show_col_types = FALSE) %>%
    janitor::clean_names() %>%
    dplyr::filter(stringr::str_detect(.data$municipalities, "Barcelona"),
                  stringr::str_detect(.data$municipalities, "secci\u00f3n")) %>%
    tidyr::separate(.data$municipalities, into = c(NA, NA, NA, "census_section"), sep = " ") %>%
    dplyr::filter(.data$period == 2017) %>%
    dplyr::select(-.data$period) %>%
    tidyr::pivot_wider(id_cols = "census_section",
                       names_from = "indicadores_de_renta_media",
                       values_from = "total") %>%
    janitor::clean_names()
}

#' Replace the lattice's population-density column with the value in `bcn_map_pop`, joined by census
#' section (DISTRICTE + SEC_CENS).
#'
#' The 20 m and 100 m prediction lattices are ready-made files whose `pop_density` is in
#' persons per m2. The pseudoabsence
#' placement and the sampling-effort predictions rename that column to `popd`, the covariate of the
#' effort model, which was trained in persons per hectare. This puts the lattice
#' on the model's unit without rebuilding the files; every section of the lattice must be found in the map.
#' @param points sf or data.frame of lattice points with DISTRICTE and SEC_CENS.
#' @param bcn_map_pop target `bcn_map_pop` (sf with SECCIO_CENSAL and pop_density per hectare).
#' @return `points` with `pop_density` replaced (and `pop_density_source` = "bcn_map_pop_per_ha").
fix_prediction_points_pop_density <- function(points, bcn_map_pop) {
  m <- sf::st_drop_geometry(bcn_map_pop)
  stopifnot(all(c("SECCIO_CENSAL", "pop_density") %in% names(m)),
            all(c("DISTRICTE", "SEC_CENS") %in% names(points)))
  key <- paste0(as.character(points$DISTRICTE), as.character(points$SEC_CENS))
  idx <- match(key, as.character(m$SECCIO_CENSAL))
  miss <- sum(is.na(idx) & !is.na(points$DISTRICTE) & !is.na(points$SEC_CENS))
  if (miss > 0) stop("fix_prediction_points_pop_density(): ", miss, " lattice points have a census section not in bcn_map_pop")
  points$pop_density <- m$pop_density[idx]
  points$pop_density_source <- "bcn_map_pop_per_ha"
  points
}
