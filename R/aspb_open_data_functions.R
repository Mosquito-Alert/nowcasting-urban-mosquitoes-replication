# ============================================================================
# Open-data release of the ASPB risk zones (the comparison layer of the article).
#
# The agency's condition for publication: the layer may be made public provided only the
# risk-zone information is left; the rest must be omitted. The release therefore holds, for each risk zone, its
# polygon, the year for which it was designated and a running number within the year, and nothing else. Left
# out: the zones' names and the agency's internal ids and codes. Every feature of the agency's layers is a risk
# zone and is released, as every one is analysed in the article (aspb_risk_zones_only()).
#
# Used by no target: scripts/make_aspb_open_zones.R builds the package from the deliveries in
# data/aspb_risk_zones/ (not public), and needs no pipeline store.
# ============================================================================

#' The risk zones for release: polygon, year and a running number, nothing else.
#' @param aspb_zones_all load_aspb_zones() output (target `aspb_zones_all`): every feature of every delivery.
#' @return sf with `year` (integer), `zone_id` (integer, 1..n within the year, in the order of the delivery)
#'   and the geometry, in the CRS of the deliveries.
make_aspb_open_zones <- function(aspb_zones_all) {
  z <- aspb_zones_all[order(aspb_zones_all$year, aspb_zones_all$zid), ]
  sf::st_sf(year = as.integer(z$year),
            zone_id = as.integer(stats::ave(seq_len(nrow(z)), z$year, FUN = seq_along)),
            geometry = sf::st_geometry(z))
}

#' Which released zone is which feature of the deliveries (not for release: it holds the names and codes).
#' @inheritParams make_aspb_open_zones
#' @return data.frame(year, zone_id, zid, name, code, type, source_file), one row per released zone.
aspb_open_zones_crosswalk <- function(aspb_zones_all) {
  z <- sf::st_drop_geometry(aspb_zones_all); z <- z[order(z$year, z$zid), ]
  data.frame(year = as.integer(z$year), zone_id = as.integer(stats::ave(seq_len(nrow(z)), z$year, FUN = seq_along)),
             zid = z$zid, name = z$name, code = z$code, type = z$type, source_file = z$source_file,
             stringsAsFactors = FALSE)
}

#' Stop unless a layer for release holds risk-zone information only.
#'
#' The columns are exactly `year`, `zone_id` and the geometry; there is one feature per feature of the
#' deliveries, in their order, with its outline where the agency drew it (boundaries compared by Hausdorff
#' distance, so that a copy in another CRS can be checked too); every geometry is a valid (multi)polygon.
#' @param open make_aspb_open_zones() output (or a released file read back, in any CRS).
#' @param tol Largest distance (m) by which an outline may differ from the delivery's.
#' @inheritParams make_aspb_open_zones
#' @return `TRUE`, invisibly, with the largest difference found (m) as attribute `max_shift_m`; an error otherwise.
check_aspb_open_zones <- function(open, aspb_zones_all, tol = 0.05) {
  att <- setdiff(names(open), attr(open, "sf_column"))
  if (!identical(att, c("year", "zone_id")))
    stop("check_aspb_open_zones(): the release may hold `year` and `zone_id` only; found: ", paste(att, collapse = ", "))
  src <- aspb_zones_all[order(aspb_zones_all$year, aspb_zones_all$zid), ]
  if (nrow(open) != nrow(src)) stop("check_aspb_open_zones(): ", nrow(open), " features released, ", nrow(src), " zones in the deliveries")
  if (!identical(as.integer(open$year), as.integer(src$year))) stop("check_aspb_open_zones(): years differ from the deliveries'")
  if (anyDuplicated(paste(open$year, open$zone_id))) stop("check_aspb_open_zones(): zone_id repeats within a year")
  gt <- as.character(sf::st_geometry_type(open))
  if (!all(gt %in% c("POLYGON", "MULTIPOLYGON")) || !all(sf::st_is_valid(open)))
    stop("check_aspb_open_zones(): invalid or non-polygon geometry in the release")
  g <- sf::st_geometry(open); if (sf::st_crs(g) != sf::st_crs(src)) g <- sf::st_transform(g, sf::st_crs(src))
  outline <- function(x) sf::st_boundary(sf::st_geometry(x))
  shift <- as.numeric(sf::st_distance(outline(g), outline(src), by_element = TRUE, which = "Hausdorff"))
  if (any(shift > tol)) stop("check_aspb_open_zones(): ", sum(shift > tol), " geometries differ from the deliveries'")
  invisible(structure(TRUE, max_shift_m = max(shift)))
}

#' Write the risk zones as a data package: GeoPackage, datapackage.json and README.
#'
#' The GeoPackage keeps the CRS of the deliveries (ETRS89 / UTM zone 31N, EPSG:25831) and their geometries as
#' they are. No copy in longitude and latitude is written: some outlines have repeated vertices, which are valid
#' on the plane but are refused as degenerate by spherical-geometry libraries once transformed. The raw
#' deliveries enter the provenance block by name and sha256 only.
#' @param open make_aspb_open_zones() output.
#' @param dir Output directory (created).
#' @param version Package version string.
#' @param raw_files Paths of the delivery files read (names and sha256 are recorded, never content).
#' @param article Title of the article the layer is used in.
#' @return The directory, invisibly.
write_aspb_open_zones_package <- function(open, dir, version = "1.0.0", raw_files = character(),
                                          article = "Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making") {
  att <- setdiff(names(open), attr(open, "sf_column"))
  if (!identical(att, c("year", "zone_id"))) stop("write_aspb_open_zones_package(): the release may hold `year` and `zone_id` only")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  yrs <- range(open$year); stem <- sprintf("aspb_risk_zones_%d_%d", yrs[1], yrs[2])
  gpkg <- file.path(dir, paste0(stem, ".gpkg"))
  sf::st_write(open, gpkg, layer = "aspb_risk_zones", delete_dsn = TRUE, quiet = TRUE)
  crs <- sf::st_crs(open); n_year <- table(open$year)
  area_ha <- as.numeric(sf::st_area(open)) / 1e4
  sha <- function(p) digest::digest(p, algo = "sha256", file = TRUE)
  fields <- list(list(name = "year", type = "integer", description = "Year for which the zone was designated. The agency draws each year's zones before the season, on information from the preceding year."),
                 list(name = "zone_id", type = "integer", description = "Running number of the zone within its year (1..n). It only identifies the feature in this file: the same number in two years does not denote the same place."))
  res <- function(p, format, mediatype, crs_txt) list(name = sub("[.]", "_", basename(p)), path = basename(p), format = format, mediatype = mediatype,
                                                      bytes = file.size(p), hash = paste0("sha256:", sha(p)), crs = crs_txt, features = nrow(open),
                                                      schema = list(fields = fields))
  description <- paste(
    "Mosquito risk zones designated by the Barcelona Public Health Agency (Agencia de Salut Publica de Barcelona, ASPB) for each year from",
    sprintf("%d to %d (%d polygons), as used as an external point of comparison in '%s'.", yrs[1], yrs[2], nrow(open), article),
    "Each feature is one zone: its polygon, the year for which it was designated and a running number. At the agency's request the layer",
    "holds the risk-zone information only: zone names and the agency's internal codes are not included.")
  pkg <- list(
    profile = "data-package", name = "aspb-mosquito-risk-zones-barcelona",
    title = sprintf("Mosquito risk zones designated by the Barcelona Public Health Agency (ASPB), %d-%d", yrs[1], yrs[2]),
    description = description, version = version, created = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    licenses = list(list(name = "CC-BY-NC-ND-4.0", title = "Creative Commons Attribution-NonCommercial-NoDerivatives 4.0", path = "https://creativecommons.org/licenses/by-nc-nd/4.0/")),
    sources = list(list(title = "Agencia de Salut Publica de Barcelona (ASPB): yearly risk-zone layers (working files, not public)")),
    resources = list(res(gpkg, "gpkg", "application/geopackage+sqlite3", sprintf("EPSG:%s (%s)", crs$epsg, crs$Name))),
    provenance = list(
      generated_by = "scripts/make_aspb_open_zones.R (load_aspb_zones -> make_aspb_open_zones -> check_aspb_open_zones -> write_aspb_open_zones_package)",
      code_repository = "https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication",
      raw_files = lapply(sort(raw_files), function(p) list(name = basename(p), bytes = file.size(p), sha256 = sha(p))),
      zones_per_year = as.list(stats::setNames(as.integer(n_year), names(n_year))),
      note = "Geometries are those of the agency's layers, unchanged. tests/testthat/test-aspb-open-zones.R asserts that the release holds year, zone_id and geometry only."))
  jsonlite::write_json(pkg, file.path(dir, "datapackage.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  readme <- c(
    sprintf("# Mosquito risk zones designated by the Barcelona Public Health Agency (ASPB), %d-%d", yrs[1], yrs[2]), "",
    sprintf("The mosquito risk zones that the Barcelona Public Health Agency (Agencia de Salut Publica de Barcelona, ASPB) designated for each year from %d to %d: %d polygons.", yrs[1], yrs[2], nrow(open)),
    sprintf("They are the layer against which the model estimates are compared in '%s'; they enter none of the article's models.", article), "",
    "Like many local public health agencies confronting vector mosquitoes, the ASPB starts each year by drawing a map of high-risk",
    "zones on which to focus its surveillance and control for the season. The zones are drawn on information from the preceding year:",
    "entomological information from the agency's field surveillance and inspections, complaints received from residents, observations",
    "transmitted through Mosquito Alert, epidemiological and arbovirus surveillance, and the presence of vulnerable populations and",
    "sensitive sites. They express the agency's assessment of potential disease-transmission risk arising from the confluence of human",
    "and mosquito activity. They are not a map of mosquito abundance, and they should not be read as one.", "",
    sprintf("Version %s, created %s by `scripts/make_aspb_open_zones.R` of the replication code (%s).", version,
            substr(pkg$created, 1, 10), pkg$provenance$code_repository), "",
    "## Files", "",
    "| file | content |", "|---|---|",
    sprintf("| `%s` | The zones as a GeoPackage, layer `aspb_risk_zones`, in the coordinate reference system of the agency's layers (%s, EPSG:%s; metres). It opens in QGIS, in R (`sf::st_read()`) and in Python (`geopandas.read_file()`). |", basename(gpkg), crs$Name, crs$epsg),
    "| `datapackage.json` | Machine-readable description: fields, licence, file checksums, provenance. |", "",
    "## Fields", "",
    "| field | type | description |", "|---|---|---|",
    vapply(fields, function(x) sprintf("| %s | %s | %s |", x$name, x$type, x$description), character(1)),
    "| geometry | multipolygon | Outline of the zone. A zone can consist of several parts. |", "",
    "## Zones per year", "",
    "| year | zones | total area (ha) | median area (ha) |", "|---|---|---|---|",
    vapply(names(n_year), function(y) sprintf("| %s | %d | %.0f | %.2f |", y, as.integer(n_year[[y]]),
                                              sum(area_ha[open$year == as.integer(y)]), stats::median(area_ha[open$year == as.integer(y)])), character(1)), "",
    "Many zones keep the same outline from one year to the next, so the same polygon can appear under several years.", "",
    "## What is not included", "",
    "At the agency's request this release holds the risk-zone information only. The names of the zones and the agency's internal",
    "identifiers and codes are left out. Every zone of the agency's layers is included, and the geometries are the agency's, unchanged.", "",
    "## Licence and citation", "",
    "Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International (CC BY-NC-ND 4.0). The zones are the work of the Agencia de Salut Publica de Barcelona.",
    "Please cite this dataset (see its Zenodo record for the DOI) and the article.")
  writeLines(readme, file.path(dir, "README.md"))
  invisible(dir)
}
