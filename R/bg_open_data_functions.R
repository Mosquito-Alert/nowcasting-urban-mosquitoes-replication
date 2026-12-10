# ============================================================================
# Open-data release of the BG-trap collections (Frictionless Data Package)
# ----------------------------------------------------------------------------
# The field team's workbooks (data/raw/bg_trap_data, not public) are read by
# make_bg_raw_combined(), which is tested for its handling of zero-catch
# collections (they must be kept). This file turns that reader's
# output into the table we publish -- one row per collection, no coordinates
# (the article withholds exact trap locations: some traps sat in private
# spaces) -- writes it as a Frictionless Data Package with a table schema and a
# provenance block (raw-file checksums, reader function), and
# reads it back so the pipeline can start from the open table instead of the
# workbooks (`NOWCAST_BG_SOURCE=open`). check_bg_open_against_raw() is the
# invariant used by tests/testthat/test-bg-open-data.R: the released table must
# reproduce the raw reader collection for collection.
# ============================================================================

#' Collection-level open table from the raw reader output.
#'
#' @param bg_raw_combined Output of make_bg_raw_combined() (one row per
#'   collection; has latitude/longitude, which are not carried into the output).
#' @param car_grid sf of the 400 m hexagons (target `car_grid`) -- used only to
#'   assign each trap its hexagon id; NULL leaves `grid_id_400m` empty.
#' @param bg_wrangled Optional target `bg_wrangled` (spatially enriched
#'   collections) from which per-collection land cover (`code_2018`),
#'   neighbourhood (`BARRI`) and distance to the nearest private green space are
#'   copied; NULL leaves those columns empty. Trap-level values are filled from
#'   the same trap's other collections when a collection is missing.
#' @return data.table, one row per collection, sorted by end date and trap.
make_bg_open_collections <- function(bg_raw_combined, car_grid = NULL, bg_wrangled = NULL) {
  b <- data.table::as.data.table(bg_raw_combined)
  need <- c("trap_name", "trap_name_lon_lat", "date", "start_date", "trapping_effort", "females",
            "comments_classification", "latitude", "longitude", "TigacellID")
  miss <- setdiff(need, names(b))
  if (length(miss)) stop("make_bg_open_collections(): missing columns: ", paste(miss, collapse = ", "))
  b[, trap_id := as.character(trap_name)]
  b[, end_date := as.Date(date)]
  b[, start_date := as.Date(start_date)]
  b[, collection_id := sprintf("%s_%s", trap_id, format(end_date, "%Y%m%d"))]
  if (anyDuplicated(b$collection_id)) {
    dup <- b[duplicated(collection_id), unique(collection_id)]
    stop("make_bg_open_collections(): duplicated collection ids (trap x end date): ", paste(head(dup, 5), collapse = ", "))
  }
  # trap status: the workbooks carry free text; publish a code, not the text
  st <- if ("trap_status" %in% names(b)) as.character(b$trap_status) else NA_character_
  b[, trap_status := data.table::fifelse(is.na(st), NA_character_,
                       data.table::fifelse(trimws(st) == "Good", "good", "issue"))]
  # hexagon id from the trap point (coordinates are used here and then dropped)
  b[, grid_id_400m := NA_character_]
  if (!is.null(car_grid)) {
    locs <- unique(b[!is.na(longitude) & !is.na(latitude), .(trap_name_lon_lat, longitude, latitude)])
    pts <- sf::st_as_sf(as.data.frame(locs), coords = c("longitude", "latitude"), crs = 4326)
    cg <- sf::st_transform(car_grid, 4326)
    old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    j <- sf::st_join(pts, cg["grid_ID"], join = sf::st_within, left = TRUE)
    j <- data.table::as.data.table(sf::st_drop_geometry(j))[, .(trap_name_lon_lat, grid_ID = as.character(grid_ID))]
    j <- j[!duplicated(trap_name_lon_lat)]
    b[j, grid_id_400m := i.grid_ID, on = "trap_name_lon_lat"]
  }
  # neighbourhood, land cover at the point, distance to private green (from the enriched target)
  b[, `:=`(neighbourhood = NA_character_, landcover_ua_code = NA_character_, dist_private_green_m = NA_real_)]
  if (!is.null(bg_wrangled)) {
    w <- data.table::as.data.table(bg_wrangled)
    keep <- intersect(c("trap_name_lon_lat", "date", "BARRI", "code_2018", "dist_nearest_private_green"), names(w))
    w <- unique(w[, ..keep])[, date := as.Date(date)]
    if ("code_2018" %in% names(w)) {            # per collection (the edition can depend on the date)
      b[w, landcover_ua_code := as.character(i.code_2018), on = c("trap_name_lon_lat", end_date = "date")]
    }
    modal <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA else names(sort(table(x), decreasing = TRUE))[1] }
    tl <- w[, .(BARRI_loc = if ("BARRI" %in% names(w)) modal(BARRI) else NA_character_,
                lc_loc = if ("code_2018" %in% names(w)) modal(code_2018) else NA_character_,
                dist_loc = if ("dist_nearest_private_green" %in% names(w)) stats::median(dist_nearest_private_green, na.rm = TRUE) else NA_real_),
            by = trap_name_lon_lat]
    b[tl, `:=`(neighbourhood = i.BARRI_loc,
               landcover_ua_code = data.table::fifelse(is.na(landcover_ua_code), i.lc_loc, landcover_ua_code),
               dist_private_green_m = round(i.dist_loc)), on = "trap_name_lon_lat"]
  }
  out <- b[, .(collection_id, trap_id, start_date, end_date,
               trapping_effort_days = as.numeric(trapping_effort),
               females_albopictus = as.integer(round(females)),
               quality_class = as.integer(comments_classification),
               trap_status,
               trap_type = if ("trap_type_simplified" %in% names(b)) as.character(trap_type_simplified) else NA_character_,
               has_lure = if ("has_lure" %in% names(b)) as.logical(has_lure) else NA,
               has_co2 = if ("has_CO2" %in% names(b)) as.logical(has_CO2) else NA,
               land_use = if ("land_use_simple" %in% names(b)) as.character(land_use_simple) else NA_character_,
               source_year = if ("year_src" %in% names(b)) as.integer(year_src) else NA_integer_,
               cell_025deg = as.character(TigacellID),
               grid_id_400m, neighbourhood, landcover_ua_code, dist_private_green_m)]
  data.table::setorder(out, end_date, trap_id)
  out[]
}

#' Table schema (Frictionless Table Schema) for bg_collections.csv.
#' @keywords internal
.bg_open_schema <- function() {
  f <- function(name, type, description, ...) c(list(name = name, type = type, description = description), list(...))
  list(fields = list(
    f("collection_id", "string", "Unique id: trap_id and end date (YYYYMMDD).", constraints = list(required = TRUE, unique = TRUE)),
    f("trap_id", "string", "Trap code as used by the field team (not a location).", constraints = list(required = TRUE)),
    f("start_date", "date", "Date the trap was set (deployment start).", format = "default"),
    f("end_date", "date", "Date the catch was collected (deployment end).", format = "default", constraints = list(required = TRUE)),
    f("trapping_effort_days", "number", "Days the trap ran between setting and collection (trapping effort).", constraints = list(minimum = 0)),
    f("females_albopictus", "integer", "Female Aedes albopictus counted in the catch; 0 when the collection caught none of this species.", constraints = list(required = TRUE, minimum = 0)),
    f("quality_class", "integer", "Field team's quality classification of the collection (2, 3 or 4 = usable; collections classified 1 are not included)."),
    f("trap_status", "string", "'good' when the field team recorded no problem with the trap during the deployment; 'issue' when they recorded one (for example a disconnected or fallen trap); empty when not recorded (2018).", constraints = list(enum = list("good", "issue"))),
    f("trap_type", "string", "Trap model (simplified)."),
    f("has_lure", "boolean", "BG-Lure attractant used."),
    f("has_co2", "boolean", "CO2 used."),
    f("land_use", "string", "Field team's land-use label at the trap site (simplified)."),
    f("source_year", "integer", "Year of the source workbook."),
    f("cell_025deg", "string", "0.025-degree sampling cell (lon_lat of the cell's lower-left corner), the resolution at which Mosquito Alert publishes sampling effort."),
    f("grid_id_400m", "string", "Id of the 400 m hexagonal grid cell containing the trap (the Mosquito Alert model's spatial unit). Exact coordinates are not released."),
    f("neighbourhood", "string", "Code of the Barcelona neighbourhood (barri) containing the trap, as in the city cartography."),
    f("landcover_ua_code", "string", "Urban Atlas land-cover code at the trap point (edition chosen by collection date)."),
    f("dist_private_green_m", "number", "Distance (m) from the trap to the nearest private green space, rounded to 1 m.")
  ), primaryKey = "collection_id", missingValues = list(""))
}

#' Write the open table as a Frictionless Data Package.
#'
#' @param tbl Output of make_bg_open_collections().
#' @param dir Output directory (created).
#' @param raw_dir Directory of the raw workbooks; their names and sha256 go into
#'   the provenance block (never their content).
#' @param version Package version string (e.g. "1.0.0").
#' @return The directory, invisibly.
write_bg_open_data_package <- function(tbl, dir, raw_dir = NULL, version = "1.0.0") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tbl <- data.table::as.data.table(tbl)
  sch <- .bg_open_schema()
  fields <- vapply(sch$fields, function(x) x$name, character(1))
  miss <- setdiff(fields, names(tbl)); if (length(miss)) stop("write_bg_open_data_package(): table lacks ", paste(miss, collapse = ", "))
  out <- data.table::copy(tbl)[, ..fields]
  for (d in c("start_date", "end_date")) out[[d]] <- format(as.Date(out[[d]]), "%Y-%m-%d")
  data.table::fwrite(out, file.path(dir, "bg_collections.csv"), na = "", dateTimeAs = "ISO")
  raw_files <- list()
  if (!is.null(raw_dir) && dir.exists(raw_dir)) {
    fs <- sort(list.files(raw_dir, pattern = "\\.(xlsx|csv)$", full.names = TRUE))
    raw_files <- lapply(fs, function(p) list(name = basename(p), bytes = file.size(p),
                                             sha256 = digest::digest(p, algo = "sha256", file = TRUE)))
  }
  pkg <- list(
    profile = "tabular-data-package",
    name = "bcn-bg-trap-collections",
    title = "BG-Sentinel trap collections of Aedes albopictus females, Barcelona, 2018 onward",
    description = paste(
      "One row per trap collection (deployment) of the BG-Sentinel adult mosquito traps run in Barcelona in",
      "collaboration with the Barcelona Public Health Agency (ASPB), as used in 'Nowcasting, Hindcasting, and Forecasting",
      "Urban Vector Mosquitoes for Public Health Decision-Making'.",
      "Counts are female Aedes albopictus; collections that caught none are present with",
      "a count of 0. Exact trap locations are not released (some traps were hosted in private spaces);",
      "each trap carries its 400 m grid cell, 0.025-degree sampling cell and neighbourhood instead."),
    version = version,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    licenses = list(list(name = "CC-BY-4.0", title = "Creative Commons Attribution 4.0", path = "https://creativecommons.org/licenses/by/4.0/")),
    sources = list(list(title = "Field workbooks of the BG-Sentinel trapping in Barcelona (not public)")),
    resources = list(list(
      name = "bg_collections", path = "bg_collections.csv", profile = "tabular-data-resource",
      format = "csv", mediatype = "text/csv", encoding = "utf-8",
      dialect = list(delimiter = ",", header = TRUE),
      schema = sch, rows = nrow(out))),
    provenance = list(
      generated_by = "scripts/make_bg_open_data.R (make_bg_raw_combined -> make_bg_open_collections -> write_bg_open_data_package)",
      code_repository = "https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication",
      raw_files = raw_files,
      note = "Row counts, per-trap-year female totals, zero shares and effort quantiles of this table are asserted equal to the raw reader's output by tests/testthat/test-bg-open-data.R."))
  jsonlite::write_json(pkg, file.path(dir, "datapackage.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  readme <- c("# BG-trap collections, Barcelona (open data)", "",
    pkg$description, "",
    sprintf("Version %s. The data file was created on %s by `scripts/make_bg_open_data.R` of the replication code (%s).", version,
            substr(pkg$created, 1, 10), pkg$provenance$code_repository), "",
    "Files: `bg_collections.csv` (the table), `datapackage.json` (Frictionless Data Package: schema, licence, provenance with raw-file checksums).", "",
    frictionless_loading_section(c(collections = "bg_collections"), note = "In pandas the table is indexed by `collection_id`."), "",
    "## Fields", "",
    "| field | type | description |", "|---|---|---|",
    vapply(sch$fields, function(x) sprintf("| %s | %s | %s |", x$name, x$type, x$description), character(1)), "",
    "## Verifying against the raw workbooks", "",
    "Anyone holding the raw workbooks can rebuild this table with `make_bg_raw_combined()` and",
    "`make_bg_open_collections()` from the replication code and run `tests/testthat/test-bg-open-data.R`,",
    "which asserts the two agree collection for collection. The sha256 of each raw file used is recorded",
    "in `datapackage.json` under `provenance.raw_files`.")
  writeLines(readme, file.path(dir, "README.md"))
  invisible(dir)
}

#' Read the open table back (types as in the schema).
#' @param dir Package directory (contains bg_collections.csv).
#' @return data.table with the same columns/types as make_bg_open_collections().
read_bg_open_collections <- function(dir) {
  p <- file.path(dir, "bg_collections.csv")
  if (!file.exists(p)) stop("read_bg_open_collections(): no bg_collections.csv in ", dir)
  x <- data.table::fread(p, na.strings = c("", "NA"), colClasses = list(
    character = c("collection_id", "trap_id", "trap_status", "trap_type", "land_use", "cell_025deg",
                  "grid_id_400m", "neighbourhood", "landcover_ua_code"),
    integer = c("females_albopictus", "quality_class", "source_year"),
    numeric = c("trapping_effort_days", "dist_private_green_m"),
    logical = c("has_lure", "has_co2")))
  x[, start_date := as.Date(start_date)][, end_date := as.Date(end_date)]
  data.table::setorder(x, end_date, trap_id)
  x[]
}

#' Invariants between the open table and the raw reader output.
#'
#' @param open_tbl make_bg_open_collections() output or read_bg_open_collections() output.
#' @param bg_raw_combined make_bg_raw_combined() output.
#' @return list(ok = logical, by_year = data.table of both sides, mismatches = character).
check_bg_open_against_raw <- function(open_tbl, bg_raw_combined) {
  o <- data.table::as.data.table(open_tbl); r <- data.table::as.data.table(bg_raw_combined)
  r[, `:=`(trap_id = as.character(trap_name), end_date = as.Date(date))]
  r[, collection_id := sprintf("%s_%s", trap_id, format(end_date, "%Y%m%d"))]
  m <- character(0)
  if (nrow(o) != nrow(r)) m <- c(m, sprintf("row count %d vs raw %d", nrow(o), nrow(r)))
  if (!setequal(o$collection_id, r$collection_id)) m <- c(m, "collection ids differ")
  j <- merge(o[, .(collection_id, females_albopictus, trapping_effort_days)],
             r[, .(collection_id, females = as.integer(round(females)), effort = as.numeric(trapping_effort))], by = "collection_id")
  if (nrow(j)) {
    if (!isTRUE(all.equal(j$females_albopictus, j$females))) m <- c(m, "female counts differ")
    if (!isTRUE(all.equal(j$trapping_effort_days, j$effort))) m <- c(m, "trapping effort differs")
  }
  by_year <- merge(
    o[, .(rows_open = .N, females_open = sum(females_albopictus), zero_share_open = round(mean(females_albopictus == 0), 4)), by = .(year = data.table::year(end_date))],
    r[, .(rows_raw = .N, females_raw = sum(round(females)), zero_share_raw = round(mean(round(females) == 0), 4)), by = .(year = data.table::year(end_date))],
    by = "year", all = TRUE)[order(year)]
  list(ok = !length(m), by_year = by_year, mismatches = m)
}
