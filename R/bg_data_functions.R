## Preparing the BG trap collections. make_bg_raw_combined() reads the field
## workbooks of each year into one table with one row per collection;
## make_bg_with_weather() adds the weather of each deployment;
## make_bg_with_spatial() adds the spatial covariates of each trap (land cover,
## neighbourhood, census data, distance to private green space, hexagon of the
## Mosquito Alert model) and the winter pseudo-zero rows.
##
## The pipeline's targets bg_raw_combined, bg_raw_weather and bg_wrangled call
## the three in turn. The workbooks are expected in data/raw/bg_trap_data/ and
## are not public (see docs/data-inputs.md); R/bg_open_data_functions.R turns
## the combined table into the published dataset of collections.

#' Round a number down to the nearest multiple of `cell_mask`.
round_down <- function(x, cell_mask) floor(x / cell_mask) * cell_mask

#' Collapse species-level BG rows to one row per collection.
#'
#' The AIM-COST sheets have one row per species caught in a given
#' (trap, end_date). A collection that caught Aedes albopictus, Culex and
#' Culiseta is three rows; a collection that caught nothing is a single row with
#' no species. So "the albopictus rows" and "the collections" are different
#' sets of rows, and selecting the former first would lose every empty trap.
#'
#' Kept apart from `.read_bg_xlsx()` so that the rule can be tested without an
#' Excel file; see tests/testthat/test-bg-collections.R.
#'
#' @param d data.table of raw sheet rows, one per species caught per
#'   (trap_name, end_date), with `date` and numeric `comments_classification`
#'   already derived.
#' @return data.table, one row per collection, `females` = Ae. albopictus
#'   females (0 when the collection caught none), quality-gated on
#'   `comments_classification > 1` (a collection without a classification does
#'   not pass).
.collapse_bg_collections <- function(d) {
  d <- data.table::as.data.table(d)
  for (.col in c("trap_type", "land_use", "trap_status"))
    if (!.col %in% names(d)) d[, (.col) := NA_character_]
  # First non-missing value, keeping the column's type when all are missing
  # (x[[1]] is a typed NA; a bare NA would be logical and break the binding of
  # the groups).
  .first <- function(x) { y <- x[!is.na(x)]; if (length(y)) y[[1]] else x[[1]] }
  out <- d[, .(date = .first(date),
               trapping_effort = suppressWarnings(as.numeric(.first(trapping_effort))),
               latitude  = suppressWarnings(as.numeric(.first(latitude))),
               longitude = suppressWarnings(as.numeric(.first(longitude))),
               # species %in% (not ==), so that a row with no species selects
               # nothing instead of an NA
               females = sum(suppressWarnings(as.numeric(females))[
                 species %in% "Aedes albopictus"], na.rm = TRUE),
               comments_classification = suppressWarnings(as.numeric(.first(comments_classification))),
               trap_type   = as.character(.first(trap_type)),
               land_use    = as.character(.first(land_use)),
               trap_status = as.character(.first(trap_status))),
           by = .(trap_name, .end_date = end_date)]
  out[, .end_date := NULL]
  out[comments_classification > 1]
}

#' Read one BG workbook (xlsx, AIM-COST recording sheet; with `skip = 3` the
#' column names are on the fourth row).
#'
#' @return data.table with one row per collection, not per species row,
#'   holding date, trapping_effort, trap_name, latitude, longitude, females
#'   (Aedes albopictus females, 0 if the collection caught none),
#'   comments_classification, trap_type, land_use and trap_status. Collections
#'   failing the quality gate (comments_classification <= 1) are dropped.
.read_bg_xlsx <- function(path, sheet, skip = 3) {
  d <- suppressMessages(janitor::clean_names(
    readxl::read_excel(path, sheet = sheet, skip = skip)
  ))
  setDT(d)
  # Drop rows that are not collections: rows without a trap name, and rows that
  # repeat the header.
  if ("trap_name" %in% names(d))
    d <- d[!is.na(trap_name) & !grepl("^trap[_ ]?name", tolower(trap_name))]
  # A collection is dated by the day its catch was collected (end_date).
  d[, date := tryCatch(lubridate::as_date(end_date), error = function(e) NA_Date_)]
  # comments_classification as a number (an entry that is not a number becomes NA).
  d[, comments_classification := suppressWarnings(as.numeric(comments_classification))]
  # Aggregate to the collection first, then take the Ae. albopictus females.
  #
  # These sheets hold one row per species caught per (trap, end_date): a
  # collection that caught no Ae. albopictus appears either as rows of other
  # species only (Culex, Culiseta) or as a single row with no species. Selecting
  # the albopictus rows before aggregating would delete every such collection
  # (497 of the 1702 collections in the 2020-2025 workbooks, 431 of them with a
  # "Good" trap status) and leave the BG trap model a sample without its empty
  # traps. Aggregating first keeps them, with females = 0.
  #
  # comments_classification and trap_status are properties of the collection:
  # they are constant across its species rows (on the 2021 sheet, 2 of 641
  # collections vary in the classification and none in the status). The quality
  # gate (classification above 1) is therefore applied once per collection, not
  # once per species row.
  if ("species" %in% names(d)) {
    d <- .collapse_bg_collections(d)
  } else {
    keep <- intersect(c("date","trapping_effort","trap_name","latitude","longitude",
                        "females","comments_classification"), names(d))
    d <- d[, ..keep]
    d[, trap_type := NA_character_][, land_use := NA_character_][, trap_status := NA_character_]
  }
  d[is.na(females), females := 0]
  d
}

#' Read the 2018 CSV, which has its own format: one row per collection, columns
#' with Catalan names that are found by pattern (Parany, the trap; inici and
#' final, the start and end of the deployment; femelles, the females), projected
#' coordinates, and no trap type, land use or trap status.
#'
#' @param path_csv Path of the CSV.
#' @param path_coord_xlsx Not used.
#' @return data.table with the columns of `.read_bg_xlsx()`, one row per
#'   collection that passes the quality gate.
.read_bg_2018 <- function(path_csv, path_coord_xlsx = NULL) {
  d <- suppressMessages(data.table::fread(path_csv, encoding = "Latin-1"))
  setnames(d, make.names(names(d), unique = TRUE))
  # The coordinates of one trap are set here (UTM zone 31N, EPSG:32631).
  d[get(names(d)[grep("Parany|parany", names(d))[1]]) == "Laberint d'Horta",
    c("x","y") := list(428716, 4587839)]
  # From UTM zone 31N (EPSG:32631) to WGS84.
  pts <- sf::st_as_sf(
    d[!is.na(x) & !is.na(y),
      .(trap_name = get(names(d)[grep("Parany|parany", names(d))[1]]), x, y)
    ][, .(x = mean(x, na.rm=TRUE), y = mean(y, na.rm=TRUE)), by = trap_name],  # one position per trap: the mean of its rows
    coords = c("x","y"), crs = 32631) |> sf::st_transform(4326)
  coords <- as.data.table(sf::st_coordinates(pts))
  coords[, trap_name := pts$trap_name]
  setnames(coords, c("X","Y"), c("longitude","latitude"))
  d_out <- d[, .(date = lubridate::mdy(get(names(d)[grep("final|Final", names(d))[1]])),
                  trapping_effort = suppressWarnings(as.numeric(
                    as.Date(get(names(d)[grep("final|Final", names(d))[1]]), format="%m/%d/%Y") -
                    as.Date(get(names(d)[grep("inici|Inici", names(d))[1]]), format="%m/%d/%Y"))),
                  trap_name_raw = get(names(d)[grep("Parany|parany", names(d))[1]]),
                  females = suppressWarnings(as.numeric(
                    get(names(d)[grep("femelles|albopictus.femelles", names(d))[1]]))),
                  comments_classification = suppressWarnings(as.numeric(
                    get(names(d)[grep("comments_classification", names(d))[1]]))))]
  # Same quality gate as the workbooks: the CSV's `comments_classification` is 1 on the 11
  # collections whose `Observations` text invalidates the sample (trap disconnected, unplugged
  # or dismantled; bag not collected; sample soaked or deteriorated), the meaning of class 1 in
  # the AIM-COST data-validity code. Of the file's 464 rows, 453 remain. Unlike in the
  # workbooks, a row without a classification is kept.
  d_out <- d_out[is.na(comments_classification) | comments_classification > 1]
  d_out <- merge(d_out, coords, by.x = "trap_name_raw", by.y = "trap_name", all.x = TRUE)
  # The 2018 traps are given identifiers of the form BG2018_<n>.
  lut <- d_out[, .(longitude = mean(longitude, na.rm=TRUE), latitude = mean(latitude, na.rm=TRUE)),
               by = trap_name_raw][, trap_name := paste0("BG2018_", seq_len(.N))]
  d_out <- merge(d_out, lut[, .(trap_name_raw, trap_name)], by = "trap_name_raw")[, trap_name_raw := NULL]
  d_out[, trap_type := NA_character_][, land_use := NA_character_][, trap_status := NA_character_]
  d_out[is.na(females), females := 0]
  d_out
}

#' Combine the BG files of all years into one data.table with the same columns:
#' one row per collection that passes the quality gate, has a date and
#' coordinates, and has a trapping effort below 100 days.
#' @param bg_trap_data_dir Directory containing the raw xlsx/csv files. The
#'   pipeline's target `bg_raw_combined` passes `data/raw/bg_trap_data`.
#' @return data.table with, for each collection, the end date (`date`), the
#'   start date, the trapping effort in days (at least 1), the count of
#'   Ae. albopictus females, the trap's name and coordinates, its 0.025-degree
#'   sampling cell (`TigacellID`), the simplified trap type and land use, and
#'   the year of the source file (`year_src`).
make_bg_raw_combined <- function(bg_trap_data_dir = "data/bg_trap_data") {
  cell_mask <- 0.025   # degrees: the cells in which Mosquito Alert publishes sampling effort
  # ---- 2018 ----
  d2018 <- .read_bg_2018(file.path(bg_trap_data_dir, "Datos capturas BCN2018_vf.csv"))
  d2018[, year_src := 2018L]
  # ---- 2020 ----
  d2020 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir, "BCN_BGs_AIMCOST_Surveilance2020_Data report sheet_V2_Dr3_2.xlsx"),
    sheet = "BGBData recording sheet AIMCOST")
  # Some 2020 rows have no coordinates: they take the median of their trap's
  # other rows.
  coords2020 <- d2020[!is.na(latitude) & !is.na(longitude),
    .(lat_fill = median(latitude, na.rm=TRUE), lon_fill = median(longitude, na.rm=TRUE)),
    by = trap_name]
  d2020 <- merge(d2020, coords2020, by = "trap_name", all.x = TRUE)
  d2020[is.na(latitude),  latitude  := lat_fill]
  d2020[is.na(longitude), longitude := lon_fill]
  d2020[, c("lat_fill","lon_fill") := NULL]
  d2020[, year_src := 2020L]
  # ---- 2021 ----
  d2021 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir, "BCN_BGs_5_send_15-12-21_6.xlsx"),
    sheet = "BGs_BCN_data")
  d2021[, year_src := 2021L]
  # ---- 2022 ----
  d2022 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir, "BCN_BGs_2022_3.xlsx"),
    sheet = "BCN_BGs_2022")
  d2022[, year_src := 2022L]
  # ---- 2023 ----
  d2023 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir,
      "BCN_BGs_AIMCOST_Surveilance2023_Data report sheet_sampling_effort_speciesdata3_sent.xlsx"),
    sheet = "BGBData recording sheet AIM")
  d2023[, year_src := 2023L]
  # ---- 2024 ----
  # In this workbook the recorded effort equals end date minus start date on all
  # 131 dated rows. One sample (traps A_SP_BCN_121/122) lost its label and has
  # no date: its 3 Ae. albopictus females are dropped, and the following
  # interval of A_SP_BCN_122 (2024-09-18 to 2024-10-07, 19 days) spans two
  # collection cycles as a result.
  d2024 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir, "new_bg_data_2026_08_20", "BCN_BGs_2024-2.xlsx"),
    sheet = "BCN_BGs_2024")
  # Guard on the raw efforts of 2024, which run from 0 to 19 days: an effort
  # column read as spreadsheet date serials would hold values near 45,000. Zero
  # is a legitimate raw value (first-deployment and same-day rows); those rows
  # are floored to 1 day, or dropped for a missing date, in the combine step
  # below, so the lower bound here is 0. The check is made on the raw file,
  # before any cleaning, so that a corrupted column cannot be cleaned into
  # plausible values.
  stopifnot(all(d2024$trapping_effort >= 0 & d2024$trapping_effort <= 60, na.rm = TRUE))
  d2024[, year_src := 2024L]
  # ---- 2025 ----
  d2025 <- .read_bg_xlsx(
    file.path(bg_trap_data_dir, "new_bg_data_2026_08_20", "BCN_BGs_2025-2.xlsx"),
    sheet = "BCN_BGs_2025")
  d2025[, year_src := 2025L]
  # ---- combine ----
  keep_cols <- c("date","trapping_effort","trap_name","latitude","longitude",
                 "females","comments_classification","trap_type","land_use",
                 "trap_status","year_src")
  bg <- rbindlist(lapply(list(d2018, d2020, d2021, d2022, d2023, d2024, d2025),
                         function(d) d[, ..keep_cols]), fill = TRUE)
  # Trapping effort in days, floored at 1 (a missing effort also becomes 1).
  bg[, trapping_effort := pmax(suppressWarnings(as.numeric(trapping_effort)), 1, na.rm=TRUE)]
  bg <- bg[!is.na(date) & !is.na(latitude) & !is.na(longitude) & !is.na(females)]
  bg <- bg[trapping_effort < 100]  # drops 2 records with implausible efforts
  # The 0.025-degree sampling cell of each trap, named by its lower-left corner.
  bg[, masked_lon := round_down(longitude, cell_mask)]
  bg[, masked_lat := round_down(latitude, cell_mask)]
  bg[, TigacellID := paste(masked_lon, masked_lat, sep = "_")]
  bg[, start_date := date - trapping_effort]
  # A trap at a position: its name and its coordinates rounded to four decimals.
  bg[, trap_name_lon_lat := paste0(trap_name, "_", round(longitude, 4), "_", round(latitude, 4))]
  # Simplified trap type. In the raw files:
  #   2018 has no trap type;
  #   2020 has 91% missing, and the rest are "BG sentinel + BG lure7";
  #   2021-2023 are all "BG sentinel + BG lure7" (the Sentinel 1 type), apart
  #     from 16 "Mtego" (another trap model) in 2022;
  #   2025 introduces "BG sentinel2" (a newer variant) and "BG Mosquitaire".
  #
  # Three columns are derived:
  # 1. trap_type_simplified: every Sentinel variant (sentinel, sentinel2, ...) is "BG_Sentinel";
  #                          every Mosquitaire variant is "BG_Mosquitaire";
  #                          "Mtego" and any other type is "other";
  #                          a missing type is "missing".
  # 2. has_lure: TRUE if the type mentions "lure" or "mozzibait" (the kinds of
  #              lure are not distinguished); FALSE also where the type is missing.
  # 3. has_CO2: TRUE if the type mentions CO2; FALSE also where the type is missing.

  bg[, trap_type_simplified := fcase(
    is.na(trap_type), "missing",
    grepl("mosquitaire", trap_type, ignore.case=TRUE), "BG_Mosquitaire",
    grepl("sentinel", trap_type, ignore.case=TRUE), "BG_Sentinel",
    default = "other"
  )]
  
  bg[, has_lure := grepl("lure|mozzibait", trap_type, ignore.case=TRUE)]
  bg[, has_CO2 := grepl("CO2|co2", trap_type, ignore.case=TRUE)]

  # Simplified land use at the trap site. "suburban" is tested first because it
  # contains "urban".
  bg[, land_use_simple := fcase(
    grepl("suburban", land_use, ignore.case=TRUE), "suburban",
    grepl("urban", land_use, ignore.case=TRUE), "urban",
    !is.na(land_use), "other",
    default = NA_character_
  )]
  bg
}

#' Add weather covariates to the combined BG table: averages over each
#' collection's deployment (start_date to date), and rolling summaries looked up
#' at the collection date (with the ERA5-Land tables these are the precipitation
#' sums PPT7, PPT14 and PPT21).
#' @param bg_raw Output of make_bg_raw_combined().
#' @param bcn_weather_daily,bcn_weather_lags_7d,bcn_weather_lags_14d,bcn_weather_lags_21d_lag7,bcn_weather_lags_30d
#'   The pipeline's daily weather table and its rolling summaries (targets of
#'   the same names), built from ERA5-Land by the functions of R/weather.R.
#' @return `bg_raw` with the weather columns added.
make_bg_with_weather <- function(bg_raw,
                                  bcn_weather_daily,
                                  bcn_weather_lags_7d,
                                  bcn_weather_lags_14d,
                                  bcn_weather_lags_21d_lag7,
                                  bcn_weather_lags_30d) {
  setDT(bg_raw)
  setDT(bcn_weather_daily); setDT(bcn_weather_lags_7d)
  setDT(bcn_weather_lags_14d); setDT(bcn_weather_lags_21d_lag7)
  setDT(bcn_weather_lags_30d)
  for (dt in list(bcn_weather_daily, bcn_weather_lags_7d, bcn_weather_lags_14d,
                  bcn_weather_lags_21d_lag7, bcn_weather_lags_30d)) {
    if ("date" %in% names(dt)) dt[, date := as.Date(date)]
  }
  bcn_weather_daily[, date := as.Date(date)]

  # The weather is that of the ERA5-Land targets (bcn_weather_daily and its
  # rolling tables), the same series that the smart-trap and Mosquito Alert
  # models use, so that all three sources share one weather input. Columns are
  # taken where they exist: the mosquito-weather indices (mwi, FW, FH, FT) are
  # carried through only if a table has them, and none is required.
  daily_window_cols <- intersect(
    c("meanTM", "meanPPT24H", "maxPPT24H", "meanHRM", "maxTM", "maxTX", "minTM",
      "mwi", "FW", "FH", "FT", "mwix", "FWx", "FHx", "FTx"),
    names(bcn_weather_daily)
  )
  lag30_map <- c(meanTM = "meanTM30", meanPPT24H = "meanPPT30", meanHRM = "meanHRM30")
  lag30_cols <- intersect(names(lag30_map), names(bcn_weather_lags_30d))

  # For each collection, the mean of the daily values over its deployment
  # (start_date to date, both included), and the mean over the same days of the
  # 30-day rolling means (columns meanTM30, meanPPT30, meanHRM30 where the
  # 30-day table has their source).
  rows <- pbapply::pblapply(seq_len(nrow(bg_raw)), function(i) {
    x <- bg_raw[i]
    wd <- bcn_weather_daily[date >= x$start_date & date <= x$date,
                            lapply(.SD, mean, na.rm = TRUE), .SDcols = daily_window_cols]
    if (length(lag30_cols)) {
      lag30 <- bcn_weather_lags_30d[date >= x$start_date & date <= x$date,
                                    lapply(.SD, mean, na.rm = TRUE), .SDcols = lag30_cols]
      data.table::setnames(lag30, lag30_cols, unname(lag30_map[lag30_cols]))
      wd <- cbind(wd, lag30)
    }
    wd
  })
  weather_dt <- rbindlist(rows, fill = TRUE)
  bg_out <- cbind(bg_raw, weather_dt)

  # Rolling summaries joined by the collection date: the value on that day, not
  # an average over the deployment.
  lag21_cols <- intersect(c("FW21", "FH21", "FT21", "mwi21", "PPT21"), names(bcn_weather_lags_21d_lag7))
  lag7_cols  <- intersect(c("mwi7", "FH7", "FT7", "FW7", "PPT7"), names(bcn_weather_lags_7d))
  lag14_cols <- intersect(c("mwi14", "FH14", "FT14", "FW14", "PPT14"), names(bcn_weather_lags_14d))
  if (length(lag21_cols)) bg_out <- merge(bg_out, bcn_weather_lags_21d_lag7[, c("date", lag21_cols), with = FALSE], by = "date", all.x = TRUE)
  if (length(lag7_cols))  bg_out <- merge(bg_out, bcn_weather_lags_7d[, c("date", lag7_cols), with = FALSE],  by = "date", all.x = TRUE)
  if (length(lag14_cols)) bg_out <- merge(bg_out, bcn_weather_lags_14d[, c("date", lag14_cols), with = FALSE], by = "date", all.x = TRUE)
  bg_out
}

#' Add spatial covariates to the BG table: the Urban Atlas class at the trap
#' (`code_2018`), the neighbourhood, district, census section and population
#' density (from `bcn_map_pop`), the census-section tables, the distance to the
#' nearest private green space, the share of each land-cover class within 50,
#' 100 and 200 m, and the hexagon of the Mosquito Alert model. Then add the
#' winter pseudo-zero rows (flagged `pseudo = TRUE`).
#' @param bg_weather Output of make_bg_with_weather().
#' @param ua_2018,ua_2021 The 2018 and 2021 editions of the Urban Atlas (sf, the class in `code_2018`).
#' @param bcn_map_pop Census sections (sf) with their population density and their district,
#'   neighbourhood and section codes.
#' @param private_green Private green spaces (sf).
#' @param bcn_demog,bcn_gini,bcn_income Census-section tables, merged by `census_section`; NULL leaves
#'   one out.
#' @param sts_hourly Hourly smart-trap catches: the December and January days on which the smart traps
#'   caught nothing give the dates of the pseudo-zero rows.
#' @param car_grid The hexagon grid of the Mosquito Alert model (sf with `grid_ID`); NULL leaves the
#'   hexagon out.
#' @param landcover_cutoff_date Collections dated up to this day take their
#'   land-cover class from the 2018 edition of the Urban Atlas, later ones from
#'   the 2021 edition.
#' @return data.table of the collections with their covariates, followed by the
#'   pseudo-zero rows, for dates up to the end of 2025.
make_bg_with_spatial <- function(bg_weather,
                                  ua_2018,      # Urban Atlas 2018, sf polygons with the class in code_2018
                                  ua_2021,      # Urban Atlas 2021, sf polygons with the class in code_2018
                                  bcn_map_pop,  # sf of census sections with pop_density, BARRI and the other units
                                  private_green,  # sf of private green spaces
                                  bcn_demog, bcn_gini, bcn_income,  # tables by census section
                                  sts_hourly,   # hourly smart-trap table, for the dates of the pseudo-zero rows
                                  car_grid = NULL,  # sf of the 400 m hexagons, for grid_ID
                                  landcover_cutoff_date = as.Date("2019-07-01")
                                  ) {
  setDT(bg_weather)
  bg_sf <- sf::st_as_sf(bg_weather[!is.na(longitude) & !is.na(latitude)],
                        coords = c("longitude","latitude"), crs = 4326) |>
    sf::st_transform(3035)

  # Urban Atlas class at the trap, from the edition that applies on the
  # collection's date (see assign_urban_atlas_code_by_date()), then the census
  # section and the units that contain the trap.
  bg_sf <- assign_urban_atlas_code_by_date(
    points_sf = bg_sf,
    date_col = "date",
    ua_2018 = ua_2018,
    ua_2021 = ua_2021,
    cutoff_date = landcover_cutoff_date
  ) |>
    sf::st_join(
      bcn_map_pop |> dplyr::select(pop_density, DISTRICTE, GRANBARRI, BARRI, SEC_CENS),
      join = sf::st_intersects
    )
  bg_sf$census_section <- paste0(bg_sf$DISTRICTE, bg_sf$SEC_CENS)
  # Distance in metres to the nearest private green space (EPSG:3035).
  pg3035 <- sf::st_transform(private_green, 3035)
  ni <- sf::st_nearest_feature(bg_sf, pg3035)
  bg_sf$dist_nearest_private_green <- as.numeric(sf::st_distance(bg_sf, pg3035[ni,], by_element=TRUE))
  # Land cover around each trap position: the share of the circle of 50, 100 and
  # 200 m covered by each class of the Urban Atlas 2018, in columns named
  # buff<radius>_code_2018_<class>. The denominator is the area of the circle.
  buf_areas <- c(`50`=as.integer(sf::st_area(sf::st_buffer(bg_sf[1,], 50))),
                 `100`=as.integer(sf::st_area(sf::st_buffer(bg_sf[1,], 100))),
                 `200`=as.integer(sf::st_area(sf::st_buffer(bg_sf[1,], 200))))
  by_trap <- unique(sf::st_sf(data.frame(trap_name_lon_lat = bg_sf$trap_name_lon_lat), geometry = sf::st_geometry(bg_sf)))
  for (r in c(50,100,200)) {
    bufs  <- sf::st_buffer(by_trap, r)
    inter <- sf::st_intersection(sf::st_transform(ua_2018, 3035), bufs)
    areas <- as.numeric(sf::st_area(inter))
    lc <- as.data.table(sf::st_drop_geometry(inter))
    lc[, area := areas]
    lc_wide <- lc[, .(prop=sum(area)/buf_areas[[as.character(r)]]), by=.(trap_name_lon_lat, code_2018)
    ][, .(trap_name_lon_lat, code_2018=paste0("buff",r,"_code_2018_",code_2018), prop)
    ] |> data.table::dcast(trap_name_lon_lat ~ code_2018, value.var="prop", fill=0)
    bg_sf <- dplyr::left_join(bg_sf, as.data.frame(lc_wide), by="trap_name_lon_lat")
  }
  # grid_ID: the 400 m hexagon (car_grid) that contains the trap, needed to
  # predict the Mosquito Alert model at the trap. The join is made once per trap
  # position and keeps one hexagon, so that a point on a boundary between cells
  # does not duplicate rows.
  if (!is.null(car_grid)) {
    cg <- sf::st_transform(car_grid[, "grid_ID"], 3035)
    by_trap_grid <- sf::st_join(by_trap, cg, join = sf::st_intersects)
    by_trap_grid <- as.data.table(sf::st_drop_geometry(by_trap_grid))
    by_trap_grid <- unique(by_trap_grid, by = "trap_name_lon_lat")
  } else {
    by_trap_grid <- NULL
  }
  bg <- as.data.table(sf::st_drop_geometry(bg_sf))
  if (!is.null(by_trap_grid)) bg <- merge(bg, by_trap_grid, by = "trap_name_lon_lat", all.x = TRUE)
  # Income, demography and inequality of the trap's census section.
  if (!is.null(bcn_income)) bg <- merge(bg, as.data.table(bcn_income), by="census_section", all.x=TRUE)
  if (!is.null(bcn_demog))  bg <- merge(bg, as.data.table(bcn_demog),  by="census_section", all.x=TRUE)
  if (!is.null(bcn_gini))   bg <- merge(bg, as.data.table(bcn_gini),   by="census_section", all.x=TRUE)
  # Pseudo-zero rows: every day of December or January on which the smart traps
  # recorded no Aedes females (a mean hourly count of zero), crossed with every
  # trap position, as a 7-day deployment that caught nothing. A random sample of
  # at most as many of them as there are collections is kept. The rows are
  # flagged `pseudo = TRUE`; the BG trap model drops them before it is fitted
  # (see make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr()).
  setDT(sts_hourly); sts_hourly[, date := as.Date(date_hour_local)]
  winter_zero_dates <- sts_hourly[month(date) %in% c(12,1), .(mean_count = mean(aedes_female, na.rm=TRUE)), by=date
  ][mean_count == 0, date]
  trap_lls <- unique(bg$trap_name_lon_lat)
  # The spatial attributes of each trap position are copied onto its pseudo-zero
  # rows, so that those rows carry covariates. latitude and longitude are added
  # as empty columns: after the spatial joins the table no longer has them, and
  # a trap's position is kept in trap_name_lon_lat.
  spatial_attr_cols <- intersect(
    c("trap_name", "grid_ID", "BARRI", "SEC_CENS", "code_2018",
      "dist_nearest_private_green", "pop_density", "DISTRICTE", "GRANBARRI",
      "census_section"),
    names(bg))
  trap_attrs <- unique(bg[, c("trap_name_lon_lat", spatial_attr_cols), with = FALSE],
                       by = "trap_name_lon_lat")
  trap_attrs[, c("latitude", "longitude") := list(NA_real_, NA_real_)]
  pseudos <- CJ(date=winter_zero_dates, trap_name_lon_lat=trap_lls) |>
    merge(trap_attrs, by="trap_name_lon_lat", all.x=TRUE)
  pseudos[, c("start_date","trapping_effort","females","pseudo") := list(date-6L, 7L, 0L, TRUE)]
  pseudos <- pseudos[sample(.N, min(.N, nrow(bg)))]
  bg[, pseudo := FALSE]
  bg <- rbindlist(list(bg, pseudos), fill=TRUE)
  bg[, year := factor(lubridate::year(date))]
  bg[, sea_days := lubridate::yday(date)]
  bg[, green_ua := substr(as.character(code_2018), 1, 3) == "141"]
  # Keep the years of the BG record only (to 2025): this drops the pseudo-zero
  # rows dated in 2026.
  bg <- bg[lubridate::year(date) <= 2025]
  bg
}
