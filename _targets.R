# The pipeline of the article "Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making", written
# with the R package targets. Each tar_target() is one step: `name` is the object it builds and `command` the
# code that builds it, in most cases a call to a function of R/.
#
# The file has four parts:
#   1. packages, environment variables and the options of targets;
#   2. settings shared by many targets (cores, chains, the years to predict, the source of the effort data);
#   3. the prediction targets that are branched by year (the two daily series and the yearly 20 m surfaces),
#      which are defined before the list;
#   4. the list of targets.
# The order of the list is not the order in which the targets are built: targets works that out from what
# each command reads. The analysis itself runs as follows.
#   - Weather: ERA5-Land hours (era5_bcn_hourly) and the daily tables made from them.
#   - Smart traps: events, trap-hours (sts_hourly_era5_model_data_zt24), the smart-trap model (ST_MODEL_MAIN)
#     and its citywide daily signal for every day since 2018
#     (sts_hourly_citywide_daily_preds_predictive_full_2018_2025).
#   - Mosquito Alert: reports and sampling effort, presences and pseudoabsences (mosquito_alert_data), the
#     model frame with the smart-trap signal (D_mod_df_M10_sts_hourly_predictive_full) and the Mosquito Alert
#     model (MA_MODEL_MAIN).
#   - BG traps: collections (bg_wrangled), the Mosquito Alert predictor at the trap sites (ma_bg_preds_sds),
#     the model frame (bg_model_data) and the BG trap model (BG_MODEL_MAIN).
#   - Predictions: the yearly 20 m surfaces (bg_year_preds_y2018 and so on) and the daily series for the city
#     and for three neighbourhoods (predictions_ma_bg_citywide_ts,
#     predictions_ma_bg_dates_barris_selected_barris_article).
#   - Checks of the models, forecasts and their evaluation, the comparison with the risk zones of the
#     Barcelona Public Health Agency, figures.
# docs/running.md describes how the pipeline is run and on what hardware, docs/data-inputs.md the inputs it
# expects in data/, and docs/article-map.md the target behind each figure, table and number of the article.
# The glossary of the README explains the abbreviations used in names (MA, ST, BG, barri, eta and others).

# Packages needed to define the pipeline.
library(targets)
library(tarchetypes) # tar_map() and tar_combine()
library(tibble)

# Environment variables set for the session. No function of R/ reads the TARGETS_BRMS_* variables: the BG trap
# model takes its chains, threads and iterations from the key settings below and from the arguments of its target.
detected_cores <- parallel::detectCores()
if (!is.finite(detected_cores) || detected_cores < 1) detected_cores <- 1

Sys.setenv(TARGETS_BRMS_CORES = as.character(detected_cores))

Sys.setenv(TARGETS_BRMS_CHAINS = "4")

threads_per_chain_env <- max(1L, floor(detected_cores / as.integer(Sys.getenv("TARGETS_BRMS_CHAINS", unset = "4"))))
Sys.setenv(TARGETS_BRMS_THREADS_PER_CHAIN = as.character(threads_per_chain_env))

Sys.setenv(TARGETS_BRMS_ITER = "2000")

Sys.setenv(TARGETS_BRMS_SILENT = "1")

# TARGETS_CORES and TARGETS_CHUNKSIZE: the cores and the rows per chunk that predict_ma_bg_date_citywide() uses.
# The daily-series targets below set both again for their own branch (one core, 30,000 rows).
Sys.setenv(TARGETS_CORES = as.character(detected_cores))

Sys.setenv(TARGETS_CHUNKSIZE = "8750")

# Parallel backend for targets::tar_make_future(). tar_make_future() runs the pipeline in a new R process that
# sources this script, so a future::plan() set in the calling session does not reach it: the plan has to be
# registered here. It is registered only when the environment variable TARGETS_FUTURE_WORKERS is a positive
# number, so that tar_manifest(), tar_visnetwork() and tar_make() start no workers. multisession means separate
# R processes, which involves no fork. To build the year branches of the daily series in parallel:
#   Sys.setenv(TARGETS_FUTURE_WORKERS = "8")
#   targets::tar_make_future(names = tidyselect::starts_with("predictions_ma_bg_dates_"), workers = 8)
# The worker count has to be given both ways: `workers` defaults to 1, which builds one target at a time.
# docs/running.md says which steps the authors ran in parallel and which one at a time.
future_workers <- suppressWarnings(as.integer(Sys.getenv("TARGETS_FUTURE_WORKERS", unset = "0")))
if (!is.na(future_workers) && future_workers > 0L) {
  future::plan(future::multisession, workers = future_workers)
}

# Options of targets.
tar_option_set(
  packages = c(
    "tidyverse",
    "ggplot2",
    "lubridate",
    "parallel",
    "rstanarm",
    "readr",
    "janitor",
    "brms",
    "cmdstanr",
    "sf",
    "forcats",
    "ggthemes",
    "cowplot",
    "data.table",
    "raster",
    "rasterVis",
    "viridis",
    "ggbump",
    "RcppRoll",
    "lemon",
    "tmap",
    "htmlwidgets",
    "tidybayes",
    "leaflet",
    "DiagrammeR",
    "DiagrammeRsvg",
    "rsvg",
    "devtools",
    "INLA",
    "Matrix",
    "tidyr",
    "mosquitoR"
    ), # the packages attached before a target is built
  # error = "continue": a target that fails does not stop the others, and the targets that do not depend on it
  # are still built. After a run, targets::tar_errored() should return nothing (docs/running.md).
  error = "continue",
  # Memory. Memory is what limits a run (docs/running.md). With the default, memory = "persistent", every
  # object that is built stays in memory until the run ends; with model fits of more than 100 MB each and the
  # yearly prediction targets, memory use then grows until it is exhausted. "transient" drops a target from
  # memory once the targets that depend on it no longer need it and reads it again from the store when it is
  # needed, and garbage_collection = TRUE runs gc() before each target. Each target is slower and the peak
  # memory is much lower. Neither option changes any result.
  memory = "transient",
  garbage_collection = TRUE
)

# Scheduler of targets::tar_make_clustermq(). The runs described in docs/running.md use tar_make() and
# tar_make_future(), which do not read this option.
options(clustermq.scheduler = "multicore")

# Source every file of R/: the functions that the targets call.
tar_source()

# key settings ####
available_cores = parallel::detectCores()
ncores = 8 # the cores one target may use: half of the 16 of the authors' machine, to limit peak memory
nchains = 4
threads_per_chain = ncores/nchains
options(future.globals.maxSize = 17179869184)   # 16 GiB, the most that future may export to a worker. The exact refits of loo(reloo = TRUE) export the fitted count model: 5 GB suffice for a fit of 4000 iterations, and a fit of 8000 iterations exports 7.6 GiB
options(loo.cores = 16)
loo_thin_by = 5L
kfold_K = 5L
kfold_seed = 20231205L   # the seed of the pseudoabsence draw (mosquito_alert_data_file and its variants)

this_barri_table = readr::read_rds("data/barri_table.Rds")

# The three neighbourhoods (barris) of the article's neighbourhood series: Sarrià (23), la Font d'en Fargues (36)
# and la Prosperitat (52), chosen as an example of neighbourhoods whose relative order changes over the years.
selected_barris_table_article = this_barri_table |> dplyr::filter(BARRI %in% c("23", "36", "52"))

dates_table = tibble(date = seq.Date(from = lubridate::as_date("2018-01-01"), to = make_end_date(), by = "day")) %>% dplyr::mutate(name = as.character(date))

dates_table_citywide_ts = dates_table %>% dplyr::mutate(name = paste0("citywide_ts_", name))

# The citywide daily series is branched by year, not by day: one target per year loops over that year's dates
# (predict_ma_bg_dates_citywide()), so the two models and the lattice (about 365 MB) are read from the store
# once per branch instead of once per day. A finer split, by month for example, lets more branches run at
# once at the cost of more reads.
citywide_ts_years <- 2018:lubridate::year(make_end_date())

# --- Sampling effort: the Zenodo source ---------------------------------------
# Mosquito Alert's daily sampling effort is read from its open dataset on Zenodo (target trs_daily_file).
trs_zenodo_doi <- "10.5281/zenodo.24769323"   # the DOI of one version (v2026.12.03), so that the input cannot change under the analysis: the concept DOI, 10.5281/zenodo.22112557, resolves to the newest release
# Frozen inputs: when the environment variable NOWCAST_FREEZE_INPUTS is set to anything but an empty string, the
# three download targets (trs_daily_file, malert_reports_zenodo_file, smart_trap_events_file) return the file
# already on disk instead of contacting Zenodo or the smart-trap operator's platform, and the two refresh_*
# targets download nothing. Set it to repeat the article (docs/running.md).
nowcast_freeze_inputs <- nzchar(Sys.getenv("NOWCAST_FREEZE_INPUTS", unset = ""))
trs_zenodo_filename <- "sampling_effort_daily_cellres_025.csv.gz"  # the file read from the record (it sits inside the record's ZIP archive)
trs_zenodo_cache_dir <- "data/proc/zenodo_trs_v2"
# The columns kept. The dataset has further columns, by participants' tenure, that the pipeline does not use.
trs_daily_columns <- c("TigacellID", "date", "n_participants", "SE_expected", "SE",
                       "masked_lon", "masked_lat",
                       paste0("n_reports_", c("albopictus", "bite", "culex", "japonicus", "aegypti", "koreicus")),
                       paste0("n_reporters_", c("albopictus", "bite", "culex", "japonicus", "aegypti", "koreicus")))
citywide_ts_years_table <- tibble(
  ts_year = citywide_ts_years,
  name = paste0("citywide_ts_y", citywide_ts_years)
)

# The neighbourhood series is branched by year in the same way (predict_ma_bg_dates_barris()). Its `name` has
# its own prefix, so that its branch targets (predictions_ma_bg_dates_barris_barris_ts_y2018 and so on) cannot
# collide with the citywide ones (predictions_ma_bg_dates_citywide_citywide_ts_y2018 and so on).
barri_ts_years_table <- tibble(
  ts_year = citywide_ts_years,
  name = paste0("barris_ts_y", citywide_ts_years)
)

dates_table_selected_barris_article = dates_table |> dplyr::mutate(barris = paste0("barris_", paste( selected_barris_table_article$BARRI, collapse = "_")), name = paste0(date, "_", barris))

# Posterior draws for the two daily series, each with its own environment variable. The default of 250 is the
# article's (docs/running.md).
pred_ndraws_barris <- as.integer(Sys.getenv("TARGETS_PRED_NDRAWS_BARRIS", unset = "250"))
pred_ndraws_citywide <- as.integer(Sys.getenv("TARGETS_PRED_NDRAWS_CITYWIDE", unset = "250"))   # at 10 draws the peaks quoted from the citywide series carry a Monte Carlo error of about 1 female per trap-day
# Lattice points sampled per day for the citywide series. It is set through the environment so that a run on
# more points, up to the whole 20 m lattice (about 254,000 points), needs no change to the code. A different
# value changes the citywide branches, and targets rebuilds them.
pred_subsample_citywide <- as.integer(Sys.getenv("TARGETS_PRED_SUBSAMPLE_CITYWIDE", unset = "20000"))

# targets defined before the list: the predictions branched by year ####

mapped_preds_barri_ts_selected_barris_article = tar_map(
  values = barri_ts_years_table,
  names = "name",
  ### predictions_ma_bg_dates_barris: the daily series of the three neighbourhoods (one branch per year) ####
  # For every date, the expected BG trap count and the probability of presence averaged over the lattice
  # points of each neighbourhood and over the 7 days that end on the date, with their posterior intervals.
  tar_target(
    name = predictions_ma_bg_dates_barris,
    command = {
      # One core within the branch (ncores = 1), so that no process holding the INLA and Stan models is
      # forked by mclapply(): on macOS such a fork crashes, because the Accelerate linear-algebra library
      # is not safe to fork. The parallelism comes from building several year branches at once with
      # tar_make_future().
      Sys.setenv(TARGETS_CORES = "1", TARGETS_CHUNKSIZE = "30000")
      predict_ma_bg_dates_barris(
        # The year's dates, capped at the as-of date and at the last day of the citywide smart-trap signal.
        # A date whose window lies past the signal cannot be predicted, and because the count model's zero
        # part needs the signal such a date is an error, not a blank. Windows that reach back before the
        # signal's first day are shortened inside the function (.window_days_in_signal_record()).
        these_dates = seq.Date(from = as.Date(paste0(ts_year, "-01-01")),
                               to   = min(as.Date(paste0(ts_year, "-12-31")), as.Date(end_date),
                                          max(as.Date(sts_hourly_citywide_daily_preds_predictive_full_2018_2025$date))),
                               by = "day"),
        M10 = MA_MODEL_MAIN,
        bg_ma_model=BG_MODEL_MAIN,
        these_pred_points = prepared_prediction_points_20m[year == 2023,], # one copy of the lattice. prepared_prediction_points_20m repeats the lattice for each year of the storm-drain data (2019 to 2023), the only covariates that vary by year, and these predictions do not use them. 2023 is arbitrary.
        these_barris = selected_barris_table_article$BARRI,
        sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
        MA_daily_total = MA_daily_total,
        ndraws = pred_ndraws_barris,
        ncores = 1,
        window_days = 7,
        this_chunksize = 30000
      )
    }
  )
)

mapped_preds_ts_citywide = tar_map(
  values = citywide_ts_years_table,
  names = "name",
  ### predictions_ma_bg_dates_citywide: the citywide daily series (one branch per year) ####
  # For every date, the expected BG trap count averaged over a random sample of lattice points and over the
  # 7 days that end on the date, with its 90% interval.
  tar_target(
    name = predictions_ma_bg_dates_citywide,
    command = {
      # One core within the branch: predict_ma_bg_date_citywide() takes its cores and the rows per chunk
      # from these two environment variables, and with one core nothing is forked (see the neighbourhood
      # series above). The parallelism comes from building several year branches at once.
      Sys.setenv(TARGETS_CORES = "1", TARGETS_CHUNKSIZE = "30000")
      predict_ma_bg_dates_citywide(
        # The year's dates, capped at the as-of date and at the last day of the citywide smart-trap signal
        # (see the neighbourhood series above).
        these_dates = seq.Date(from = as.Date(paste0(ts_year, "-01-01")),
                               to   = min(as.Date(paste0(ts_year, "-12-31")), as.Date(end_date),
                                          max(as.Date(sts_hourly_citywide_daily_preds_predictive_full_2018_2025$date))),
                               by = "day"),
        M10 = MA_MODEL_MAIN,
        bg_ma_model=BG_MODEL_MAIN,
        these_pred_points = prepared_prediction_points_20m[year == 2023,], # one copy of the lattice (see the neighbourhood series above)
        subsample_size = pred_subsample_citywide,
        sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
        MA_daily_total = MA_daily_total,
        ndraws = pred_ndraws_citywide,
        window_days = 7
        )
      }
    )
  )

# The year branches of each series bound into one table: predictions_ma_bg_dates_barris_selected_barris_article
# and predictions_ma_bg_citywide_ts. The filter on the as-of date is a second line of defence: the branches cap
# their own dates at the as-of date and at the end of the signal, so it should drop nothing.
preds_barri_ts_selected_barris_article = tar_combine(
  predictions_ma_bg_dates_barris_selected_barris_article,
  mapped_preds_barri_ts_selected_barris_article[["predictions_ma_bg_dates_barris"]],
  command = data.table::rbindlist(list(!!!.x))[as.Date(date) <= end_date]
)

preds_citywide_ts = tar_combine(
  predictions_ma_bg_citywide_ts,
  mapped_preds_ts_citywide[["predictions_ma_bg_dates_citywide"]],
  command = data.table::rbindlist(list(!!!.x))[as.Date(date) <= end_date]
)

# --- Yearly surfaces of expected BG trap counts on the 20 m lattice ------------
# One target per year (static branching). The function predicts every day of the year at every lattice point
# and sums over the days within each posterior draw, serially (no mclapply()): forked prediction deadlocks on
# macOS, where the Accelerate BLAS is not safe to fork. Each branch loads the Mosquito Alert model, the BG
# trap model and the whole lattice, and two branches built at once can exhaust 64 GB of memory, so the authors
# build them one at a time with targets::tar_make() (docs/running.md).
# The branch column is named `pred_year`, not `year`, so that tar_map() does not substitute it into the
# lattice filter `[year == 2023]` (one copy of the lattice: see the neighbourhood series above). The function
# sets `year` to the year predicted itself.
bg_year_preds_years_table <- data.frame(
  pred_year = 2018:2025,
  name = paste0("y", 2018:2025),
  stringsAsFactors = FALSE
)

mapped_bg_year_preds = tar_map(
  values = bg_year_preds_years_table,
  names = "name",
  ### bg_year_preds: the surface of one year ####
  # For every lattice point: the expected count summed over the year and its daily mean, with posterior sd and
  # intervals, the yearly mean of the Mosquito Alert probability and predictor, and the share of the point's
  # days and draws in which the predictor was held at one of its limits (see bg_eta_clamp_prob).
  tar_target(
    name = bg_year_preds,
    command = make_bg_year_preds_one_year(
      this_year = pred_year,
      these_pred_points = prepared_prediction_points_20m[year == 2023, ],
      M10 = MA_MODEL_MAIN,
      bg_ma_model = BG_MODEL_MAIN,
      fixed_asdm_se = fixed_asdm_se,
      sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
      MA_daily_total = MA_daily_total,
      window_days = 7,
      chunksize = 500,
      ndraws = 250   # as many posterior draws as the daily series, and no more, because these surfaces are built one at a time
    )
  )
)

# The yearly surfaces bound into one table (bg_year_preds_ci95s).
combine_bg_year_preds = tar_combine(
  bg_year_preds_ci95s,
  mapped_bg_year_preds[["bg_year_preds"]],
  command = data.table::rbindlist(list(!!!.x))
)

# targets list ####
list(
  ## filenames ####
  # Paths of the files the pipeline reads; docs/data-inputs.md says where each comes from and which are public.
  # With format = "file", targets tracks the contents of the file and rebuilds what depends on it when the file
  # changes. A path without it is a plain string: the file is written by a later target.
  ### maps ####
  # The map of Barcelona (bcn_map) is built from the GeoJSON of the city's administrative units
  # (bcn_units_adm_filename, further down); no prepared map file is read.
  ### drains: storm drains and their mosquito activity by year, from the Barcelona Public Health Agency ####
  tar_target(
    name = drains_yearly_all_filename,
    command = "data/drains_yearly_all.Rds",
    format = "file"
  ),
  ### drain_locations_filename: the locations of the drains ####
  tar_target(
    name = drain_locations_filename,
    command = "data/drain_locations.Rds",
    format = "file"
  ),
  ### drains_table_yearly_filename: the activity recorded at each drain in each year ####
  tar_target(
    name = drains_table_yearly_filename,
    command = "data/drains_table_yearly.Rds",
    format = "file"
  ),

  ### drains_revisions_items_2019_2025_filename: workbook of the routine drain inspections of 2019-2025, one row per visit (read only when build_asdm_local is TRUE) ####
  tar_target(
    name = drains_revisions_items_2019_2025_filename,
    command = "data/raw/aspb_drain_data/revisions_items_2019_2025_per_data.xlsx",
    format = "file"
  ),

  ### private green spaces: the agency's layer (not public) ####
  tar_target(
    name = private_green_filename,
    command = "data/raw/private/NDVI_privat.shp",
    format = "file"
  ),

  ### car grid: the lattice of 400 m hexagons on which the Mosquito Alert model has its spatial effect ####
  tar_target(
    name = car_grid_filename,
    command = "data/car_grid.Rds",
    format = "file"
  ),
  ### sampling effort: the fitted model of sampling effort across the city (asdm) ####
  tar_target(
    name = asdm_main_model_from_citsci_spatial_bias_filename,
    command = "data/asdm_main_model_from_citsci_spatial_bias.Rds",
    format = "file"
  ),

  ### trs_daily_filename: Mosquito Alert's daily sampling effort by cell (written by trs_daily_file) ####
  tar_target(
    name = trs_daily_filename,
    command = "data/proc/trs_daily_zenodo_v2.Rds"
  ),

  ### bcn_cells_filename: the 0.025-degree sampling-effort cells that cover the city ####
  tar_target(
    name = bcn_cells_filename,
    command = "data/bcn_cells.Rds",
    format = "file"
  ),

  ### smart traps: an earlier daily table of the smart traps (read by sts_daily_D) ####
  tar_target(
    name = smart_trap_data_filename,
    command = "data/smart_trap_data.Rds",
    format = "file"
  ),

  ### smart traps: the events, one row per classified insect or test pulse (written by smart_trap_events_file) ####
  tar_target(
    name = smart_trap_events_filename,
    command = "data/smart_trap_events.Rds"
  ),

  ### bg traps: an earlier daily table of the BG traps (read by bg_trap_data) ####
  tar_target(
    name = bg_trap_data_filename,
    command = "data/bg_trap_data.Rds",
    format = "file"
  ),
  ### mosquito alert: presences and pseudoabsences with their covariates (written by mosquito_alert_data_file) ####
  tar_target(
    name = mosquito_alert_data_filename,
    command = "data/proc/mosquito_alert_data_zenodo_bcn.Rds"
  ),

  ### malert_reports_zenodo_filename: the public Mosquito Alert report dataset, as downloaded from Zenodo ####
  tar_target(
    name = malert_reports_zenodo_filename,
    command = "data/proc/malert_reports_zenodo.Rds",
    format = "file"
  ),

  ### weather: the daily tables that the pipeline writes from the ERA5-Land hours (see "load weather data" below) ####
  tar_target(
    name = bcn_weather_daily_filename,
    command = "data/bcn_weather_daily.Rds",
    format = "file"
  ),
  tar_target(
    name = bcn_weather_lags_7d_filename,
    command = "data/bcn_weather_lags_7d.Rds",
    format = "file"
  ),
  tar_target(
    name = bcn_weather_lags_14d_filename,
    command = "data/bcn_weather_lags_14d.Rds",
    format = "file"
  ),
  tar_target(
    name = bcn_weather_lags_21d_lag7_filename,
    command = "data/bcn_weather_lags_21d_lag7.Rds",
    format = "file"
  ),
  tar_target(
    name = bcn_weather_lags_30d_filename,
    command = "data/bcn_weather_lags_30d.Rds",
    format = "file"
  ),
  tar_target(
    name = bcn_weather_ppt_lags_filename,
    command = "data/bcn_weather_ppt_lags.Rds",
    format = "file"
  ),

  ### urban_atlas_2018_zip_filename: the zip of Urban Atlas 2018 in data/raw/landcover/CLC_UA_2018 (one named LCU or LULC, if there is one) ####
  tar_target(
    name = urban_atlas_2018_zip_filename,
    command = {
      z <- list.files("data/raw/landcover/CLC_UA_2018", pattern = "\\.zip$", full.names = TRUE)
      z_pref <- z[grepl("LCU|LULC", basename(z), ignore.case = TRUE)]
      z <- if (length(z_pref)) z_pref else z
      if (!length(z)) stop("No Urban Atlas 2018 zip found in data/raw/landcover/CLC_UA_2018")
      z[[1]]
    },
    format = "file"
  ),
  ### urban_atlas_2021_zip_filename: the zip of Urban Atlas 2021, found in the same way ####
  tar_target(
    name = urban_atlas_2021_zip_filename,
    command = {
      z <- list.files("data/raw/landcover/CLC_UA_2021", pattern = "\\.zip$", full.names = TRUE)
      z_pref <- z[grepl("LCU|LULC|STATUS|SL", basename(z), ignore.case = TRUE)]
      z <- if (length(z_pref)) z_pref else z
      if (!length(z)) stop("No Urban Atlas 2021 zip found in data/raw/landcover/CLC_UA_2021")
      z[[1]]
    },
    format = "file"
  ),
  ### prediction points: the 20 m lattice, with land cover and census joins ####
  tar_target(
    name = prediction_points_20m_filename,
    command = "data/barcelona_prediction_points_lc_sf_df_20mx20m.Rds",
    format = "file"
  ),

  ### prediction_points_100m_filename: the 100 m lattice ####
  tar_target(
    name = prediction_points_100m_filename,
    command = "data/barcelona_prediction_points_lc_sf_df_100m.Rds",
    format = "file"
  ),

  ### gv files ####
  ### analysis_flow_simplified_filename: the diagram of the analysis, in Graphviz format ####
  tar_target(
    name = analysis_flow_simplified_filename,
    command = "data/analysis_flow_simplified.gv",
    format = "file"
  ),

  ## load key parameters ####
  ### start_date: 30 days before 1 January 2018, so that the 30-day weather windows of the first days are complete ####
  tar_target(name = start_date,
             command = make_start_date()
             ),
  ### end_date: the as-of date, the last day of data used (make_end_date() in R/parameters.R; docs/running.md) ####
  tar_target(name = end_date,
             command = make_end_date()
  ),

  ### data_freshness: stops the run when an input ends too long before the as-of date ####
  # check_data_freshness() compares the last date of each input with end_date and stops when the gap exceeds
  # its tolerance: sampling effort (10 days), smart-trap events (7), Mosquito Alert reports (30), the processed
  # ERA5-Land hours (5 days, and no hole of more than 6 hours in the newest three months) and the seasonal
  # forecast (45). For the earlier BG table (180 days) it only warns. The targets that open each model's data
  # (sts_hourly, D_mod_df_M10_sts_hourly_predictive_full, bg_model_data) name this target, so no model is fitted
  # before the check has run. The environment variable FRESHNESS_SKIP=true turns the stop into a warning, for a
  # deliberate rebuild on older inputs; leave it unset to repeat the article (docs/running.md).
  tar_target(
    name = data_freshness,
    command = check_data_freshness(
      end_date = end_date,
      trs_daily = trs_daily,
      smart_trap_events = smart_trap_events,
      malert_api_path = malert_api_file,
      bg_trap_data = bg_trap_data,
      era5_wrangle_token = era5_hourly_wrangle
    )
  ),
  ### landcover_cutoff_date: observations dated up to 1 July 2019 take their land cover from Urban Atlas 2018, later ones from Urban Atlas 2021 ####
  tar_target(
    name = landcover_cutoff_date,
    command = as.Date("2019-07-01")
  ),

  ## switches ####
  ### build_asdm_local: TRUE refits the model of sampling effort from the drain inspections (the "local ASDM" targets below); FALSE, the article's setting, leaves those targets NULL ####
  tar_target(
    name = build_asdm_local,
    command = FALSE
  ),

  ### use_asdm_main_local: TRUE makes that refit the model of sampling effort used downstream (asdm_main); FALSE, the article's setting, uses the fitted model read from file ####
  tar_target(
    name = use_asdm_main_local,
    command = FALSE
  ),

  ## load and wrangle bcn maps ####
  ### bcn_map: the administrative units of Barcelona, from the city's GeoJSON, in EPSG:3035 ####
  tar_target(
    name = bcn_map,
    command = sf::st_transform(sf::st_read(bcn_units_adm_filename, quiet = TRUE), 3035)
  ),
  ### bcn_map_perimeter: the outline of the municipality (the units merged into one polygon) ####
  tar_target(
    name = bcn_map_perimeter,
    command = make_bcn_map_perimeter(bcn_map)
  ),
  ## load and wrangle drain data ####
  ### drains_yearly_all: the drains as points, with the water and Aedes activity recorded in each year ####
  tar_target(
    name = drains_yearly_all,
    command = read_rds(drains_yearly_all_filename)
  ),
  ### drain_locations: the drains as points ####
  tar_target(
    name = drain_locations,
    command = read_rds(drain_locations_filename)
  ),
  ### drains_table_yearly: the activity recorded at each drain in each year ####
  tar_target(
    name = drains_table_yearly,
    command = read_rds(drains_table_yearly_filename)
  ),

  ## local ASDM: a refit of the model of sampling effort from the drain inspections ####
  # These four targets are NULL unless build_asdm_local is TRUE, and their result is used only when
  # use_asdm_main_local is TRUE as well. drains_revisions_raw is the sheet of the workbook;
  # drains_revisions_yearly_list holds the drain locations and, for each drain and year, whether water,
  # mosquito activity and Aedes activity were recorded.
  tar_target(
    name = drains_revisions_raw,
    command = if (isTRUE(build_asdm_local)) {
      read_drains_revisions_xlsx(drains_revisions_items_2019_2025_filename, sheet = "dades")
    } else {
      NULL
    }
  ),
  tar_target(
    name = drains_revisions_yearly_list,
    command = if (isTRUE(build_asdm_local)) {
      make_drains_yearly_from_revisions(drains_revisions_raw, crs_epsg = 25831)
    } else {
      NULL
    }
  ),

  ## local ASDM: training data and model ####
  # asdm_training_data_local has one row per year of a drain with recorded activity: whether Mosquito Alert
  # received a report of an adult mosquito or a bite (passing the certainty filter) within 200 m of the drain in
  # that year, the year's expected sampling effort in the drain's cell and the socio-economic covariates of the
  # nearest lattice point. asdm_main_local is the Bernoulli model of that outcome on those covariates, with an
  # intercept for each drain.
  tar_target(
    name = asdm_training_data_local,
    command = if (isTRUE(build_asdm_local)) {
      make_asdm_training_data_local(
        drains_yearly_list = drains_revisions_yearly_list,
        malert_reports_zenodo = read_rds(malert_reports_zenodo_filename),
        trs_daily = trs_daily,
        prediction_points_20m = prediction_points_20m,
        bcn_perimeter = bcn_map_perimeter,
        buffer_m = 200,
        cell_mask = 0.025,
        tiger_certainty_min = 1,
        start_date = as.Date("2018-01-01"),
        end_date = as.Date("2025-12-31")
      )
    } else {
      NULL
    }
  ),
  tar_target(
    name = asdm_main_local,
    command = if (isTRUE(build_asdm_local)) {
      fit_asdm_main_local(
        asdm_training_data = asdm_training_data_local,
        nchains = nchains,
        threads_per_chain = threads_per_chain,
        iter = 2000
      )
    } else {
      NULL
    }
  ),
  ### drains_yearly_water_buff200: 200 m buffers around the drains with Aedes activity, by year ####
  tar_target(
    name = drains_yearly_water_buff200,
    command = make_drains_yearly_water_buff200(drain_locations = drain_locations, drains_table_yearly = drains_table_yearly)
  ),
  ### drains_yearly_water_buff500: the same with 500 m buffers ####
  tar_target(
    name = drains_yearly_water_buff500,
    command = make_drains_yearly_water_buff500(drain_locations = drain_locations, drains_table_yearly = drains_table_yearly)
  ),

  ## load private green data ####
  ### private_green: polygons of private green space; the distance to the nearest one is a covariate of the Mosquito Alert model ####
  tar_target(
    name = private_green,
    command = st_read(private_green_filename)
  ),

    ## load weather data (ERA5-derived) ####
    # Daily tables made from the hourly ERA5-Land series (era5_bcn_hourly), with days in local time. They are
    # written to data/ as well as stored. The smart-trap model takes its weather from the hourly series, not
    # from these tables; they give the weather columns of the BG trap table (bg_raw_weather) and of
    # MA_MODEL_DATA, and the covariates of sts_daily_preds.
    ### bcn_weather_daily_file: daily temperature, relative humidity and precipitation, written to data/bcn_weather_daily.Rds ####
    tar_target(
    name = bcn_weather_daily_file,
    command = {
      wd <- make_bcn_weather_daily_from_era5(era5_bcn_hourly)
      write_rds(wd, bcn_weather_daily_filename)
      bcn_weather_daily_filename
    },
    format = "file"
  ),
    ### bcn_weather_daily: the daily table ####
    tar_target(
    name = bcn_weather_daily,
    command = read_rds(bcn_weather_daily_file)
  ),
  ### bcn_weather_lags_7d_file: means of temperature and humidity and the sum of precipitation over the 7 days ending on each date ####
  tar_target(
    name = bcn_weather_lags_7d_file,
    command = {
      wl <- make_bcn_weather_lags_from_daily(bcn_weather_daily, window_days = 7L)
      write_rds(wl, bcn_weather_lags_7d_filename)
      bcn_weather_lags_7d_filename
    },
    format = "file"
  ),
  ### bcn_weather_lags_7d: the 7-day table ####
  tar_target(
    name = bcn_weather_lags_7d,
    command = read_rds(bcn_weather_lags_7d_file)
  ),
  ### bcn_weather_lags_14d_file: the same over 14 days ####
  tar_target(
    name = bcn_weather_lags_14d_file,
    command = {
      wl <- make_bcn_weather_lags_from_daily(bcn_weather_daily, window_days = 14L)
      write_rds(wl, bcn_weather_lags_14d_filename)
      bcn_weather_lags_14d_filename
    },
    format = "file"
  ),
  ### bcn_weather_lags_14d: the 14-day table ####
  tar_target(
    name = bcn_weather_lags_14d,
    command = read_rds(bcn_weather_lags_14d_file)
  ),

  ### bcn_weather_lags_21d_lag7: the same over the 21 days that end 7 days before each date ####
  tar_target(
    name = bcn_weather_lags_21d_lag7,
    command = {
      wl <- make_bcn_weather_lags_from_daily(bcn_weather_daily, window_days = 21L, lag_days = 7L)
      write_rds(wl, bcn_weather_lags_21d_lag7_filename)
      wl
    }
  ),
  ### bcn_weather_lags_30d: the same over 30 days ####
  tar_target(
    name = bcn_weather_lags_30d,
    command = {
      wl <- make_bcn_weather_lags_from_daily(bcn_weather_daily, window_days = 30L)
      write_rds(wl, bcn_weather_lags_30d_filename)
      wl
    }
  ),
  ### bcn_weather_ppt_lags: precipitation summed over the last 7 and 30 days, and over the 7 days before the last 8 ####
  tar_target(
    name = bcn_weather_ppt_lags,
    command = {
      wp <- make_bcn_weather_ppt_lags_from_daily(bcn_weather_daily)
      write_rds(wp, bcn_weather_ppt_lags_filename)
      wp
    }
  ),

  ### era5_hourly_download: downloads the ERA5-Land months from the Copernicus Climate Data Store ####
  # scripts/era5_download.py fetches the hours from start_date to the as-of date into data/era5_hourly/. It needs
  # an account at the Climate Data Store, with its key in ~/.cdsapirc. With the environment variable ERA5_FREEZE
  # set, the script keeps every month already on disk as it is and fetches only a month that is missing: set it to
  # repeat the article (docs/running.md). No target reads this one. targets builds it once, and it has to be
  # invalidated (targets::tar_invalidate()) to download again.
  tar_target(
    name = era5_hourly_download,
    command = {
      sd <- make_start_date()
      ed <- make_end_date()
      system2(
        "python",
        args = "scripts/era5_download.py",
        env = c(
          paste0("ERA5_START_DATE=", format(sd, "%Y-%m-%d")),
          paste0("ERA5_END_DATE=", format(ed, "%Y-%m-%d"))
        )
      )
      TRUE
    }
  ),

  ### era5_hourly_files: the GRIB files in data/era5_hourly/, tracked as files ####
  tar_target(
    name = era5_hourly_files,
    command = {
      list.files("data/era5_hourly", pattern = "\\.grib$", full.names = TRUE)
    },
    format = "file"
  ),

  ### era5_hourly_wrangle: converts the GRIB files to monthly CSV files (scripts/wrangle_era5.py) ####
  # The command names era5_hourly_files so that a new or changed GRIB file makes targets run the conversion
  # again. Without that dependency the command would be a constant: it would run once, and files downloaded
  # later would never reach the processed weather, with no error to show it. The script skips the months whose
  # CSV is newer than their GRIB files, so the step costs almost nothing when there is nothing new.
  tar_target(
    name = era5_hourly_wrangle,
    command = {
      .gribs <- era5_hourly_files
      system2("python", "scripts/wrangle_era5.py")
      length(.gribs)
    }
  ),

  # ===== Seasonal weather forecasts (ECMWF SEAS5) =====
  # The forecasts are the dataset seasonal-original-single-levels of the Copernicus Climate Data Store: every
  # ensemble member at 6-hourly steps, averaged over a box around Barcelona. They are downloaded outside the
  # pipeline (scripts/seasonal_6h_download.py, one issue per call: docs/running.md), and the pipeline reads the
  # files. To predict from a forecast, each member's hourly temperature is rebuilt from its 6-hourly values
  # and its daily minimum and maximum, the smart-trap model turns the member's weather into a daily citywide
  # signal, and the Mosquito Alert model turns that signal into a probability of presence
  # (make_seasonal_ma_outlook()).
  # --- The latest forecast and the outlook for the season in progress ----------
  # seasonal_grib_current is the forecast issued at the start of September 2026, the last one before the as-of
  # date. To use a later issue, change the file name. seasonal_csv_current converts it to a long table
  # (scripts/wrangle_seasonal.py); the command calls the Python of a virtual environment in .venv/ at the
  # project root.
  tar_target(
    name = seasonal_grib_current,
    command = "data/seasonal/6h/seasonal_ecmwf51_2026_09.grib",
    format = "file"
  ),
  tar_target(
    name = seasonal_csv_current,
    command = {
      system2(".venv/bin/python3", args = "scripts/wrangle_seasonal.py",
              env = paste0("SEASONAL_GRIB=", seasonal_grib_current))
      sub("\\.grib$", ".csv.gz", seasonal_grib_current)
    },
    format = "file"
  ),
  # One row per ensemble member and day: the temperatures at 00, 06, 12 and 18 UTC, the daily minimum and
  # maximum, the daily mean dewpoint and the daily mean wind speed (read_seasonal_subdaily()).
  tar_target(
    name = seasonal_daily_current,
    command = read_seasonal_subdaily(seasonal_csv_current)
  ),
  # The effort at which the smart-trap model is predicted on the citywide hourly grid, under observed and
  # forecast weather alike. Every citywide signal has to use this one value, or the signals come out on
  # different scales.
  tar_target(
    name = seasonal_test_pulse_ref,
    command = {
      # the mean number of test pulses per hour, summed over the devices ASPB 1 to 5 (about 7.53) ...
      m <- data.table::as.data.table(sts_hourly_citywide_era5_model_data_zt24)
      tp <- mean(m$test_pulse[m$test_pulse >= 2], na.rm = TRUE)
      tp <- ifelse(is.finite(tp) && tp >= 2, tp, 2)
      # ... divided by the cadence of those devices (2 pulses per operating hour): about 3.76
      # trap-equivalents. The smart-trap model's offset is 0 for one operating trap-hour, so the citywide
      # grid, which stands for those devices together, enters with an offset of log(3.76).
      legacy <- st_cadence$cadence[grepl("^ASPB [1-5]$", st_cadence$trap_ID)]
      tp / max(1, stats::median(legacy))
    }
  ),
  # As-issued smart-trap models. A forecast may use only what was known on its issue date, so the smart-trap
  # model is refitted on the trap-hours and the weather recorded before each issue date: the first of every
  # month from January to September, 2020 to 2026 (about 20 s each; only the summaries needed to predict are
  # kept). The model has no citywide year level, so an as-issued model differs from the model fit on all data
  # only in what the record up to that date says about the weather and seasonal curves
  # (R/st_as_issued_functions.R), and st_as_issued_levels, the table of the year levels that each refit knew,
  # is empty. An issue date with fewer than 5,000 trap-hours before it gives no model: the smart-trap record
  # starts in July 2020. scripts/run_seasonal_eval_sweep.R reads st_models_as_issued from the store.
  tar_target(
    name = st_models_as_issued,
    command = st_models_as_of(
      as.Date(sprintf("%d-%02d-01", rep(2020:2026, each = 9L), rep(1:9, times = 7L))),
      sts_hourly_era5_model_data_zt24, era5_bcn_hourly, merge_renames = FALSE)
  ),
  tar_target(name = st_as_issued_levels, command = st_as_of_levels(st_models_as_issued)),
  # The three models as of each 2026 issue date (1 January, 1 March, 1 May, 1 July and the first day of the
  # month of the latest forecast): the smart-trap model, the Mosquito Alert model fitted on the as-issued
  # smart-trap signal, and the BG trap model fitted on the as-issued Mosquito Alert predictor at the trap
  # sites, each on the records dated before the issue date (fit_chains_as_of()). About 4 minutes per date.
  # Each 2026 outlook is drawn with the models of its own issue date.
  tar_target(
    name = chains_as_issued_2026,
    command = fit_chains_as_of(
      as.Date(c("2026-01-01", "2026-03-01", "2026-05-01", "2026-07-01", format(min(as.Date(seasonal_daily_current$date)), "%Y-%m-01"))),
      st_hourly_model_data = sts_hourly_era5_model_data_zt24, era5_bcn_hourly = era5_bcn_hourly,
      obs_hourly_grid = sts_hourly_citywide_hourly_pred_grid_2018_2025, tp_ref = seasonal_test_pulse_ref,
      D = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid, W_barri = W_barri,
      prediction_points = prepared_prediction_points_100m,
      bg_wrangled = bg_wrangled, MA_daily_total = MA_daily_total, fixed_asdm_se = fixed_asdm_se,
      eta_clamp_prob = bg_eta_clamp_prob, with_bg = TRUE, keep = "slim", iter = 4000L,
      nchains = nchains, threads_per_chain = threads_per_chain, ncores = min(ncores, 8))
  ),
  # The outlook from the latest forecast: the forecast of the season in progress on the scale of the
  # probability of presence, from the models as of the issue date and the weather recorded before it. For every
  # forecast day it holds each ensemble member's probability (the posterior mean) and, over members and
  # posterior draws together, the median and the 5th and 95th percentiles. Like every outlook it is drawn at a
  # city-representative baseline: the Mosquito Alert model's fixed effects only (intercept, smart-trap signal
  # and distance to private green space, the last at its mean), with none of its grid-cell, neighbourhood,
  # land-cover or year effects.
  tar_target(
    name = seasonal_ma_outlook,
    command = {
      .t0 <- min(as.Date(seasonal_daily_current$date)); .ch <- st_as_of_pick(chains_as_issued_2026, .t0)
      make_seasonal_ma_outlook(
        seasonal_daily_current, data.table::as.data.table(era5_bcn_hourly)[as.Date(time_utc) < .t0],
        .ch$st, .ch$ma, n_members = Inf, ndraws_ma = 500L, test_pulse_ref = seasonal_test_pulse_ref)
    }
  ),

  # --- Skill of the presence forecasts (the "sweep"; built by a script) ---------
  # The sweep scores presence forecasts issued at the start of every month from January to September against
  # each year's observations, for the issue dates of 2018 to 2025 that have a smart-trap model
  # (run_seasonal_eval_sweep()). It takes about 2.2 hours, so it is not a target:
  # scripts/run_seasonal_eval_sweep.R builds it once the models exist and writes the file below, and the
  # pipeline reads the file and draws the figure. Run the script again whenever the models change
  # (docs/running.md).
  tar_target(
    name = seasonal_eval_sweep_file,
    command = "data/seasonal/seasonal_eval_sweep.Rds",
    format = "file"
  ),
  tar_target(
    name = seasonal_eval_sweep,
    # The file made by scripts/run_seasonal_eval_sweep.R. The command names the targets the script reads, so
    # that the file is read again after every refit, and guard_checkpoint() warns when the file is older than
    # one of them (it compares the times recorded in the file with those of the store) or than the as-of date.
    command = {
      D_mod_df_M10_sts_hourly_predictive_full; ST_MODEL_MAIN; MA_MODEL_MAIN
      guard_checkpoint(readRDS(seasonal_eval_sweep_file), seasonal_eval_sweep_file,
                       c("D_mod_df_M10_sts_hourly_predictive_full", "ST_MODEL_MAIN", "MA_MODEL_MAIN"),
                       end_date = end_date)
    }
  ),
  # One row per year of the sweep: the start and end of the season on the best-estimate presence curve, the
  # range of the starts and ends forecast by the issues that precede the event and reach it, and the mean
  # absolute error of each in days.
  tar_target(
    name = seasonal_boundary_dates_table,
    command = make_seasonal_boundary_table(seasonal_eval_sweep)
  ),
  # The same for the season in progress. The year's curve is the probability of presence to date followed by
  # the latest outlook, so the start is an observed date once it lies two weeks or more before the last day
  # observed, and the end is a projection. Each outlook's start and end are found with the threshold of that
  # curve.
  tar_target(
    name = seasonal_boundary_2026,
    command = make_seasonal_boundary_current_year(seasonal_overlay_extra_2026, seasonal_ma_outlook,
                                                  year = 2026L)
  ),
  # The figure of forecast skill, in two panels: the AUC of the presence forecasts for June to October by
  # issue month and by lead time, under the weather that occurred and under the forecast weather.
  tar_target(
    name = seasonal_skill_panels_fig,
    command = make_seasonal_skill_panels_plot(seasonal_eval_sweep, path_to_article_plots),
    format = "file"
  ),
  # The curves of the outlook figure for the season in progress: the probability of presence to date, from
  # the models fit on all data and the ERA5-Land weather of 2026, and the outlooks issued at the start of
  # January, March, May, July and September 2026 (for each forecast file on disk: the median and the 5th and
  # 95th percentiles over the ensemble members). All curves are at the city-representative baseline of
  # seasonal_ma_outlook.
  tar_target(
    name = seasonal_overlay_extra_2026,
    command = make_seasonal_overlay_extra_year(
      2026L, era5_bcn_hourly, MA_MODEL_MAIN, ST_MODEL_MAIN,
      seasonal_test_pulse_ref, inits = c(1L, 3L, 5L, 7L, 9L),
      chains_as_issued = chains_as_issued_2026)   # each 2026 outlook on the models of its own issue date
  ),
  # The outlook figure for the season in progress: the probability of presence to date, the latest outlook
  # with two nested bands (the spread across the ensemble members, and the total, which adds the Mosquito
  # Alert model's uncertainty) and the medians of the outlooks issued in May and in July, which show how the
  # earlier outlooks compare with the season as it unfolded.
  tar_target(
    name = seasonal_outlook_2026_multi_init_fig,
    command = make_seasonal_outlook_2026_multi_init_fig(
      seasonal_ma_outlook, seasonal_overlay_extra_2026, path_to_article_plots,
      year = 2026L, earlier_inits = c(5L, 7L)),
    format = "file"
  ),
  # --- Forecasts of past seasons against the best estimate (the "backtest"; built by a script) ---
  # For each season and each issue date, the three models are refitted on the records dated before the date and
  # run forward on the SEAS5 forecast, and the result is compared with the best estimate: the models fit on all
  # data, driven by the weather that occurred. The trajectories take one to three hours to build, depending on
  # the settings, so scripts/run_forecast_vs_best_estimate.R builds them and writes the file below, and the
  # pipeline reads it and draws the figures, as for the sweep. The file is not distributed with the code: it
  # has to be built before these targets can run (docs/running.md).
  tar_target(
    name = forecast_vs_best_estimate_file,
    command = "data/seasonal/forecast_vs_best_estimate.Rds",
    format = "file"
  ),
  tar_target(
    name = forecast_vs_best_estimate,
    # The file made by scripts/run_forecast_vs_best_estimate.R, read with the same guard as the sweep.
    command = {
      D_mod_df_M10_sts_hourly_predictive_full; ST_MODEL_MAIN; BG_MODEL_MAIN
      guard_checkpoint(readRDS(forecast_vs_best_estimate_file), forecast_vs_best_estimate_file,
                       c("D_mod_df_M10_sts_hourly_predictive_full", "ST_MODEL_MAIN", "BG_MODEL_MAIN"),
                       end_date = end_date)
    }
  ),
  # The figure of the forecasts against the best estimate, in expected BG trap counts: one panel per season, the
  # forecasts issued on 1 February, 1 April, 1 June and 1 August over the best estimate. The part of each
  # trajectory beyond the 180 days of the weather forecast runs on a climatology of the smart-trap signal; it
  # is drawn dotted only with show_tail = TRUE.
  tar_target(
    name = forecast_vs_best_estimate_bg_fig,
    command = make_forecast_vs_best_estimate_fig(
      forecast_vs_best_estimate, path_to_article_plots,
      years = 2021:2026, value = "bg", horizon_days = 180L, show_tail = FALSE,   # the complete seasons 2021 to 2025 and the season in progress; each forecast is drawn for the 180 days that are scored
      file = "forecast_vs_best_estimate_bg.png"),
    format = "file"
  ),
  # The forecast errors that the article quotes, by issue date: in magnitude (the mean expected catch over the
  # days forecast, as a ratio to the best estimate) and in the start, peak and end of the season. Three series
  # are scored: the forecasts, the same refitted models under the weather that occurred, and a benchmark, the
  # median of the earlier seasons (R/forecast_error_functions.R). forecast_errors_fig is the figure of these
  # errors, and forecast_errors_notes writes every value to notes/forecast_errors.md and to CSV files.
  tar_target(
    name = forecast_errors,
    command = backtest_forecast_errors(forecast_vs_best_estimate, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, horizon_days = 180L)
  ),
  tar_target(
    name = forecast_errors_fig,
    command = make_forecast_error_fig(forecast_errors, path_to_article_plots, file = "forecast_errors_by_cutoff.png"),
    format = "file"
  ),
  tar_target(
    name = forecast_errors_notes,
    command = write_forecast_error_notes(forecast_errors, dir = "notes"),
    format = "file"
  ),
  # The same forecasts on the scale of the probability of presence (the Mosquito Alert model): the forecast
  # figure of the article's main text. The count version above is its supplementary counterpart.
  tar_target(
    name = forecast_vs_best_estimate_ma_fig,
    command = make_forecast_vs_best_estimate_fig(
      forecast_vs_best_estimate, path_to_article_plots,
      years = 2021:2026, value = "ma", horizon_days = 180L, show_tail = FALSE,   # the same panels as the count figure
      file = "forecast_vs_best_estimate_ma.png"),
    format = "file"
  ),
  ### The season, and the figure of detections against the expected catch ####
  # seasonal_boundary_citywide holds the season dates of the article. A year's season is defined on the citywide
  # daily series of the 20 m lattice (predictions_ma_bg_citywide_ts), smoothed with a 28-day moving average: the
  # longest run of days above a threshold set 10% of the way from the year's off-season floor to its peak, with
  # gaps of up to 14 days merged (season_boundaries_series(); Materials and Methods, "Season Timing").
  # seasonal_boundary_citywide_notes writes the dates, and how they move with the threshold (10 to 33%), to
  # notes/seasonal_boundary_citywide.md and to CSV files. detections_vs_predictions_fig draws the days on which
  # each source (smart traps, BG traps, Mosquito Alert) detected the mosquito against that curve, one panel per
  # year, with each source's own season under a detection rule and the season defined above.
  tar_target(
    name = seasonal_boundary_citywide,
    command = season_boundaries_series(predictions_ma_bg_citywide_ts, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L)
  ),
  tar_target(
    name = seasonal_boundary_citywide_notes,
    command = write_seasonal_boundary_series_notes(seasonal_boundary_citywide,
      sens = season_threshold_sensitivity_series(predictions_ma_bg_citywide_ts), dir = "notes"),
    format = "file"
  ),
  tar_target(
    name = detections_vs_predictions_fig,
    command = make_detections_vs_predictions_fig(predictions_ma_bg_citywide_ts_hindsight, seasonal_boundary_citywide,   # the curve with each year's level; the season dates are those of the stored series (a year's own floor and peak set its threshold, so a level does not move them)
      sts_hourly, bg_raw_combined, mosquito_alert_data, path_to_article_plots, ma_k = 2L),
    format = "file"
  ),
  # --- The retrospective series with each year's level (R/season_level_functions.R) ---
  # No year-specific term enters a prediction, so the two daily series differ between years only through the
  # weather. For the article's figures of those series, each year's level is added as the BG catches support it.
  # BG_MODEL_YEAR_EFFECTS is the BG trap model refitted with a year effect and a trap effect beside its trap-year
  # intercepts; nothing is predicted with it. bg_year_levels are its year effects; a year without BG collections
  # (2019, 2026) gets the level of a typical year, with the uncertainty of a new year's effect. The two
  # *_hindsight targets are the stored daily summaries multiplied by the exponential of their year's level,
  # with the level's uncertainty combined into the 90% band. Among the targets, only the figures of the two
  # series and the figure of detections read them: the season dates, the forecasts, the maps and the comparison
  # with the risk zones use the predictions without a year level.
  tar_target(
    name = BG_MODEL_YEAR_EFFECTS,
    command = make_bg_year_effect_model(BG_MODEL_MAIN, iter = 4000L, chains = 4L, seed = 1L)
  ),
  tar_target(
    name = bg_year_levels,
    command = make_bg_year_levels(BG_MODEL_YEAR_EFFECTS, years = 2018:2026, seed = 1L)
  ),
  tar_target(
    name = predictions_ma_bg_citywide_ts_hindsight,
    command = apply_bg_year_levels(predictions_ma_bg_citywide_ts, bg_year_levels)
  ),
  tar_target(
    name = predictions_ma_bg_dates_barris_hindsight,
    command = apply_bg_year_levels(predictions_ma_bg_dates_barris_selected_barris_article, bg_year_levels)
  ),

  ### era5_hourly_processed: the monthly CSV files written by era5_hourly_wrangle, tracked as files ####
  tar_target(
    name = era5_hourly_processed,
    command = {
      list.files(
        "data/era5_hourly_processed",
        pattern = "era5_.*_all_variables\\.csv\\.gz$",
        recursive = TRUE,
        full.names = TRUE
      )
    },
    format = "file"
  ),

  ### era5_bcn_hourly: the hourly weather of Barcelona, one row per hour (UTC) and one column per variable ####
  # The observed weather used throughout: for the smart-trap model's trap-hours, for the citywide prediction
  # grid and as the "weather that occurred" of the forecast evaluations.
  tar_target(
    name = era5_bcn_hourly,
    command = make_era5_bcn_hourly(read_era5_hourly_processed(era5_hourly_processed))
  ),

  ## landcover codes
  ### landcover_codes: the codes and names of the Urban Atlas classes ####
  tar_target(
    name = landcover_codes,
    command = make_landcover_codes_from_ua(
      urban_atlas_2018 = urban_atlas_2018,
      urban_atlas_2021 = urban_atlas_2021
    )
  ),
  ### urban_atlas_2018: the land-cover polygons of Urban Atlas 2018, read from the downloaded package ####
  tar_target(
    name = urban_atlas_2018,
    command = read_urban_atlas_status_from_raw_zip(
      zip_file = urban_atlas_2018_zip_filename,
      reference_year = 2018
    )
  ),
  ### urban_atlas_2021: the same for Urban Atlas 2021 (its class codes are kept in the column code_2018) ####
  tar_target(
    name = urban_atlas_2021,
    command = read_urban_atlas_status_from_raw_zip(
      zip_file = urban_atlas_2021_zip_filename,
      reference_year = 2021
    )
  ),

  ## load car grid ####
  ### car_grid: the lattice of 400 m hexagons (polygons with grid_ID) ####
  tar_target(
    name = car_grid,
    command = read_rds(car_grid_filename) %>% mutate(grid_ID = as.character(grid_ID))
  ),
  ## load prediction_points ####
  ### prediction_points_20m: the 20 m lattice of prediction points, with its covariates ####
  tar_target(
    name = prediction_points_20m,
    command = fix_prediction_points_pop_density(read_rds(prediction_points_20m_filename), bcn_map_pop)   # the file's population density is replaced by that of each point's census section in persons per hectare, the unit of the model of sampling effort
  ),
  ### prediction_points_100m: the 100 m lattice ####
  tar_target(
    name = prediction_points_100m,
    command = fix_prediction_points_pop_density(read_rds(prediction_points_100m_filename), bcn_map_pop)   # population density in persons per hectare, as for the 20 m lattice
  ),

    ## load and wrangle smart trap data ####
  ### smart_trap_data: the earlier daily table of the smart traps ####
  tar_target(
    name = smart_trap_data,
    command = read_rds(smart_trap_data_filename)
  ),

  ### smart_trap_events_file: the smart-trap events, downloaded from the operator's platform ####
  # download_senscape_smart_trap_events() fetches the events of the Barcelona network's devices and appends
  # those recorded after the last one stored, without duplicates. It needs the platform's key
  # (docs/data-inputs.md). The command depends on no target that changes, so targets does not run it again by
  # itself, and the events do not follow the as-of date. To fetch new events, set the environment variable
  # FORCE_ST_DOWNLOAD, for example:
  #   FORCE_ST_DOWNLOAD=true Rscript -e 'targets::tar_make(smart_trap_events_file)'
  # For a complete download, delete data/smart_trap_events.Rds first. With NOWCAST_FREEZE_INPUTS set and the
  # file present, nothing is downloaded: the article's setting (docs/running.md).
  tar_target(
    name = smart_trap_events_file,
    command = if (nowcast_freeze_inputs && file.exists(smart_trap_events_filename)) smart_trap_events_filename else download_senscape_smart_trap_events(outfile = smart_trap_events_filename),   # frozen: no key is needed and nothing is appended after the as-of date
    format = "file",
    cue = tar_cue(mode = if (tolower(Sys.getenv("FORCE_ST_DOWNLOAD", "false")) %in% c("1", "true", "yes")) "always" else "thorough")
  ),

  ### smart_trap_events: the events, one row per classified insect or test pulse ####
  tar_target(
    name = smart_trap_events,
    command = read_rds(smart_trap_events_file)
  ),

  ### smart_trap_locations: the coordinates of the smart traps ####
  # A table of trap coordinates kept by hand (data/smart_trap_locations.csv). It is needed because the devices
  # installed from 2025 report a placeholder position in their events.
  tar_target(
    name = smart_trap_locations_filename,
    command = "data/smart_trap_locations.csv",
    format = "file"
  ),
  tar_target(
    name = smart_trap_locations,
    command = read_smart_trap_locations(smart_trap_locations_filename)
  ),

  ### sts_hourly: trap-hours, the events counted by device and hour ####
  # Females and males of Aedes and of Culex, and test pulses, for every hour in which a device sent anything.
  # The command names data_freshness so that the check of input dates runs first.
  tar_target(
    name = sts_hourly,
    command = { data_freshness; make_sts_hourly_from_events(smart_trap_events, exclude_trap_ids = st_excluded_devices) }   # the devices of st_excluded_devices (R/parameters.R) are left out by their labels
  ),

  ### sts_hourly_citywide and the three targets after it: the devices ASPB 1 to 5 summed into one series ####
  # These four targets hold the hourly sum over the five devices installed in 2020-2021 only, so the series ends
  # in 2025, when those devices stopped. The smart-trap model is not fitted on it: it is fitted on
  # sts_hourly_era5_model_data_zt24, which has every device, one row per trap-hour. The summed series gives
  # the reference effort of the citywide prediction grid (seasonal_test_pulse_ref) and the sunrise and sunset
  # times with which the figure of the model's effects puts the time-of-day curve on a clock axis.
  ### sts_hourly_citywide: the summed counts and test pulses by hour ####
  tar_target(
    name = sts_hourly_citywide,
    command = make_sts_hourly_citywide_from_traps(
      sts_hourly = sts_hourly,
      trap_ids = paste0("ASPB ", 1:5),
      city_trap_id = "ASPB_1to5_CITY"
    )
  ),

  ### sts_hourly_citywide_era5: the summed series joined to the ERA5-Land hours ####
  tar_target(
    name = sts_hourly_citywide_era5,
    command = merge_era5_hourly_with_sts_hourly(sts_hourly_citywide, era5_bcn_hourly)
  ),

  ### sts_hourly_citywide_era5_model_data: the same with the derived weather and sunrise and sunset columns ####
  tar_target(
    name = sts_hourly_citywide_era5_model_data,
    command = make_sts_hourly_era5_model_data(
      sts_hourly_era5 = sts_hourly_citywide_era5
    )
  ),

  ### sts_hourly_citywide_era5_model_data_zt24: the same with Zeitgeber time ####
  tar_target(
    name = sts_hourly_citywide_era5_model_data_zt24,
    command = add_zt24_midpoint(sts_hourly_citywide_era5_model_data)
  ),

  ### sts_hourly_era5: the trap-hours of every device joined to the ERA5-Land hours ####
  tar_target(
    name = sts_hourly_era5,
    command = merge_era5_hourly_with_sts_hourly(sts_hourly, era5_bcn_hourly)
  ),

  ### sts_hourly_era5_model_data: the trap-hours with the model's covariates ####
  # Temperature, relative humidity (from temperature and dewpoint) and wind speed of the hour, and sunrise and
  # sunset at the trap. Hours with neither a test pulse nor a mosquito are dropped (the device was probably
  # off), as are hours without weather.
  tar_target(
    name = sts_hourly_era5_model_data,
    command = make_sts_hourly_era5_model_data(
      sts_hourly_era5 = sts_hourly_era5
    )
  ),

  ### sts_hourly_era5_model_data_zt24: the data of the smart-trap model ####
  # Adds Zeitgeber time at the middle of each hour: 0 at sunrise and 12 at sunset, with day and night each
  # scaled to 12 hours (add_zt24_midpoint()).
  tar_target(
    name = sts_hourly_era5_model_data_zt24,
    command = add_zt24_midpoint(sts_hourly_era5_model_data)
  ),

  ### plot_bcn_map_all_sources_used_in_models: map of the Mosquito Alert presences, the BG trap sites and the sites of the smart traps in the model ####
  tar_target(
    name = plot_bcn_map_all_sources_used_in_models,
    command = render_bcn_map_all_sources_used_in_models(
      bcn_map_perimeter = bcn_map_perimeter,
      bcn_map = bcn_map,
      mosquito_alert_data = mosquito_alert_data %>% filter(presence == TRUE),
      bg_trap_data = bg_trap_data,
      bg_model_data = bg_model_data,
      bg_wrangled = bg_wrangled,
      smart_trap_events = smart_trap_events,
      smart_trap_locations = smart_trap_locations,
      model_trap_ids = unique(as.character(sts_hourly_era5_model_data_zt24$trap_ID)),
      sts_daily_D = sts_daily_D,
      start_date = start_date,
      end_date = end_date,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### ST_MODEL_INLA: the smart-trap model (INLA; hourly counts of Aedes females, one row per trap-hour) ####
  # Negative binomial, with a smooth of the hour's temperature (rw2), cyclic smooths of the time of day in
  # Zeitgeber time and of the week of the year (rw2), linear terms for wind speed, the day's mean relative
  # humidity and the mean relative humidity of the preceding 30 days, and two iid intercepts, one per device
  # and one per device and year (make_st_model_inla(); Materials and Methods, "Smart Trap Model"). The intercepts
  # absorb the large differences in catch rate between devices (about 7-fold) and between a device's years, so
  # that devices can join and leave the network. Both are left out of every prediction: the citywide signal is
  # that of an average device and has no year level, and seasons differ only through their weather. The model
  # is not spatial (one weather series for the city), so the devices' locations do not enter.
  ### st_cadence: the test-pulse cadence of each device ####
  # The pulses per hour that each device sends most often over its whole record: 2 on the devices ASPB 1 to 5,
  # 1 on every device installed from 2025 (st_device_cadence()). The smart-trap model keeps the trap-hours in
  # which a device sent its full complement of pulses and uses an offset of 0, so an operating hour counts as
  # one hour on both generations of hardware. The function warns when the commonest pulse count of a month in
  # season differs from the device's cadence, as a change of firmware would make it. The target is not named
  # after its function because a target may not share its name with a function.
  tar_target(
    name = st_cadence,
    command = st_device_cadence(sts_hourly_era5_model_data_zt24)
  ),
  tar_target(
    name = ST_MODEL_INLA,
    command = make_st_model_inla(sts_hourly_era5_model_data_zt24, era5_bcn_hourly,
                                 cadence = st_cadence, merge_renames = FALSE)
  ),

# ST_MODEL_MAIN: the smart-trap model under its common name ####
  # ST_MODEL_MAIN is the name under which the other targets read the smart-trap model.
  tar_target(
    name = ST_MODEL_MAIN,
    command = ST_MODEL_INLA
  ),

  ### sts_daily_D: the earlier daily smart-trap table with season flags ####
  # Read by sts_daily_preds and passed to the map of observation sites.
  tar_target(
    name = sts_daily_D,
    command = make_sts_daily_D(smart_trap_data=smart_trap_data, start_date = start_date)
  ),
  ### bg_raw_combined: the BG trap collections, read from the field workbooks in data/raw/bg_trap_data/ ####
  tar_target(
    name = bg_raw_combined,
    command = make_bg_raw_combined(bg_trap_data_dir = "data/raw/bg_trap_data")
  ),

  ### Socio-economic and population covariates, built from public sources (docs/data-inputs.md) ####
  # bcn_map_pop: the census sections with their population density, from the city's GeoJSON of administrative
  # units and the municipal register of inhabitants. bcn_demog, bcn_income and bcn_gini: INE's tables of
  # demography, income and the Gini index by census section.
  tar_target(
    name = bcn_units_adm_filename,
    command = "data/raw/cartography/BCN_UNITATS_ADM/0301100100_UNITATS_ADM_POLIGONS.json",
    format = "file"
  ),
  tar_target(
    name = padron_scensal_filename,
    command = "data/raw/demography/2020_10_TAULA_MAP_SCENSAL.csv",
    format = "file"
  ),
  tar_target(
    name = bcn_demog_csv_filename,
    command = "data/raw/demography/30904.csv",
    format = "file"
  ),
  tar_target(
    name = bcn_income_csv_filename,
    command = "data/raw/demography/30896.csv",
    format = "file"
  ),
  tar_target(
    name = bcn_gini_csv_filename,
    command = "data/raw/demography/37686.csv",
    format = "file"
  ),
  tar_target(
    name = bcn_map_pop,
    command = make_bcn_map_pop(bcn_units_adm_filename, padron_scensal_filename)
  ),
  tar_target(
    name = bcn_demog,
    command = make_bcn_demog(bcn_demog_csv_filename)
  ),
  tar_target(
    name = bcn_income,
    command = make_bcn_renta_wide(bcn_income_csv_filename)
  ),
  tar_target(
    name = bcn_gini,
    command = make_bcn_renta_wide(bcn_gini_csv_filename)
  ),

  ### bg_raw_weather: the BG trap collections with their weather ####
  # Averages over each collection's deployment and rolling summaries at the collection date, from the daily
  # ERA5-Land tables (make_bg_with_weather()).
  tar_target(
    name = bg_raw_weather,
    command = {
      suppressMessages(library(pbapply))
      make_bg_with_weather(
        bg_raw                    = bg_raw_combined,
        bcn_weather_daily         = bcn_weather_daily,
        bcn_weather_lags_7d       = bcn_weather_lags_7d,
        bcn_weather_lags_14d      = bcn_weather_lags_14d,
        bcn_weather_lags_21d_lag7 = bcn_weather_lags_21d_lag7,
        bcn_weather_lags_30d      = bcn_weather_lags_30d
      )
    }
  ),
  ### bg_wrangled: the BG trap collections with their spatial covariates ####
  # Land cover, census and socio-economic covariates, the distance to private green space and the hexagon of
  # the Mosquito Alert model, followed by the winter pseudo-zero rows (make_bg_with_spatial()).
  tar_target(
    name = bg_wrangled,
    command = make_bg_with_spatial(
      bg_weather    = bg_raw_weather,
      ua_2018       = urban_atlas_2018,
      ua_2021       = urban_atlas_2021,
      bcn_map_pop   = bcn_map_pop,
      private_green = private_green,
      bcn_demog     = bcn_demog,
      bcn_gini      = bcn_gini,
      bcn_income    = bcn_income,
      sts_hourly    = sts_hourly,
      car_grid      = car_grid,
      landcover_cutoff_date = landcover_cutoff_date
    ) %>%
      # The BG series ends where the collections end; this filter only keeps a collection with a mistyped
      # date after the as-of date out of the analysis.
      dplyr::filter(.data$date <= end_date)
  ),

  ### bg_trap_data: the earlier daily table of the BG traps ####
  # A prepared file (docs/data-inputs.md). The models do not use it: the BG trap model is fitted on the
  # collections read from the field workbooks (bg_raw_combined). It is read by the map of observation sites,
  # by the check of input dates (which only warns about it) and by bg_st.
  tar_target(
    name = bg_trap_data,
    command = read_rds(bg_trap_data_filename)
  ),
  ### bg_st and bg: the earlier BG table with the private green spaces, the hexagons and the storm drains ####
  # bg_st adds the distance to the nearest private green space and the hexagon of each trap; bg adds whether
  # the trap lies within 200 m or 500 m of a drain with water or Aedes activity in that year. No other target
  # reads them.
  tar_target(
    name = bg_st,
    command = make_bg_st(bg_trap_data=bg_trap_data, private_green=private_green, car_grid = car_grid)
  ),

  tar_target(
    name = bg,
    command = make_bg(bg_st=bg_st, drains_yearly_water_buff200 = drains_yearly_water_buff200, drains_yearly_water_buff500 = drains_yearly_water_buff500)
  ),

  ### bg_model_data: the data of the BG trap model ####
  # The collections (bg_wrangled) joined to the Mosquito Alert predictor (eta) over each collection's trapping
  # window at the trap (ma_bg_preds_sds) and to the citywide smart-trap signal (make_bg_model_data()). The
  # command names data_freshness so that the check of input dates runs first.
  tar_target(
    name = bg_model_data,
    command = { data_freshness; make_bg_model_data(
      bg = bg_wrangled,
      ma_bg_preds_sds = ma_bg_preds_sds,
      M10 = MA_MODEL_MAIN,
      MA_daily_total = MA_daily_total,
      sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025
    ) }
  ),

  ## load and wrangle mosquito alert data ####
  ### malert_reports_api: the Mosquito Alert reports, from the extract of the project's internal interface ####
  # The extract (malert_api_file; not public, docs/data-inputs.md) put into the columns of the public dataset.
  # A presence is a report of Ae. albopictus validated by an expert or, for recent reports not yet reviewed,
  # classified as such with high confidence by the automatic classifier (make_malert_reports_from_api()).
  # The extract holds only the current version of each report, and it keeps the participant's identifier,
  # which the refits below need.
  tar_target(
    name = malert_reports_api,
    command = make_malert_reports_from_api(malert_api_file)
  ),
  ### malert_reports_api_dedup: at most one presence per participant, hexagon and day ####
  # For the refits that test the dependence on prolific participants (see "Reports collapsed by participant"
  # below).
  tar_target(
    name = malert_reports_api_dedup,
    command = make_malert_reports_from_api(malert_api_file, car_grid = car_grid,
                                           dedup_unit = "day")
  ),
  ### malert_reports_api_dedup_week and _year: at most one presence per participant, hexagon and week or year ####
  # Collapsing by day barely affects a participant who reports daily from one cell; collapsing by week or
  # by year leaves one presence per period, so these refits test how much the spatial effects and the set of
  # high-risk cells depend on prolific participants.
  tar_target(
    name = malert_reports_api_dedup_week,
    command = make_malert_reports_from_api(malert_api_file, car_grid = car_grid,
                                           dedup_unit = "week")
  ),
  tar_target(
    name = malert_reports_api_dedup_year,
    command = make_malert_reports_from_api(malert_api_file, car_grid = car_grid,
                                           dedup_unit = "year")
  ),
  ### mosquito_alert_data_file: the presences and pseudoabsences of the Mosquito Alert model, with their covariates ####
  # The presences are those of malert_reports_api within the city. There are ten pseudoabsences per presence
  # (sampling_factor), allocated to years in proportion to the year's expected sampling effort and placed on
  # the 20 m lattice in proportion to the effort that the model of sampling effort (asdm_main) predicts there,
  # with a fixed seed (make_mosquito_alert_data_from_zenodo_bcn()). Written to data/proc/.
  tar_target(
    name = mosquito_alert_data_file,
    command = write_mosquito_alert_data_from_zenodo_bcn(
      outfile = mosquito_alert_data_filename,
      malert_reports_zenodo = malert_reports_api,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018,
      urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells,
      bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily,
      private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid,
      asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"),
      end_date = end_date, # the as-of date (make_end_date())
      tiger_certainty_min = 1,
      sampling_factor = 10,
      seed = kfold_seed,
      ndraws_asdm = 200,
      landcover_cutoff_date = landcover_cutoff_date
    ),
    format = "file"
  ),

  ### mosquito_alert_data: the presences and pseudoabsences, read from that file ####
  tar_target(
    name = mosquito_alert_data,
    command = read_rds(mosquito_alert_data_file)
  ),

  ### malert_reports_zenodo_file: the public Mosquito Alert report dataset, downloaded from Zenodo ####
  # download_malert_reports_zenodo() downloads the latest version unless the file on disk is less than 7 days
  # old. It is read by malert_reports_zenodo (below) and by the local refit of the model of sampling effort
  # (asdm_training_data_local). With NOWCAST_FREEZE_INPUTS set and the file present, nothing is downloaded.
  tar_target(
    name = malert_reports_zenodo_file,
    command = if (nowcast_freeze_inputs && file.exists(malert_reports_zenodo_filename)) malert_reports_zenodo_filename else download_malert_reports_zenodo(outfile = malert_reports_zenodo_filename),
    format = "file"
  ),

  ### refresh_malert_reports_zenodo_file: downloads the Mosquito Alert dataset from Zenodo again, on request ####
  # No other target depends on it. tar_make() without target names considers every target, so the cue
  # mode "never" keeps it from downloading on every run. To download, run
  # targets::tar_invalidate("refresh_malert_reports_zenodo_file") and then
  # targets::tar_make("refresh_malert_reports_zenodo_file").
  tar_target(
    name = refresh_malert_reports_zenodo_file,
    command = {
      # In a fresh store this target runs once whatever its cue (mode "never" only skips a target that already
      # exists), and it would then download the dataset over the frozen file. Under NOWCAST_FREEZE_INPUTS it
      # only writes its marker.
      if (!nowcast_freeze_inputs) download_malert_reports_zenodo(outfile = malert_reports_zenodo_filename)
      marker <- file.path("data", "proc", "refresh_malert_reports_zenodo_file.done")
      dir.create(dirname(marker), recursive = TRUE, showWarnings = FALSE)
      writeLines(as.character(Sys.time()), marker)
      marker
    },
    format = "file",
    cue = tar_cue(mode = "never")
  ),

  ### malert_reports_zenodo: the public Mosquito Alert report dataset, read from that file ####
  # scripts/make_ma_open_presences.R reads it to count how many of the released presence records the public
  # dataset holds.
  tar_target(
    name = malert_reports_zenodo,
    command = read_rds(malert_reports_zenodo_file)
  ),

  ### malert_api_file: the extract of Mosquito Alert reports from the project's internal interface (not public) ####
  # A file input: the pipeline reads it and does not write it (docs/data-inputs.md).
  tar_target(
    name = malert_api_file,
    command = "data/proc/malert_reports_api.csv",
    format = "file"
  ),

  ### MA_daily_total: the number of presences on each day ####
  tar_target(
    name = MA_daily_total,
    command = make_MA_daily_total(mosquito_alert_data)
  ),
  
  ### D_mod_df: the presences and pseudoabsences with land-cover codes at three levels of detail ####
  tar_target(
    name = D_mod_df,
    command = make_D_mod_df(mosquito_alert_data)
  ),

  ### D_mod_df_M10_base: the model frame of the Mosquito Alert model without the smart-trap columns ####
  # It gives the median sampling effort of the training data (fixed_asdm_se) and the neighbourhoods of the
  # adjacency matrix (W_barri).
  tar_target(
    name = D_mod_df_M10_base,
    command = make_D_mod_df_M10_base(D_mod_df)
  ),
  ### D_mod_df_M10: the same with the daily smart-trap columns of sts_daily_preds_agg and a season flag ####
  # Read by the weekly comparison of the three sources (raw_comparison_data).
  tar_target(
    name = D_mod_df_M10,
    command = make_D_mod_df_M10(D_mod_df, sts_daily_preds_agg)
  ),

  ### MA_MODEL_INLA: the Mosquito Alert model (INLA), with its predicted surface for every hexagon and year ####
  # Bernoulli, presences against pseudoabsences: the citywide smart-trap signal and the distance to the
  # nearest private green space as fixed effects, a land-cover random intercept (code_2018), a BYM2 field on
  # the 400 m hexagons, a citywide year effect and a type IV (Knorr-Held) interaction of neighbourhood and year
  # (make_ma_model_inla(); Materials and Methods, "Mosquito Alert Model"). There is no effort offset: sampling
  # effort enters through the placement of the pseudoabsences. The citywide year effect is an exchangeable
  # nuisance intercept (the year's reports per unit of estimated effort); it stays in the fit and is left out
  # of every prediction. The smart-trap model likewise has device-by-year nuisance intercepts and no citywide
  # year level (make_st_model_inla()), so the only year-specific term that reaches a prediction is the
  # neighbourhood-by-year interaction.
  tar_target(
    name = MA_MODEL_INLA,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full,
      car_grid = car_grid,
      W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m
    )
  ),

  ### D_mod_df_M10_sts_hourly_predictive_full: the data of the Mosquito Alert model ####
  # The presences and pseudoabsences with the citywide smart-trap signal of their date (st_hr_total_pp, from
  # sts_hourly_citywide_daily_preds_predictive_full_2018_2025). The signal is the smart-trap model predicted
  # once for the city, on the citywide hourly grid at the reference effort, so it is on the same scale as the
  # signal that the BG trap model and every prediction use. The command names data_freshness so that the
  # check of input dates runs first.
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full,
    command = { data_freshness; make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df,
      sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025
    ) }
  ),

  # ===== Reports collapsed by participant: refits of the Mosquito Alert model =====
  # The model counts every report, so a participant who reports many times from one hexagon adds many
  # presences there. Each refit repeats the chain of the model fit on all data (presences and pseudoabsences,
  # model frame, model) on the reports collapsed to at most one per participant, hexagon and day, week or
  # year. ma_dedup_ri_comparison compares the grid-cell effects with those of the model fit on all data (a
  # supplementary figure), and ma_dedup_riskzone_table the membership of the top cells (written to
  # notes/riskzone_dedup_stability.csv). Materials and Methods, "Grid-Cell Intercepts: Credibility,
  # Corroboration, and Robustness". The first refit: collapsed by day.
  tar_target(
    name = mosquito_alert_data_dedup,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api_dedup,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_dedup, command = make_D_mod_df(mosquito_alert_data_dedup)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_dedup,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_dedup, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_dedup,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_dedup,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  # ---- The refits collapsed by week and by year (the same chain) ----
  tar_target(
    name = mosquito_alert_data_dedup_week,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api_dedup_week,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_dedup_week, command = make_D_mod_df(mosquito_alert_data_dedup_week)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_dedup_week,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_dedup_week, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_dedup_week,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_dedup_week,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  tar_target(
    name = mosquito_alert_data_dedup_year,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api_dedup_year,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_dedup_year, command = make_D_mod_df(mosquito_alert_data_dedup_year)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_dedup_year,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_dedup_year, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_dedup_year,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_dedup_year,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  # The figure: one panel for each collapse (day, week, year).
  tar_target(
    name = ma_dedup_ri_comparison,
    command = make_ma_dedup_ri_comparison(
      MA_MODEL_MAIN,
      list(`day` = MA_MODEL_INLA_dedup, `week` = MA_MODEL_INLA_dedup_week,
           `year` = MA_MODEL_INLA_dedup_year),
      path_to_article_plots),
    format = "file"
  ),
  # The ranks of the cells and their membership of the top decile under each collapse (a table in notes/).
  tar_target(
    name = ma_dedup_riskzone_table,
    command = make_ma_dedup_riskzone_table(
      MA_MODEL_MAIN,
      list(`day` = MA_MODEL_INLA_dedup, `week` = MA_MODEL_INLA_dedup_week,
           `year` = MA_MODEL_INLA_dedup_year),
      out_csv = "notes/riskzone_dedup_stability.csv"),
    format = "file"
  ),

  # ===== Robustness to the sampling-effort denominator =====
  # The Mosquito Alert model treats sampling effort as known, so an error in the effort shifts a cell's
  # effect without widening its interval; and in cells with few pseudoabsences (a third of the city has 3 or
  # fewer) a handful of reports gives a large ratio. Two probes, each the same chain as the refits above:
  #   seed2, seed3  pseudoabsences drawn again with other seeds (the Monte Carlo noise of the draw);
  #   effortfloor   every point's spatial effort weight raised to at least the citywide median before the
  #                 draw (a bound on underestimated effort).
  # ma_effort_robustness flags, for every cell, whether its credibility holds under the re-seeds
  # (seed_stable) and under the floor (effort_robust); with the corroboration by participants and the share
  # of the cell inside the city, these give the reliability standard of the article (Materials and Methods,
  # "Grid-Cell Intercepts: Credibility, Corroboration, and Robustness"). ma_effort_robustness_fig compares
  # the grid-cell effects of the refits with the model fit on all data, and ma_riskmap_fragility_fig is the
  # risk map with the reliable cells marked.
  tar_target(
    name = mosquito_alert_data_seed2,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed + 1L,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_seed2, command = make_D_mod_df(mosquito_alert_data_seed2)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_seed2,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_seed2, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_seed2,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_seed2,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  tar_target(
    name = mosquito_alert_data_seed3,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed + 2L,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_seed3, command = make_D_mod_df(mosquito_alert_data_seed3)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_seed3,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_seed3, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_seed3,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_seed3,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  tar_target(
    name = mosquito_alert_data_effortfloor,
    command = make_mosquito_alert_data_from_zenodo_bcn(
      malert_reports_zenodo = malert_reports_api,
      prediction_points_20m = prediction_points_20m,
      urban_atlas_2018 = urban_atlas_2018, urban_atlas_2021 = urban_atlas_2021,
      bcn_cells = bcn_cells, bcn_perimeter = bcn_map_perimeter,
      trs_daily = trs_daily, private_green = private_green,
      drains_yearly_all = drains_yearly_all,
      drains_yearly_water_buff200 = drains_yearly_water_buff200,
      drains_yearly_water_buff500 = drains_yearly_water_buff500,
      car_grid = car_grid, asdm_main = asdm_main,
      start_date = as.Date("2018-01-01"), end_date = end_date,
      tiger_certainty_min = 1, sampling_factor = 10, seed = kfold_seed, effort_floor_quantile = 0.5,
      ndraws_asdm = 200, landcover_cutoff_date = landcover_cutoff_date)
  ),
  tar_target(name = D_mod_df_effortfloor, command = make_D_mod_df(mosquito_alert_data_effortfloor)),
  tar_target(
    name = D_mod_df_M10_sts_hourly_predictive_full_effortfloor,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df_effortfloor, sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025)
  ),
  tar_target(
    name = MA_MODEL_INLA_effortfloor,
    command = make_ma_model_inla(
      D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full_effortfloor,
      car_grid = car_grid, W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m)
  ),
  tar_target(
    name = ma_effort_robustness,
    command = make_ma_effort_robustness(
      MA_MODEL_MAIN,
      list(seed2 = MA_MODEL_INLA_seed2, seed3 = MA_MODEL_INLA_seed3,
           effortfloor = MA_MODEL_INLA_effortfloor,
           dedup_year = MA_MODEL_INLA_dedup_year),
      ma_model_data = D_mod_df_M10_sts_hourly_predictive_full,
      car_grid = car_grid, city_perimeter = bcn_map_perimeter,
      user_counts = make_ma_cell_user_counts(malert_api_file, car_grid),
      gate_term = "static")
  ),
  ### Split-sample stability: the spatial field estimated from disjoint sets of years ####
  # The Mosquito Alert model is refitted on 2018-2021 and on 2022-2025, and the two spatial fields are
  # compared (Supplementary Text, "Stability of the Spatial Pattern Over Time").
  tar_target(
    name = MA_MODEL_INLA_half1,
    command = make_ma_model_inla_years(
      D_mod_df = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid,
      W_barri = W_barri, prepared_prediction_points = prepared_prediction_points_100m,
      years = 2018:2021)
  ),
  tar_target(
    name = MA_MODEL_INLA_half2,
    command = make_ma_model_inla_years(
      D_mod_df = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid,
      W_barri = W_barri, prepared_prediction_points = prepared_prediction_points_100m,
      years = 2022:2025)
  ),
  # The interleaved split (odd and even years) is the noise floor of the temporal split: it spans the same
  # period and the two halves share no observations.
  tar_target(
    name = MA_MODEL_INLA_odd,
    command = make_ma_model_inla_years(
      D_mod_df = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid,
      W_barri = W_barri, prepared_prediction_points = prepared_prediction_points_100m,
      years = c(2018, 2020, 2022, 2024))
  ),
  tar_target(
    name = MA_MODEL_INLA_even,
    command = make_ma_model_inla_years(
      D_mod_df = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid,
      W_barri = W_barri, prepared_prediction_points = prepared_prediction_points_100m,
      years = c(2019, 2021, 2023, 2025))
  ),
  tar_target(
    name = ma_split_half_stability,
    command = make_ma_split_stability(
      MA_MODEL_MAIN,
      list(temporal = list(a = MA_MODEL_INLA_half1, b = MA_MODEL_INLA_half2,
                           labels = c("2018-2021", "2022-2025")),
           interleaved = list(a = MA_MODEL_INLA_odd, b = MA_MODEL_INLA_even,
                              labels = c("odd years", "even years"))))
  ),
  tar_target(
    name = ma_split_half_fig,
    command = make_ma_split_half_fig(ma_split_half_stability, path_to_article_plots),
    format = "file"
  ),
  # The model-free counterpart: the consistency of the cells' raw presence rates between the two halves of the
  # period, against every balanced grouping of the years into two halves.
  tar_target(
    name = ma_raw_split_consistency,
    command = make_ma_raw_split_consistency(D_mod_df_M10_sts_hourly_predictive_full,
                                            years = 2018:2025, min_rows = 10L)
  ),
  tar_target(
    name = ma_effort_robustness_fig,
    command = make_ma_dedup_ri_comparison(
      MA_MODEL_MAIN,
      list(`seed 2` = MA_MODEL_INLA_seed2, `seed 3` = MA_MODEL_INLA_seed3,
           `effort floor (median)` = MA_MODEL_INLA_effortfloor),
      path_to_article_plots, file_name = "ma_effort_robustness_ri_comparison.png",
      label_fmt = "refit: %s"),
    format = "file"
  ),
  tar_target(
    name = ma_riskmap_fragility_fig,
    command = make_ma_riskmap_fragility_fig(
      MA_MODEL_MAIN, ma_effort_robustness, car_grid, path_to_article_plots),
    format = "file"
  ),

  ## load trs daily (Mosquito Alert sampling effort) ####
  ### trs_daily_file: Mosquito Alert's daily sampling effort, downloaded from Zenodo and cached ####
  # Like the smart-trap events, the file does not follow the as-of date: tar_make() keeps the copy already
  # downloaded. The effort places the pseudoabsences, so the Mosquito Alert model has no pseudoabsences after
  # the last date of the effort table; the check of input dates (data_freshness) stops the run when that date
  # is more than 10 days before the as-of date. To download again, use refresh_trs_daily_file (below).
  # trs_zenodo_doi names one version of the dataset, and download_trs_daily_zenodo() records the version it
  # read next to the data.
  tar_target(
    name = trs_daily_file,
    # The open dataset, read from Zenodo (the DOI set above). Do not overwrite the output file to substitute
    # other data: this target writes it again from the Zenodo version. To change the source, change the
    # constants above.
    command = if (nowcast_freeze_inputs && file.exists(trs_daily_filename)) trs_daily_filename else download_trs_daily_zenodo(
      outfile = trs_daily_filename,
      doi = trs_zenodo_doi,
      zenodo_filename = trs_zenodo_filename,
      cache_dir = trs_zenodo_cache_dir,
      keep_cols = trs_daily_columns,
      quiet = TRUE
    ),
    format = "file"
  ),

  ### refresh_trs_daily_file: downloads the sampling effort again, on request ####
  # As refresh_malert_reports_zenodo_file: no other target depends on it, and the cue mode "never" keeps it
  # from downloading on every run. To download, run targets::tar_invalidate("refresh_trs_daily_file") and
  # then targets::tar_make("refresh_trs_daily_file").
  tar_target(
    name = refresh_trs_daily_file,
    command = {
      # In a fresh store this target runs once whatever its cue (mode "never" only skips a target that already
      # exists), and it would then download the dataset over the frozen file. Under NOWCAST_FREEZE_INPUTS it
      # only writes its marker.
      if (!nowcast_freeze_inputs) download_trs_daily_zenodo(
        outfile = trs_daily_filename,
        doi = trs_zenodo_doi,
        zenodo_filename = trs_zenodo_filename,
        cache_dir = trs_zenodo_cache_dir,
        keep_cols = trs_daily_columns,
        quiet = TRUE
      )
      marker <- file.path("data", "proc", "refresh_trs_daily_file.done")
      dir.create(dirname(marker), recursive = TRUE, showWarnings = FALSE)
      writeLines(as.character(Sys.time()), marker)
      marker
    },
    format = "file",
    cue = tar_cue(mode = "never")
  ),
  ### trs_daily: the daily sampling effort of the cells that cover Barcelona, from 2018 to the as-of date ####
  tar_target(
    name = trs_daily,
    command = read_rds(trs_daily_file) %>%
      dplyr::filter(
        .data$TigacellID %in% bcn_cells,
        .data$date >= as.Date("2018-01-01"),
        .data$date <= end_date # the as-of date; it also drops any record dated in the future
      )
  ),

  ## load Barcelona sampling cells ####
  ### bcn_cells: the IDs of the 0.025-degree sampling-effort cells that cover the city ####
  tar_target(
    name = bcn_cells,
    command = read_rds(bcn_cells_filename)
  ),
  ## load asdm main ####
  ### asdm_main_legacy: the fitted model of sampling effort, read from file ####
  tar_target(
    name = asdm_main_legacy,
    command = read_rds(asdm_main_model_from_citsci_spatial_bias_filename)
  ),

  ### asdm_main: the model of sampling effort used downstream ####
  # The fitted model read from file, the article's setting, or the local refit when use_asdm_main_local is
  # TRUE (see the switches above).
  tar_target(
    name = asdm_main,
    command = if (isTRUE(use_asdm_main_local)) {
      if (!isTRUE(build_asdm_local) || is.null(asdm_main_local)) {
        stop("use_asdm_main_local=TRUE requires build_asdm_local=TRUE and a non-NULL asdm_main_local")
      }
      asdm_main_local
    } else {
      asdm_main_legacy
    }
  ),
  
  ### barri_polys: the polygons of the 73 neighbourhoods ####
  tar_target(
    name = barri_polys,
    command = bcn_map %>% filter(CONJ_DESCR == "Barris")
  ),
  
  ## calculate fixed_asdm_se ####
  ### fixed_asdm_se: the median sampling effort of the Mosquito Alert model's training data ####
  # Every prediction point is given this effort (0.5 if there is none to take the median of).
  tar_target(
    name = fixed_asdm_se,
    command = {
      x <- D_mod_df_M10_base$asdm_sampling_effort
      x <- x[is.finite(x)]
      if (length(x) == 0) 0.5 else stats::median(x)
    }
  ),

  ## prepared prediction points ####
  ### prepared_prediction_points_20m: the 20 m lattice with every covariate the models need ####
  # The lattice is repeated for each year of the storm-drain data, the only covariates that vary by year;
  # the predictions take one copy (year == 2023). Only neighbourhoods present in the model frame are kept
  # (make_prepared_prediction_points()).
  tar_target(
    name = prepared_prediction_points_20m,
    command = make_prepared_prediction_points(fixed_asdm_se=fixed_asdm_se, barri_polys=barri_polys, D_mod_df_M10=MA_MODEL_DATA, car_grid=car_grid, prediction_points = prediction_points_20m, private_green=private_green, drains_yearly_water_buff200=drains_yearly_water_buff200, drains_yearly_water_buff500=drains_yearly_water_buff500)
  ),

  ### prepared_prediction_points_100m: the same for the 100 m lattice ####
  # The Mosquito Alert model and its refits summarise it by hexagon for their prediction rows.
  tar_target(
    name = prepared_prediction_points_100m,
    command = make_prepared_prediction_points(fixed_asdm_se=fixed_asdm_se, barri_polys=barri_polys, D_mod_df_M10=MA_MODEL_DATA, car_grid=car_grid, prediction_points = prediction_points_100m, private_green=private_green, drains_yearly_water_buff200=drains_yearly_water_buff200, drains_yearly_water_buff500=drains_yearly_water_buff500)
  ),
  
  ### W_barri: the adjacency matrix of the neighbourhoods (queen contiguity), for the neighbourhood terms ####
  tar_target(
    name = W_barri,
    command = make_W_barri(barri_polys, D_mod_df_M10_base)
  ),
  
# mosquito alert models ####

### The alternative Mosquito Alert model with a random intercept for each grid cell and year (brms) ####
# Not the model of the article's results: the specification the supplementary text sets against it
# (make_M10_poly_sts_hourly_total_pp_no_interaction_me() in R/model_functions.R). It is read under the name
# MA_MODEL_GRID_RI (below).
tar_target(
  name = M10_sts_citywide_total_pp_poly_no_interaction_me_full_weather_ready,
  command = make_M10_poly_sts_hourly_total_pp_no_interaction_me(
    D_mod_df_M10_sts_hourly_predictive = MA_MODEL_DATA,
    W_barri = W_barri,
    nchains = nchains,
    threads_per_chain = threads_per_chain,
    iter = 2000
  )
),

# ===========================================================================
# The names under which the other targets read the models
# ---------------------------------------------------------------------------
# The models of the article's results:
#   MA_MODEL_MAIN = MA_MODEL_INLA  (the Mosquito Alert model: INLA, space-time on hexagons and neighbourhoods)
#   ST_MODEL_MAIN = ST_MODEL_INLA  (the smart-trap model: INLA, hourly negative binomial; defined above)
#   BG_MODEL_MAIN = the BG trap model (brms and CmdStan, with the Mosquito Alert predictor eta; defined below)
# The alternative model, for one comparison only:
#   MA_MODEL_GRID_RI = the Mosquito Alert model with a random intercept for each grid cell and year (brms)
# ===========================================================================
tar_target(
  name = MA_MODEL_MAIN,
  command = MA_MODEL_INLA
),

### MA_MODEL_GRID_RI: the alternative model with grid-cell-by-year intercepts ####
# Read by grid_ri_boxplots, the supplementary figure of its grid-cell intercepts by year, which shows why
# the article's model keeps each cell's effect constant over time, and by scripts/model_detail_numbers.R for
# the numbers quoted about that figure.
tar_target(
  name = MA_MODEL_GRID_RI,
  command = M10_sts_citywide_total_pp_poly_no_interaction_me_full_weather_ready
),

# bg trap models ####
  
### bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr: the BG trap (count) model ####
# Zero-inflated negative binomial for the females of each collection: the Mosquito Alert predictor (eta)
# with measurement error, a quadratic in trapping effort and a random intercept for each trap in each year in
# the count part, a constant shape, and a zero part that follows the log citywide smart-trap signal
# (R/model_functions.R; Materials and Methods, "BG Trap Model"). The other targets read it as BG_MODEL_MAIN,
# which adds the prediction clamp.
tar_target(
  name = bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data,
    nchains = nchains,
    threads_per_chain = threads_per_chain,
    iter = 4000,   # 4,000 iterations per chain; the fit must show R-hat <= 1.02 and a bulk ESS >= 400 on the quoted terms and no divergent transition, and is refitted with 8,000 otherwise
    use_me = TRUE,
    effort_term = "quad_raw",
    include_ma7 = FALSE,
    shape_eta = FALSE,
    zi_signal = TRUE   # zero-inflated negative binomial: zi ~ log citywide smart-trap signal (R/bg_zero_inflation_functions.R)
  )
),

### bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr_R2: the Bayesian R2 of the BG trap model ####
tar_target(
  name = bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr_R2,
  command = bayes_R2(bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr)
),

### bg_eta_clamp_prob and BG_MODEL_MAIN: the BG trap model as the other targets read it ####
# The prediction clamp on the Mosquito Alert predictor eta. The count model is log-linear in eta and the
# lattice reaches far beyond the range of eta at the traps, so at prediction eta is held inside the
# two-sided quantiles of the training eta at this probability, on every path that predicts counts
# (bg_epred_latent_eta()). 0.99 keeps eta between the 1st and 99th percentiles of the training eta (a cap of
# about 20 females per trap-day); 1 would be the training range.
tar_target(
  name = bg_eta_clamp_prob,
  command = 0.99
),
tar_target(
  name = BG_MODEL_MAIN,
  # The fit itself is left untouched (the full rung of the model comparison uses it); this target adds the
  # clamp, so that every target that predicts from the model clamps.
  command = set_bg_st_signal(
    set_bg_eta_clamp(bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr, bg_eta_clamp_prob),
    sts_hourly_citywide_daily_preds_predictive_full_2018_2025)   # the zero-inflation part looks its signal up by date
),
tar_target(
  name = bg_eta_clamp,   # the limits on eta and the cap on the expected count, as the article quotes them
  command = make_bg_eta_clamp_table(BG_MODEL_MAIN)
),
tar_target(
  name = bg_eta_clamped_shares,   # the share of lattice point-days at which eta is clamped, by year and in the July peak week
  command = make_bg_eta_clamped_shares(list(bg_year_preds_y2018, bg_year_preds_y2019, bg_year_preds_y2020, bg_year_preds_y2021,
                                            bg_year_preds_y2022, bg_year_preds_y2023, bg_year_preds_y2024, bg_year_preds_y2025))
),

#### Model-comparison ladder of the BG trap model ####
# The "full" rung is the article's fit: zero-inflated NB (zi ~ log citywide smart-trap
# signal), me(eta) + quadratic raw effort + (1|trap_year), constant shape. Every comparator keeps
# the same zero part and changes one thing in the count part, all in plug-in form, which needs few exact
# leave-one-out refits: (plugin) eta without the measurement-error term; (etaonly)
# plug-in + shape ~ eta; (stonly) the citywide smart-trap signal in place of eta; (nomamod) the off-season
# flag in place of eta; (noma) effort only. (nozi) is the plug-in form without zero inflation: what the zero
# part adds. Only the full rung needs many exact refits for its leave-one-out estimate (chains in parallel,
# see its loo). bg_eta_model_comparison is the table of the comparison in the supplement, built by
# scripts/loo_ladder.R (docs/article-map.md).
tar_target(
  name = bg_eta_cmp_etaonly,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = FALSE, effort_term = "quad_raw", include_eta = TRUE, include_ma7 = FALSE, shape_eta = TRUE,
    zi_signal = TRUE
  )
),
tar_target(
  name = bg_eta_cmp_nomamod,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = TRUE, effort_term = "quad_raw", include_eta = FALSE, include_ma7 = TRUE, zi_signal = TRUE
  )
),
tar_target(
  name = bg_eta_cmp_noma,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = TRUE, effort_term = "quad_raw", include_eta = FALSE, include_ma7 = FALSE, zi_signal = TRUE
  )
),
# Two further rungs (see make_bg_eta_model_comparison).
tar_target(
  name = bg_eta_cmp_plugin,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = FALSE, effort_term = "quad_raw", include_eta = TRUE, include_ma7 = FALSE, shape_eta = FALSE,
    zi_signal = TRUE
  )
),
tar_target(
  name = bg_eta_cmp_nozi,   # the plug-in form without zero inflation
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = FALSE, effort_term = "quad_raw", include_eta = TRUE, include_ma7 = FALSE, shape_eta = FALSE,
    zi_signal = FALSE
  )
),
tar_target(name = bg_eta_cmp_nozi_R2, command = bayes_R2(bg_eta_cmp_nozi)),
tar_target(name = loo_bg_eta_cmp_nozi, command = loo(bg_eta_cmp_nozi, moment_match = TRUE, reloo = TRUE)),
tar_target(
  name = bg_eta_cmp_stonly,
  command = make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bg_model_data = bg_model_data, nchains = nchains, threads_per_chain = threads_per_chain,
    iter = 2000, use_me = FALSE, effort_term = "quad_raw", include_eta = FALSE, include_ma7 = FALSE, shape_eta = FALSE,
    include_st = TRUE, zi_signal = TRUE
  )
),
tar_target(name = bg_eta_cmp_plugin_R2, command = bayes_R2(bg_eta_cmp_plugin)),
tar_target(name = bg_eta_cmp_stonly_R2, command = bayes_R2(bg_eta_cmp_stonly)),
tar_target(name = loo_bg_eta_cmp_plugin, command = loo(bg_eta_cmp_plugin, moment_match = TRUE, reloo = TRUE)),
tar_target(name = loo_bg_eta_cmp_stonly, command = loo(bg_eta_cmp_stonly, moment_match = TRUE, reloo = TRUE)),
tar_target(
  name = bg_eta_cmp_etaonly_R2,
  command = bayes_R2(bg_eta_cmp_etaonly)
),
tar_target(
  name = bg_eta_cmp_nomamod_R2,
  command = bayes_R2(bg_eta_cmp_nomamod)
),
tar_target(
  name = bg_eta_cmp_noma_R2,
  command = bayes_R2(bg_eta_cmp_noma)
),
tar_target(
  name = loo_bg_eta_cmp_full,
  command = loo(bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr, moment_match = TRUE, reloo = TRUE, reloo_args = list(cores = 4))   # chains in parallel inside each refit
),
tar_target(
  name = loo_bg_eta_cmp_etaonly,
  command = loo(bg_eta_cmp_etaonly, moment_match = TRUE, reloo = TRUE)   # plug-in form: few refits
),
tar_target(
  name = loo_bg_eta_cmp_nomamod,
  command = loo(bg_eta_cmp_nomamod, moment_match = TRUE, reloo = TRUE)
),
tar_target(
  name = loo_bg_eta_cmp_noma,
  command = loo(bg_eta_cmp_noma, moment_match = TRUE, reloo = TRUE)
),
tar_target(
  name = bg_eta_model_comparison,
  command = make_bg_eta_model_comparison(
    loo_full = loo_bg_eta_cmp_full,
    loo_nomamod = loo_bg_eta_cmp_nomamod,
    loo_etaonly = loo_bg_eta_cmp_etaonly,
    loo_noma = loo_bg_eta_cmp_noma,
    r2_full = bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr_R2,
    r2_nomamod = bg_eta_cmp_nomamod_R2,
    r2_etaonly = bg_eta_cmp_etaonly_R2,
    loo_plugin = loo_bg_eta_cmp_plugin, loo_stonly = loo_bg_eta_cmp_stonly,
    r2_plugin = bg_eta_cmp_plugin_R2, r2_stonly = bg_eta_cmp_stonly_R2,
    r2_noma = bg_eta_cmp_noma_R2,
    loo_nozi = loo_bg_eta_cmp_nozi, r2_nozi = bg_eta_cmp_nozi_R2, zi = TRUE
  )
),

  ### grid_ri_boxplots: the grid-cell intercepts by year of the alternative model (MA_MODEL_GRID_RI) ####
  tar_target(
    name = grid_ri_boxplots,
    command = make_grid_ri_boxplots(MA_MODEL_GRID_RI, path_to_article_plots), 
    format = "file"
  ),
  ### Leave-future-out cross-validation of the Mosquito Alert model, by year ####
  # For each held-out year t the model is refitted on the years before t and forecasts presence in year t;
  # the forecasts are scored by ELPD, AUC and Brier score against a baseline that predicts the training
  # prevalence everywhere. The smart-trap signal of the held-out year is recomputed from the weather with the
  # smart-trap model (make_ma_inla_lfo_cv()). The target refits from the data, so it does not depend on
  # MA_MODEL_INLA. ma_inla_lfo_cv_fig is the supplementary figure of these scores.
  tar_target(
    name = ma_inla_lfo_cv,
    command = make_ma_inla_lfo_cv(D = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid, W_barri = W_barri, prediction_points = prepared_prediction_points_100m, holdout_years = c(2021, 2022, 2023, 2024, 2025), ndraws = 500,
      st_model = ST_MODEL_MAIN, era5_bcn_hourly = era5_bcn_hourly, tp_ref = seasonal_test_pulse_ref)
  ),
  tar_target(
    name = ma_inla_lfo_cv_fig,
    command = make_ma_inla_lfo_cv_plot(ma_inla_lfo_cv, path_to_article_plots),
    format = "file"
  ),

  ### Leave-future-out skill of the whole chain (smart traps, Mosquito Alert, BG traps) for BG trap counts ####
  # A hindcast of the whole forecasting chain, one target per test year. For each year Y the BG trap model is
  # trained only on trap counts of the years before Y, the smart-trap model forecasts the citywide signal for Y
  # from the weather that occurred, and the Mosquito Alert model is refitted at every forecast origin on the
  # data up to that origin. Predictions are scored against the observed trap counts from lead 0 (the nowcast)
  # to lead 6 (make_bg_lfo_cv_skill()). Each target refits its own models from the data, so it does not
  # depend on BG_MODEL_MAIN or MA_MODEL_INLA. These targets take long, and each runs its own parallel workers
  # (future multisession, `workers`). bg_lfo_cv_skill_fig is the supplementary figure of the skill by lead.
  tar_target(
    name = bg_lfo_cv_2021,
    command = make_bg_lfo_cv_skill(year = 2021, st_cadence = st_cadence, eta_clamp_prob = bg_eta_clamp_prob, D = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid, W_barri = W_barri, prediction_points = prepared_prediction_points_100m, sts_hourly_era5_model_data = sts_hourly_era5_model_data_zt24, st_hourly_grid = sts_hourly_citywide_hourly_pred_grid_2018_2025, era5_bcn_hourly = era5_bcn_hourly, bg_wrangled = bg_wrangled, sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025, MA_daily_total = MA_daily_total, workers = 6)
  ),
  tar_target(
    name = bg_lfo_cv_2023,
    command = make_bg_lfo_cv_skill(year = 2023, st_cadence = st_cadence, eta_clamp_prob = bg_eta_clamp_prob, D = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid, W_barri = W_barri, prediction_points = prepared_prediction_points_100m, sts_hourly_era5_model_data = sts_hourly_era5_model_data_zt24, st_hourly_grid = sts_hourly_citywide_hourly_pred_grid_2018_2025, era5_bcn_hourly = era5_bcn_hourly, bg_wrangled = bg_wrangled, sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025, MA_daily_total = MA_daily_total, workers = 6)
  ),
  tar_target(
    name = bg_lfo_cv_2025,
    command = make_bg_lfo_cv_skill(year = 2025, st_cadence = st_cadence, eta_clamp_prob = bg_eta_clamp_prob, D = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid, W_barri = W_barri, prediction_points = prepared_prediction_points_100m, sts_hourly_era5_model_data = sts_hourly_era5_model_data_zt24, st_hourly_grid = sts_hourly_citywide_hourly_pred_grid_2018_2025, era5_bcn_hourly = era5_bcn_hourly, bg_wrangled = bg_wrangled, sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025, MA_daily_total = MA_daily_total, workers = 6)
  ),
  tar_target(
    name = bg_lfo_cv_skill,
    command = combine_bg_lfo_cv_skill(bg_lfo_cv_2021, bg_lfo_cv_2023, bg_lfo_cv_2025)
  ),
  tar_target(
    name = bg_lfo_cv_skill_fig,
    command = make_bg_lfo_cv_skill_plot(bg_lfo_cv_skill, path_to_article_plots),
    format = "file"
  ),


  ### ma_model_landcover_RIs_all: the land-cover random intercepts of the Mosquito Alert model, every class ####
  # Written to ma_model_landcover_RIs_all.png. The article's supplementary figure of the land-cover
  # intercepts is ma_model_main_landcover_RIs_all (below).
  tar_target(
    name = ma_model_landcover_RIs_all,
    command = make_ma_model_main_landcover_RIs(MA_MODEL_MAIN, landcover_codes, path_to_article_plots,
                                               file_name = "ma_model_landcover_RIs_all.png", show = "all"),
    format = "file"
  ),

  ### source_coverage_summary: the habitats and weather that each source samples, compared ####
  # The land-cover classes and the ranges of the continuous covariates covered by the Mosquito Alert reports,
  # the BG trap collections and the smart-trap hours: two supplementary tables, and the data of the two
  # coverage figures below (Materials and Methods, "Coverage Added by Mosquito Alert and Smart Traps Relative
  # to BG Traps").
  tar_target(
    name = source_coverage_summary,
    command = make_source_coverage_summary(
      ma_model_data = MA_MODEL_DATA,
      mosquito_alert_data = mosquito_alert_data,
      bg_model_data = bg_model_data,
      sts_hourly_citywide_data = sts_hourly_era5_model_data_zt24,
      landcover_codes = landcover_codes,
      era5_bcn_hourly = era5_bcn_hourly   # BG trap-days take their weather from ERA5-Land, not from smart-trap days (2018 had none)
    )
  ),

  ### source_geographic_coverage: the geographic coverage of each source (a supplementary table) ####
  # The number and share of the city's districts, neighbourhoods, census sections and land-cover classes that
  # hold at least one location of the source: the Mosquito Alert table (all rows, and the presences alone),
  # the BG traps and the smart traps.
  tar_target(
    name = source_geographic_coverage,
    command = make_source_geographic_coverage(mosquito_alert_data, bg_model_data, smart_trap_locations, prediction_points_20m)
  ),

  ### source_coverage_landcover: the figure of land-cover coverage by source ####
  tar_target(
    name = source_coverage_landcover,
    command = make_source_coverage_landcover_plot(
      source_coverage_summary = source_coverage_summary,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### source_coverage_continuous: the figure of the coverage of the continuous covariates by source ####
  tar_target(
    name = source_coverage_continuous,
    command = make_source_coverage_continuous_plot(
      source_coverage_summary = source_coverage_summary,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### riskzone_snapshots: the Mosquito Alert model as of 1 January, 1 June and 1 September of each year ####
  # For each year from 2020 to 2025 and each of the three dates, the model is refitted on the data up to the
  # day before the date and predicts that year's presence probability in every hexagon; only those surfaces
  # are kept (make_riskzone_snapshots(), R/drain_riskzone_functions.R). The refits are the expensive part, so
  # they are a target of their own, and what is computed from them can change without refitting.
  tar_target(
    name = riskzone_snapshots,
    command = make_riskzone_snapshots(
      D_mod_df = D_mod_df_M10_sts_hourly_predictive_full,
      car_grid = car_grid,
      W_barri = W_barri,
      prepared_prediction_points = prepared_prediction_points_100m,
      years = 2020:2025
    )
  ),

  ### riskzone_progression: how a year's high-risk cells emerge over the season (a supplementary figure) ####
  # The top 10% of the hexagons of 2025 under each of the three snapshots, which shows how much of the map at
  # the end of the season is already visible before the season starts.
  tar_target(
    name = riskzone_progression,
    command = make_riskzone_progression_fig(
      riskzone_snapshots = riskzone_snapshots, car_grid = car_grid,
      barri_polys = barri_polys, path_to_article_plots = path_to_article_plots,
      year = 2025, top_pct = 0.90),
    format = "file"
  ),

  ### ma_model_main_fixed_effects: the figure of the fixed effects of the Mosquito Alert model ####
  # The predicted probability of presence against the citywide smart-trap signal and against the distance to
  # private green space.
  tar_target(
    name = ma_model_main_fixed_effects,
    command = make_ma_model_main_fixed_effects(
      ma_model_inla = MA_MODEL_MAIN,
      ma_model_data = MA_MODEL_DATA,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### ma_model_main_landcover_RIs: the land-cover random intercepts whose interval excludes zero ####
  tar_target(
    name = ma_model_main_landcover_RIs,
    command = make_ma_model_main_landcover_RIs(
      ma_model_inla = MA_MODEL_MAIN,
      landcover_codes = landcover_codes,
      show = "credible",
      file_name = "ma_model_main_landcover_RIs_selected.png",
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### ma_model_main_landcover_RIs_all: the land-cover random intercepts, every class (a supplementary figure) ####
  tar_target(
    name = ma_model_main_landcover_RIs_all,
    command = make_ma_model_main_landcover_RIs(
      ma_model_inla = MA_MODEL_MAIN,
      landcover_codes = landcover_codes,
      show = "all",
      file_name = "ma_model_main_landcover_RIs.png",
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### bg_model_main_CEs_full: the figure of the effects of the BG trap model ####
  # The expected count against the Mosquito Alert predictor (eta) and against trapping effort.
  tar_target(
    name = bg_model_main_CEs_full,
    command = make_bg_model_main_CEs(
      bg_ma_model = BG_MODEL_MAIN,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### st_model_effects_panel: the figure of the effects of the smart-trap model ####
  # Four panels of weather effects and, across the full width, the time-of-day curve on a clock axis.
  tar_target(
    name = st_model_effects_panel,
    command = make_st_model_effects_panel(
      Msts = ST_MODEL_MAIN,
      sts_hourly_citywide_data = sts_hourly_citywide_era5_model_data_zt24,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### raw_comparison_data: weekly counts of the three sources, adjusted for sampling effort ####
  # Mosquito Alert presences adjusted for the day's sampling effort, BG trap females per trap-day and
  # smart-trap females per operating trap-day, by week (build_raw_comparison_weekly()).
  tar_target(
    name = raw_comparison_data,
    command = build_raw_comparison_weekly(
      bg_wrangled = bg_wrangled,
      sts_hourly = sts_hourly,
      D_mod_df_M10 = D_mod_df_M10,
      trs_daily = trs_daily   # smart-trap effort in operating trap-days
    )
  ),

  ### raw_comparison_plots: the figures that compare the three sources ####
  # The time series of the three sources and the pairwise scatter plots of their weekly values (the first two
  # figures of the article).
  tar_target(
    name = raw_comparison_plots,
    command = make_raw_comparison_plots(
      raw_comparison_data = raw_comparison_data,
      path_to_article_plots = path_to_article_plots
    ),
    format = "file"
  ),

  ### analysis_flow_simplified: the diagram of the analysis, drawn from data/analysis_flow_simplified.gv ####
  tar_target(
    name = analysis_flow_simplified,
    command = make_analysis_flow_simplified(analysis_flow_simplified_filename = analysis_flow_simplified_filename, path_to_article_plots=path_to_article_plots), 
    format = "file"
  ),
  ### map_asdm_sampling_effort_total: the map of the sampling effort predicted by the model of sampling effort ####
  # A panel of the supplementary figure on reporting propensity; written to path_to_article_plots.
  tar_target(
    name = map_asdm_sampling_effort_total,
    command = make_map_asdm_sampling_effort_total(asdm_preds=asdm_preds),
    format = "file"
  ),

  ### bcn_landcover_map_editions: the land cover of Barcelona in Urban Atlas 2018 and 2021, side by side ####
  tar_target(
    name = bcn_landcover_map_editions,
    command = make_bcn_landcover_map_editions(prediction_points_20m, urban_atlas_2021,
      landcover_codes, path_to_article_plots),
    format = "file"
  ),

  # ===== Maps of the yearly surfaces and the comparison with the agency's risk zones =====
  # The yearly surfaces of expected BG trap counts (bg_year_preds_ci95s) are joined once to the coordinates of
  # the 20 m lattice (bg_year_preds_xy); each figure is then a target that calls a plotting function of
  # R/aspb_functions.R.
  ### aspb_zones_files: the risk-zone layers of the Barcelona Public Health Agency, tracked as files ####
  # The layers sit side by side, as the agency delivered them, in data/aspb_risk_zones/ (zones_risc_2019_2025.*
  # holds seven years in one layer; zones_risc_2026.* one year, with a different schema). The folder is listed
  # again on every run, so that a new layer is picked up; load_aspb_zones() is the only function that knows
  # the schemas, and it stops if a year appears in two layers.
  tar_target(
    name = aspb_zones_files,
    command = list.files("data/aspb_risk_zones", pattern = "^zones_risc_.*[.](shp|shx|dbf|prj|cpg)$",
                         full.names = TRUE),
    format = "file",
    cue = tar_cue(mode = "always")
  ),
  ### aspb_zones_all: the zones of every year in one schema ####
  tar_target(
    name = aspb_zones_all,
    command = load_aspb_zones(aspb_zones_files)
  ),
  ### aspb_zones: the risk zones that the article analyses, every feature of the layers ####
  tar_target(
    name = aspb_zones,
    command = aspb_risk_zones_only(aspb_zones_all)
  ),
  ### bg_year_preds_xy: the yearly surfaces with the coordinates of their points (EPSG:3035 and longitude/latitude) ####
  tar_target(
    name = bg_year_preds_xy,
    command = attach_xy_to_bg_year_preds(bg_year_preds_ci95s, prepared_prediction_points_20m)
  ),
  ### aspb_distance_gradient: expected counts against the distance to the nearest risk-zone boundary ####
  # A supplementary figure: the signed distance is negative inside a zone and positive outside, computed for
  # each year of zones with the estimates of the same year and averaged over the years. The whole lattice is
  # used, not a subsample, so that the result does not depend on a random draw.
  tar_target(
    name = aspb_distance_gradient,
    command = make_aspb_distance_gradient(bg_year_preds_xy, aspb_zones, path_to_article_plots),
    format = "file"
  ),
  # The single-year maps show 2025, the last year with a yearly surface.
  ### map_bg_year_preds_bg_means: the map of the mean daily expected BG trap count in 2025 ####
  # The prediction map of the article's main text.
  tar_target(
    name = map_bg_year_preds_bg_means,
    command = make_bcn_map_bg_year_single(bg_year_preds_xy, path_to_article_plots,
      this_year = 2025, value_col = "bg_count_day_mean",
      fill_label = "Mean daily\nBG count", cap = 9),   # the colour scale is capped so that the highest values do not compress the rest
    format = "file"
  ),
  ### map_bg_year_preds_snr: the map of the signal-to-noise ratio in 2025 (a supplementary figure) ####
  # The expected count divided by its posterior standard deviation at each point
  # (bg_count_year_sum / bg_count_year_sum_sd; make_bcn_map_bg_year_snr()).
  tar_target(
    name = map_bg_year_preds_snr,
    command = make_bcn_map_bg_year_snr(bg_year_preds_xy, path_to_article_plots, this_year = 2025),
    format = "file"
  ),
  ### risk_zone_comparison: the agency's risk zones over the quartiles of the estimates ####
  # As in the article's captions, a year's zones are drawn over the estimates of the preceding year, the
  # information from which they could have been drawn. risk_zone_comparison: the 2026 zones over the 2025
  # estimates (the same size as map_bg_year_preds_bg_means, to stand beside it; written to
  # risk_zone_comparison_2025.png). risk_zone_comparison_2024: the 2025 zones over the 2024 estimates, the
  # article's supplementary figure for one year.
  tar_target(
    name = risk_zone_comparison,
    command = make_risk_zone_comparison_blue_yellow(bg_year_preds_xy, aspb_zones,
      path_to_article_plots, this_year = 2025, zone_year = 2026),
    format = "file"
  ),
  tar_target(
    name = risk_zone_comparison_2024,
    command = make_risk_zone_comparison_blue_yellow(bg_year_preds_xy, aspb_zones,
      path_to_article_plots, this_year = 2024, zone_year = 2025,
      legend_inside = c(0.87, 0.16), width = 6, height = 6),
    format = "file"
  ),
  ### risk_zone_comparison_all_years: the same for every year of zones, one panel each (a supplementary figure) ####
  tar_target(
    name = risk_zone_comparison_all_years,
    command = make_risk_zone_comparison_all_years(bg_year_preds_xy, aspb_zones, path_to_article_plots),
    format = "file"
  ),
  ### aspb_zone_overlap: how many of the zones contain estimates in the top quartile (numbers quoted in the article) ####
  # Both rules (any point in the top quartile, or the median point) and both pairings (the zones of a year
  # with the estimates of the preceding year or of the same year) are in the object;
  # the placement null drops each zone at a random position in the city (~10 s
  # per replicate); pass a finite null_shift_m for the stricter local null.
  tar_target(
    name = aspb_zone_overlap,
    command = list(
      preceding = make_aspb_zone_overlap(bg_year_preds_xy, aspb_zones, pairing = "preceding",
                                         null_reps = 100L, null_shift_m = Inf, seed = 1L),
      same = make_aspb_zone_overlap(bg_year_preds_xy, aspb_zones, pairing = "same"))
  ),

  ### rolling_window_2_preds_barris: the figure of the daily series of the three neighbourhoods ####
  # The series with each year's level (predictions_ma_bg_dates_barris_hindsight), the neighbourhood figure of
  # the main text. With cap_y = TRUE the vertical axis is capped at or just below the highest mean, to show
  # the variation in the bulk of the series; the upper ends of the intervals can run past it.
  tar_target(
    name = rolling_window_2_preds_barris,
    command = plot_rolling_window_2_preds_barris(rolling_window_2_preds_barris = predictions_ma_bg_dates_barris_hindsight, barri_key=barri_key, path_to_article_plots=path_to_article_plots, cap_y = TRUE),
    format = "file"
  ),

  # ===== The 5 m surface of expected BG trap counts in a neighbourhood =====
  # The surface itself is drawn by scripts/run_superhires_sants.R (a supplementary figure; docs/running.md).
  # The pipeline provides its posterior draws and its lattices. superhi_context samples the latent field of
  # the Mosquito Alert model once, with the draws of the BG trap model, for the date superhi_date, so that
  # every point and every neighbourhood is predicted from the same draws. Each neighbourhood's 5 m lattice is
  # read from data/proc/barri<NN>_prediction_points_lc_sf_df_superhi.Rds.
  # superhi_lattice_files builds those lattices, but only when superhi_lattice_generate is TRUE. It is FALSE
  # by default, which makes the target do nothing, so that building it changes nothing. Where the lattice
  # files are missing, set it to TRUE and build superhi_lattice_files once; existing files are never
  # overwritten. The script reads the files by path, so no target depends on them.
  tar_target(name = superhi_lattice_generate, command = FALSE),
  tar_target(
    name = superhi_lattice_files,
    command = make_superhi_lattice_files(
      gate = superhi_lattice_generate, barris = superhi_barri,
      barri_polys = barri_polys, urban_atlas = urban_atlas_2018,
      out_dir = "data/proc")
  ),
  tar_target(name = superhi_date,  command = "2025-09-26"),
  # The neighbourhoods whose lattices superhi_lattice_files builds: all those of three contiguous districts,
  # Ciutat Vella (01-04), Eixample (05-10) and Sant Martí (64-73).
  tar_target(name = superhi_barri, command = c(
    "01", "02", "03", "04", "05", "06", "07", "08", "09", "10",
    "64", "65", "66", "67", "68", "69", "70", "71", "72", "73")),
  tar_target(
    name = superhi_context,
    command = make_superhires_context(
      ma = MA_MODEL_INLA, bg = BG_MODEL_MAIN,
      sts_hourly_citywide_daily_preds = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
      MA_daily_total = MA_daily_total, the_date = superhi_date)
  ),

### rolling_window_2_preds_citywide: the figure of the citywide daily series, with each year's level (a supplementary figure) ####
tar_target(
  name = rolling_window_2_preds_citywide,
  command = plot_rolling_window_2_preds_citywide(rolling_window_2_preds_citywide = predictions_ma_bg_citywide_ts_hindsight, path_to_article_plots=path_to_article_plots),
  format = "file"
), 

  ## predictions ####
  ### sts_daily_preds: a daily series for each trap of the earlier daily smart-trap table ####
  # Every day from start_date to the as-of date for each trap of sts_daily_D, with the trap's observed count
  # where there is one (st_imp). The hourly smart-trap model cannot be predicted on this daily grid, which
  # lacks the hourly covariates; make_sts_daily_preds() then warns and keeps the observed counts only.
  tar_target(
    name = sts_daily_preds,
    command = make_sts_daily_preds(sts_daily_D, ST_MODEL_MAIN, start_date, end_date, bcn_weather_daily, bcn_weather_lags_14d, bcn_weather_ppt_lags)
  ),
  ### sts_daily_preds_agg: that series averaged over the traps, with rolling means and the daily presences ####
  # The Mosquito Alert model frames take from it the columns st_imp* and the season flag (make_D_mod_df_M10()).
  tar_target(
    name = sts_daily_preds_agg,
    command = make_sts_daily_preds_agg(sts_daily_preds, MA_daily_total=MA_daily_total)
  ),

  ### sts_hourly_citywide_hourly_pred_grid_2018_2025: the citywide hourly grid on which the smart-trap model is predicted ####
  # Every hour from 1 January 2018 to the as-of date, with the ERA5-Land weather of the hour, Zeitgeber time
  # and the reference effort (seasonal_test_pulse_ref), as one citywide trap. Despite its name, it runs to
  # the as-of date.
  tar_target(
    name = sts_hourly_citywide_hourly_pred_grid_2018_2025,
    command = {
      tp_ref <- seasonal_test_pulse_ref   # the reference effort in trap-equivalents (see seasonal_test_pulse_ref)

      make_sts_hourly_pred_grid_from_era5(
        era5_bcn_hourly = era5_bcn_hourly,
        start_date = as.Date("2018-01-01"),
        end_date = end_date, # the as-of date
        tz_local = "Europe/Madrid",
        trap_ids = "ASPB_1to5_CITY"
      ) %>%
        dplyr::mutate(test_pulse = tp_ref)
    }
  ),

  ### sts_hourly_citywide_daily_preds_predictive_full_2018_2025: the citywide daily smart-trap signal ####
  # The smart-trap model's expected counts on the citywide hourly grid summed to days, with their posterior
  # standard deviation, from 2018 to the as-of date. As in every prediction of the smart-trap model, the
  # device intercepts are left out, so the signal is that of an average device. It is the covariate of every
  # Mosquito Alert row and of the zero part of the BG trap model, and it drives the predictions under the
  # weather that occurred.
  tar_target(
    name = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
    command = make_sts_hourly_daily_preds_from_hourly_fit(
      fit = ST_MODEL_MAIN,
      hourly_data = sts_hourly_citywide_hourly_pred_grid_2018_2025,
      ndraws = 500,  # 500 draws: this signal is the covariate of every presence row and of the count model's zero part
      chunk_days = 14L,
      re_formula = NA,
      include_predictive = FALSE,
      predictive_probs = c(0.05, 0.95)
    )
  ),

  ### D_mod_df_M10_sts_citywide_predictive_full: the Mosquito Alert table with the citywide smart-trap signal ####
  # As D_mod_df_M10_sts_hourly_predictive_full, with the signal's columns taken from the expected counts
  # (uncertainty_source = "epred"). Read only by MA_MODEL_DATA.
  tar_target(
    name = D_mod_df_M10_sts_citywide_predictive_full,
    command = make_D_mod_df_M10_with_sts_hourly_predictive(
      D_mod_df = D_mod_df,
      sts_daily_preds_agg = NULL,
      sts_hourly_aspb_1to5_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
      uncertainty_source = "epred"
    )
  ),

  ### MA_MODEL_DATA: the Mosquito Alert table with the smart-trap signal and the daily weather ####
  # Adds the day's maximum temperature and 14-day mean relative humidity, and the daily means of the weather of
  # the citywide hourly grid; rows without a maximum temperature are dropped. It gives the neighbourhoods kept
  # in the prediction lattices, the data of the alternative model (MA_MODEL_GRID_RI), the weather at each
  # report for the coverage comparison, and the data of the figure of the Mosquito Alert model's fixed
  # effects.
  tar_target(
    name = MA_MODEL_DATA,
    command = {
      st_model_weather_daily <- sts_hourly_citywide_hourly_pred_grid_2018_2025 %>%
        dplyr::transmute(
          date = lubridate::as_date(.data$date_local),
          temp_2m_c = .data$temp_2m_c,
          windspeed = .data$windspeed,
          rh = .data$rh,
          meanTM14_lag7d = .data$meanTM14_lag7d
        ) %>%
        dplyr::group_by(.data$date) %>%
        dplyr::summarise(
          temp_2m_c = mean(.data$temp_2m_c, na.rm = TRUE),
          windspeed = mean(.data$windspeed, na.rm = TRUE),
          rh = mean(.data$rh, na.rm = TRUE),
          meanTM14_lag7d = mean(.data$meanTM14_lag7d, na.rm = TRUE),
          .groups = "drop"
        )

      D_mod_df_M10_sts_citywide_predictive_full %>%
        dplyr::left_join(bcn_weather_daily %>% dplyr::select(date, maxTX), by = "date") %>%
        dplyr::left_join(bcn_weather_lags_14d %>% dplyr::select(date, meanHRM14 = meanHRM), by = "date") %>%
        dplyr::left_join(st_model_weather_daily, by = "date") %>%
        dplyr::filter(!is.na(maxTX))
    }
  ),

### ma_bg_preds_sds: the Mosquito Alert predictor at the BG traps ####
# The hand-off from the Mosquito Alert model to the BG trap model: for each collection, the model's linear
# predictor (eta) at the trap, summarised over the collection's trapping window with its posterior standard
# deviation (make_ma_bg_preds_sds(); Materials and Methods, "Mosquito Alert Prediction Covariate").
tar_target(
  name = ma_bg_preds_sds,
  command = make_ma_bg_preds_sds(
    bg = bg_wrangled,
    M10 = MA_MODEL_MAIN,
    sts_hourly_citywide_daily_preds = sts_hourly_citywide_daily_preds_predictive_full_2018_2025,
    fixed_asdm_se = fixed_asdm_se,
    ncores = min(ncores, 8)
  )
),

### asdm_preds: the sampling effort predicted on the 20 m lattice by the model of sampling effort ####
tar_target(
  name = asdm_preds,
  command = make_asdm_preds(trs_daily=trs_daily, these_pred_points=prepared_prediction_points_20m %>% filter(year == 2023), asdm_main=asdm_main) # one copy of the lattice: only the storm-drain covariates vary by year, and this function does not use them; 2023 is arbitrary, any year of the drain data (2019 to 2023) would do
),


mapped_preds_barri_ts_selected_barris_article,
preds_barri_ts_selected_barris_article,
mapped_preds_ts_citywide,
preds_citywide_ts,

mapped_bg_year_preds,
combine_bg_year_preds,

### barri_key: the code (BARRI) and name (NOM) of each neighbourhood ####
tar_target(
  name = barri_key,
  command = bcn_map %>% filter(CONJ_DESCR == "Barris") %>% st_drop_geometry() %>% dplyr::select(BARRI, NOM)
),

### row_ledger: the rows, units and signal at every stage of the three data streams, by year ####
# It reads existing targets only, and shows where rows are lost between stages, so that no loss goes
# unnoticed (R/row_ledger_functions.R).
# scripts/refresh_zone_notes.R exports it to notes/row_ledger.csv and notes/row_ledger_drops.csv.
tar_target(
  name = row_ledger,
  command = make_row_ledger(
    bg_raw_combined = bg_raw_combined, bg_raw_weather = bg_raw_weather, bg_wrangled = bg_wrangled,
    bg_model_data = bg_model_data, bg_model = BG_MODEL_MAIN,
    malert_reports_api = malert_reports_api, mosquito_alert_data = mosquito_alert_data,
    ma_model_frame = D_mod_df_M10_sts_hourly_predictive_full, ma_model = MA_MODEL_INLA,
    smart_trap_events = smart_trap_events, st_excluded_devices = st_excluded_devices, sts_hourly = sts_hourly,
    st_model_frame = sts_hourly_era5_model_data_zt24, st_model = ST_MODEL_MAIN,
    era5_bcn_hourly = era5_bcn_hourly)
),

### this_session_info: the R session (versions of R and of the packages) of the run ####
tar_target(this_session_info, session_info())

)
