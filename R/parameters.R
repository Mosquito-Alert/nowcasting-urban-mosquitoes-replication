# parameters.R
#
# The dates that bound the analysis and the output folders for the figures.

# Parameters ####

## key dates ####
#' Get the start date for analysis (30 days before 2018-01-01)
#' @return Date object
make_start_date = function() as_date("2018-01-01") - 30 # minus 30 so we can set the 30 day lagged variables

#' Get the end ("as of") date for the analysis.
#'
#' This is the single setting that controls the analysis horizon. It sets the
#' Mosquito Alert download window, every data filter, and the prediction horizon, so changing
#' it moves the whole pipeline together.
#'
#' Two modes, selected by the PIPELINE_MODE environment variable:
#'
#' \strong{PINNED} (the default) returns the frozen \code{ASOF} date below. The
#' value is identical from one day to the next, so targets stay valid while the
#' article's figures are made: nothing is invalidated because the date changed.
#' To bring in newer data, change \code{ASOF}; that edit is the only thing that
#' invalidates the date-dependent targets.
#'
#' \strong{LIVE} returns today's date, for the automated daily refresh:
#' \preformatted{PIPELINE_MODE=LIVE Rscript -e 'targets::tar_make()'}
#' Here the value changes every day, which by design invalidates the
#' date-dependent targets so the daily run re-downloads and re-fits on fresh
#' data. Use this for a scheduled daily run, never while the article's results
#' are being produced.
#'
#' Downstream this date serves two purposes: the analysis horizon, and the guard
#' against erroneously future-dated records (e.g. a mistyped trap date landing
#' in 2027 will not leak into the data).
#'
#' @return Date object
make_end_date = function() {
  if (identical(toupper(Sys.getenv("PIPELINE_MODE", unset = "PINNED")), "LIVE")) {
    return(Sys.Date())
  }
  # Namespaced: this function is called at _targets.R global scope (dates_table,
  # citywide_ts_years), where lubridate is not yet attached.
  lubridate::as_date("2026-11-28") # ASOF freeze date -- bump to refresh
}

#' Path to article plots directory
#' The folder the figures are written to, by the figure targets and by the figure scripts. The default is the
#' authors' folder; the environment variable NOWCAST_ARTICLE_PLOTS names another one. The value enters every
#' target that writes a figure, so set the variable for every targets command: with another value those targets,
#' and none of the models, read as outdated.
path_to_article_plots = Sys.getenv("NOWCAST_ARTICLE_PLOTS", unset = "~/research/nowcasting-mosquitoes-article/images/")

#' Path to web figures directory (NOWCAST_WEB_FIGS names another folder, in the same way)
path_to_web_figs = Sys.getenv("NOWCAST_WEB_FIGS", unset = "~/research/barcelona-nowcasting-web-figures/")

#' Smart-trap devices left out of the hourly series, by their labels (exact match on trap_ID).
#' Four demonstration devices, as their labels say. They carry the tag by which the agency's devices are selected,
#' operated for about two weeks from late September 2026 (92 trap-hours that the model would have used, with 6 female
#' Aedes detections), report no position of their own, and are not in data/smart_trap_locations.csv.
#' make_sts_hourly_from_events() drops them, and the row ledger lists what was dropped.
st_excluded_devices <- c("AA-243 (DemoMOBVEC)", "AA-244 (DemoMOBVEC)", "AA-246 (DemoMOBVEC)", "AA-289 (DemoMOBVECwifi)")
