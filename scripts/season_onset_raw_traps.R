#!/usr/bin/env Rscript
# ============================================================================
# Season onset and end measured in the raw smart-trap catches, and how well the
# forecasts predict them
# ----------------------------------------------------------------------------
# Produces the article's supplementary table of season onset and end in the raw smart-trap catches: for
# each year, the start and the end of the season in the traps' catches, in the smart-trap model's signal
# and in the expected-catch curve on which the article's season is defined, with the days between them.
# It also scores the start and the end of the season in the forecasts against the traps' own.
#
# The article's season is defined on a model's curve. This script adds the comparison with observations.
#
# The obvious rule, "the first day the traps catch anything", does not work: the traps run through
# the winter and catch a little, at a rate far below that of high summer (the script prints both
# rates). So the same rule the article uses is applied to the observed series instead: smooth the daily
# catch per operating trap-hour over 28 days and take the longest run above a threshold set `amp_frac`
# of the way from the year's floor to its peak. The rule is scale-free, so the three series below are
# comparable even though their units are not.
#
# Three series, one rule:
#   raw       observed catch per operating trap-hour (the pulse rule decides which hours count)
#   modelled  the smart-trap model's citywide daily signal under the weather that occurred (the same
#             quantity, modelled: expected daily catch at the citywide reference effort)
#   forecast  the same signal driven by each SEAS5 forecast (the sweep stores it as fc_st_med)
# and, for reference, the article's own season, from the citywide expected-catch series of the 20 m
# lattice.
#
# What the forecast part answers: how many days before or after the traps' own onset does a forecast
# issued in a given month place the start of the season? That is a weather-to-activity test with no
# presence model in it.
#
# Caveats, which the output prints: the traps are a small number of fixed sites, not the city; 2020 has
# no spring (the network started on 16 July 2020) and 2021's network is the smallest; and the smart-trap
# data train the smart-trap model, so the "modelled" column is a consistency check, while only the
# forecast column is a genuine out-of-sample test.
#
# Needs: the pipeline's store, including the target seasonal_eval_sweep, which reads the file that
# scripts/run_seasonal_eval_sweep.R makes. It builds no target.
#
# Run from the project root:
#   Rscript scripts/season_onset_raw_traps.R
# Environment variable: SEASON_ONSET_AMP, the fraction amp_frac of the threshold (default 0.10).
#
# Writes notes/season_onset_raw_traps.md, notes/season_onset_raw_traps.csv (one row per year) and
# notes/season_onset_raw_traps_forecasts.csv (one row per year and issue month).
# ============================================================================
suppressMessages({library(targets); library(data.table); tar_source()})
AMP <- as.numeric(Sys.getenv("SEASON_ONSET_AMP", "0.10"))
fmt <- function(d) ifelse(is.na(d), "-", format(as.Date(d), "%d %b"))
dif <- function(a, b) ifelse(is.na(a) | is.na(b), NA_integer_, as.integer(as.Date(a) - as.Date(b)))

## ---- 1. the raw series: catch per operating trap-hour ------------------------------------------
d <- as.data.table(tar_read(sts_hourly_era5_model_data_zt24))
cad <- tryCatch(tar_read(st_cadence), error = function(e) suppressWarnings(st_device_cadence(d)))
k <- as.data.table(suppressWarnings(.st_apply_pulse_rule(as.data.frame(d), cadence = cad, merge_renames = FALSE)))
k[, date := as.Date(date_local)]
raw <- k[, .(hours = .N, traps = uniqueN(trap_ID), females = sum(aedes_female)), by = date][order(date)]
raw[, rate := 1000 * females / hours]
cat(sprintf("raw smart-trap series: %s to %s, %d operating days, %d trap-hours\n",
            format(min(raw$date)), format(max(raw$date)), nrow(raw), sum(raw$hours)))
wi <- raw[month(date) %in% c(12, 1, 2, 3)]
cat(sprintf("winter (Dec-Mar): %d females on %d of %d operating days, %.1f per 1000 trap-hours; summer (Jul-Sep) %.0f\n",
            sum(wi$females), sum(wi$females > 0), nrow(wi), 1000 * sum(wi$females) / sum(wi$hours),
            raw[month(date) %in% 7:9, 1000 * sum(females) / sum(hours)]))

## ---- 2. the modelled observed-weather signal, and the article's expected-catch curve ----------------
stp <- as.data.table(extract_st_citywide_daily_covs(tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))
stp[, date := as.Date(date)]
sw <- tar_read(seasonal_eval_sweep)
# The article's season is defined on the citywide daily series of the 20 m lattice
# (season_boundaries_series()).
obs_pres <- as.data.table(tar_read(predictions_ma_bg_citywide_ts))[, .(year = as.integer(format(as.Date(date), "%Y")), date = as.Date(date), prob = bg_count_mean)]
# The season in progress is read as season_boundaries_series()$current reads it (the curve observed to date, its
# own floor and peak so far), so this table and the article agree. Its end is left blank.
cur <- season_boundaries_series(tar_read(predictions_ma_bg_citywide_ts))$current
if (is.null(cur)) cur <- data.table(year = integer(0), start = as.Date(character(0)), start_observed = logical(0))
fc <- as.data.table(sw$fc_curves)[, .(year, init_month, date = as.Date(date), fc_st_med)][!is.na(fc_st_med)]

## ---- 3. one rule, applied to each --------------------------------------------------------------
onset <- function(dt, value) { if (nrow(dt) < 200) return(list(start = NA, end = NA, floor = NA, peak = NA))
  s <- season_start_end_curve(dt[, .(date, prob = get(value))], amp_frac = AMP); s }
years <- sort(unique(raw[, year(date)]))
per_year <- rbindlist(lapply(years, function(y) {
  r <- raw[year(date) == y & !is.na(rate)]
  if (r[, uniqueN(date)] < 200) { message(sprintf("%d: only %d operating days, skipped", y, r[, uniqueN(date)])); return(NULL) }
  sr <- onset(r, "rate"); sm <- onset(stp[year(date) == y], "st_hr_total_pp"); sp <- onset(obs_pres[year == y], "prob")
  if (y %in% cur$year) { cy <- cur[year == y]; sp$start <- if (isTRUE(cy$start_observed)) cy$start else as.Date(NA); sp$end <- as.Date(NA) }
  data.table(year = y, trap_sites = r[, max(traps)], operating_days = r[, uniqueN(date)],
             raw_start = sr$start, raw_end = sr$end, raw_floor = round(sr$floor, 2), raw_peak = round(sr$peak, 0),
             modelled_start = sm$start, modelled_end = sm$end,
             count_start = sp$start, count_end = sp$end)
}))
per_year[, `:=`(modelled_minus_raw_start = dif(modelled_start, raw_start), modelled_minus_raw_end = dif(modelled_end, raw_end),
                count_minus_raw_start = dif(count_start, raw_start), count_minus_raw_end = dif(count_end, raw_end))]

## ---- 4. the forecasts against the traps' own onset ------------------------------------------------
fc_raw <- rbindlist(lapply(split(fc, by = c("year", "init_month")), function(g) {
  if (nrow(g) < 60) return(NULL); g <- g[order(date)]
  s <- season_start_end_curve(g[, .(date, prob = fc_st_med)], amp_frac = AMP)
  data.table(year = g$year[1], init_month = g$init_month[1],
             init_date = as.Date(sprintf("%d-%02d-01", g$year[1], g$init_month[1])),
             horizon_end = max(g$date), fc_start = s$start, fc_end = s$end) }))
fc_dates <- merge(fc_raw, per_year[, .(year, raw_start, raw_end, count_start, count_end)], by = "year")
# A forecast is scored for an event only if it was issued before that event and its horizon reaches
# it (the sweep's own rule). Without this a forecast issued in September "predicts" a start in
# September, the first day of its own window, and scores an error of about 100 days.
fc_dates[, `:=`(covers_start = !is.na(raw_start) & init_date <= raw_start & horizon_end >= raw_start,
                covers_end   = !is.na(raw_end)   & init_date <= raw_end   & horizon_end >= raw_end)]
fc_dates[, `:=`(err_start_vs_raw = ifelse(covers_start, dif(fc_start, raw_start), NA_integer_),
                err_end_vs_raw   = ifelse(covers_end,   dif(fc_end, raw_end),   NA_integer_),
                err_start_vs_count = ifelse(covers_start, dif(fc_start, count_start), NA_integer_))]
summ <- fc_dates[, .(years_scored_start = sum(covers_start), MAE_start_d = round(mean(abs(err_start_vs_raw), na.rm = TRUE), 1),
                     bias_start_d = round(mean(err_start_vs_raw, na.rm = TRUE), 1),
                     MAE_start_vs_count_d = round(mean(abs(err_start_vs_count), na.rm = TRUE), 1),
                     years_scored_end = sum(covers_end), MAE_end_d = round(mean(abs(err_end_vs_raw), na.rm = TRUE), 1),
                     bias_end_d = round(mean(err_end_vs_raw, na.rm = TRUE), 1)), by = init_month][order(init_month)]

## ---- 5. write ------------------------------------------------------------------------------------
fwrite(per_year, "notes/season_onset_raw_traps.csv"); fwrite(fc_dates, "notes/season_onset_raw_traps_forecasts.csv")
tab <- function(x) c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
                     apply(x, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
py <- per_year[, .(year, sites = trap_sites, `raw start` = fmt(raw_start), `raw end` = fmt(raw_end), `raw floor / peak` = paste(raw_floor, raw_peak, sep = " / "),
                   `modelled signal start` = fmt(modelled_start), `d` = modelled_minus_raw_start,
                   `expected-catch curve start (the article's season)` = fmt(count_start), `d ` = count_minus_raw_start,
                   `modelled signal end` = fmt(modelled_end), `d  ` = modelled_minus_raw_end,
                   `expected-catch curve end` = fmt(count_end), `d   ` = count_minus_raw_end)]
writeLines(c(sprintf("# Season onset and end in the raw smart-trap catches (threshold fraction %.2f)", AMP), "",
  sprintf("Generated %s from the store; no model was run. The rule is the article's, applied to the observed daily catch per OPERATING trap-hour.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Each year: the traps, the smart-trap model under observed weather, and the article's expected-catch curve", "", tab(py), "",
  "`d` columns are days relative to the raw trap onset (negative = earlier than the traps).", "",
  "## Forecast onset against the traps' own onset, by initialisation month", "", tab(summ), "",
  "Only initialisations ISSUED BEFORE the event whose horizon reaches it are scored. The per-year, per-init dates are in",
  "`notes/season_onset_raw_traps_forecasts.csv`.", "",
  sprintf("Caveats: %d to %d fixed trap sites, not the city; 2020 has no spring (network from 16 July 2020) and 2021's", min(per_year$trap_sites), max(per_year$trap_sites)),
  sprintf("network is %d traps; the smart-trap data train the smart-trap model, so the modelled column is a", per_year[year == 2021, trap_sites][1]),
  "consistency check and only the forecast column is out of sample."),
  "notes/season_onset_raw_traps.md")
cat("\n"); print(py); cat("\nforecast onset vs the traps' onset:\n"); print(summ)
cat("\nwrote notes/season_onset_raw_traps.md and two CSVs\n")
