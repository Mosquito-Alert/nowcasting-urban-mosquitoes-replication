# ============================================================================
# The seasonal weather forecasts beside the weather that occurred
# ----------------------------------------------------------------------------
# For each forecast of a past season (issue dates 1 February, April, June and August, 2021 to 2026), compares the
# ECMWF SEAS5 forecast as the pipeline uses it (a box of four one-degree cells, no bias correction, 51 members)
# with the ERA5-Land weather that occurred, over the days the forecast is scored on: from the issue date to the
# earliest of day 180, 30 November and the last observed day. The observed series is sampled as the forecast is
# (the four synoptic hours, the day's extremes, the day's mean dew point), so the two are like for like.
# Variables: daily mean and maximum temperature, days with a maximum of 30 and of 32 degrees C or more, daily and
# 30-day relative humidity (the two humidity terms of the smart-trap model), and wind speed.
# A second table does the same for July 2026 and the forecasts issued in March, May and July 2026, the issue
# dates of the outlooks for the season in progress.
#
#   Rscript scripts/weather_forecast_vs_observed.R
# Needs the pipeline's store (the target era5_bcn_hourly) and the 6-hourly SEAS5 files in data/seasonal/6h/.
# Writes notes/weather_forecast_vs_observed.csv and notes/weather_forecast_vs_observed.md (WFO_OUT sets another
# folder). Builds nothing; minutes.
# ============================================================================
suppressMessages({library(targets); library(data.table)})
source(file.path("R", "seasonal_functions.R"))
out_dir <- Sys.getenv("WFO_OUT", "notes"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rh <- function(t_c, td_c) pmin(100, 100 * exp(17.625 * td_c / (243.04 + td_c)) / exp(17.625 * t_c / (243.04 + t_c)))   # Magnus approximation

e <- as.data.table(tar_read(era5_bcn_hourly))
e[, `:=`(date = as.Date(time_utc), hh = hour(time_utc))]
last_obs <- max(e$date)
obs <- e[, {
  s <- hh %in% c(0, 6, 12, 18); td <- mean(d2m[s]) - 273.15
  list(tmean = mean(t2m[s]) - 273.15, tmax = max(t2m) - 273.15,
       rh_day = mean(rh(t2m[s] - 273.15, td)), wind = mean(sqrt(u10[s]^2 + v10[s]^2)), n = .N)
}, by = date][order(date)]
obs[, rh_30d := frollmean(rh_day, 30, align = "right")]

# One forecast against the observations, over one set of days: a row per variable.
compare <- function(t, m, days_of, period) {
  cutoff <- as.Date(sprintf("%d-%02d-01", t, m))
  sd <- tryCatch(read_seasonal_forecast_wide(t, m), error = function(err) NULL)
  if (is.null(sd)) { cat("no forecast file for", t, m, "\n"); return(NULL) }
  sd <- as.data.table(sd)[, date := as.Date(date)]
  sd <- sd[is.finite(temp_2m_max_k)]
  td <- sd$dewpoint_2m_k - 273.15
  sd[, tmean := rowMeans(cbind(t00, t06, t12, t18), na.rm = TRUE) - 273.15]
  sd[, tmax := temp_2m_max_k - 273.15]
  sd[, rh_day := rowMeans(cbind(rh(t00 - 273.15, td), rh(t06 - 273.15, td), rh(t12 - 273.15, td), rh(t18 - 273.15, td)), na.rm = TRUE)]
  sd[, wind := sqrt(wind_u10^2 + wind_v10^2)]
  setorder(sd, number, date)
  # the 30-day humidity of a forecast day runs back over the observed days before the forecast begins
  hist <- obs[date < min(sd$date), .(date, rh_day)]
  sd[, rh_30d := { dd <- date; h <- rbind(hist, data.table(date = dd, rh_day = rh_day))[order(date)]
                   frollmean(h$rh_day, 30, align = "right")[match(dd, h$date)] }, by = number]
  days <- days_of(cutoff); days <- days[days %in% obs$date & days %in% sd$date]
  if (length(days) < 14L) return(NULL)
  o <- obs[date %in% days]; f <- sd[date %in% days]
  fm <- f[, .(tmean = mean(tmean), tmax = mean(tmax), hot30 = sum(tmax >= 30), hot32 = sum(tmax >= 32),
              rh_day = mean(rh_day), rh_30d = mean(rh_30d, na.rm = TRUE), wind = mean(wind)), by = number]
  ov <- c(tmean = mean(o$tmean), tmax = mean(o$tmax), hot30 = sum(o$tmax >= 30), hot32 = sum(o$tmax >= 32),
          rh_day = mean(o$rh_day), rh_30d = mean(o$rh_30d, na.rm = TRUE), wind = mean(o$wind))
  rbindlist(lapply(names(ov), function(v) data.table(year = t, issue_month = m, period = period, n_days = length(days), var = v,
    observed = ov[[v]], forecast_mean = mean(fm[[v]]), forecast_p05 = quantile(fm[[v]], 0.05), forecast_p95 = quantile(fm[[v]], 0.95),
    members_below_observed = mean(fm[[v]] < ov[[v]]))))
}
window_days <- function(cutoff) seq(cutoff, min(cutoff + 179L, as.Date(sprintf("%s-11-30", format(cutoff, "%Y"))), last_obs), by = "day")
summer_days <- function(cutoff) { d <- window_days(cutoff); d[month(d) %in% 6:9] }
july_2026 <- function(cutoff) seq(as.Date("2026-07-01"), as.Date("2026-07-31"), by = "day")
res <- list()
for (t in 2021:2026) for (m in c(2L, 4L, 6L, 8L)) {
  res[[length(res) + 1L]] <- compare(t, m, window_days, "window")
  res[[length(res) + 1L]] <- compare(t, m, summer_days, "jun_sep")
}
for (m in c(3L, 5L, 7L)) res[[length(res) + 1L]] <- compare(2026L, m, july_2026, "july_2026")
res <- rbindlist(res); res[, diff := forecast_mean - observed]
fwrite(res, file.path(out_dir, "weather_forecast_vs_observed.csv"))

md_table <- function(d) c(paste0("| ", paste(names(d), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
                          apply(d, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
bt <- res[period != "july_2026"]
md <- c("# The seasonal weather forecasts beside the weather that occurred", "",
        sprintf("Generated %s by scripts/weather_forecast_vs_observed.R. Observed record to %s. Forecast: SEAS5 as the pipeline uses it, mean over the 51 members; observed: ERA5-Land, sampled as the forecast is.",
                format(Sys.time(), "%Y-%m-%d %H:%M"), format(last_obs)), "",
        "## June-September days of each forecast, complete seasons 2021-2025: levels (mean over the 20 forecasts)", "",
        md_table(bt[period == "jun_sep" & year <= 2025, .(observed = round(mean(observed), 2), forecast = round(mean(forecast_mean), 2), forecasts = .N,
                                                          observed_above_95th_percentile_of_members = sum(observed > forecast_p95)), by = var]), "",
        "## Forecast minus observed by issue month, complete seasons 2021-2025 (mean over five forecasts)", "",
        md_table(dcast(bt[year <= 2025, .(diff = round(mean(diff), 2)), by = .(period, var, issue_month)], period + var ~ issue_month, value.var = "diff")), "",
        "## June-September days: forecast minus observed by season and issue month", "",
        md_table(dcast(bt[period == "jun_sep" & var %in% c("tmean", "tmax", "hot30", "rh_day", "rh_30d")], var + issue_month ~ year, value.var = "diff", fun.aggregate = function(x) round(mean(x), 2))), "",
        "## June-September days: 30-day relative humidity, forecast minus observed, mean over the issue months of each season", "",
        md_table(bt[period == "jun_sep" & var == "rh_30d", .(diff = round(mean(diff), 2), forecasts = .N), by = year]), "",
        "## July 2026 and the forecasts issued in March, May and July 2026", "",
        md_table(res[period == "july_2026", .(issue_month, var, observed = round(observed, 2), forecast = round(forecast_mean, 2), diff = round(diff, 2), members_below_observed = round(members_below_observed, 2))]), "")
writeLines(md, file.path(out_dir, "weather_forecast_vs_observed.md"))
cat(md, sep = "\n")
