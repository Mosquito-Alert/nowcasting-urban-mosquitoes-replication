# ============================================================================
# Where the forecast errors come from: tables
# ----------------------------------------------------------------------------
# Reads the forecasts of past seasons (data/seasonal/forecast_vs_best_estimate.Rds, written by
# scripts/run_forecast_vs_best_estimate.R) and, if it exists, the file of extra lines written by
# scripts/run_forecast_error_arms.R. Writes notes/forecast_error_sources.md and two tables beside it.
#
# For each season and issue date (1 February, April, June, August) the forecast is compared with the best
# estimate over the days forecast: from the issue date to the earliest of day 180, 30 November and the last day
# of the best estimate (so the season in progress is scored over the days observed). The magnitude of a line is
# its mean over those days, as a ratio to the best estimate; errors are summarised as the fold error, the
# exponential of the mean absolute log ratio (1.2 = off by a factor of 1.2 on average, in either direction).
# The error of a forecast is split in two:
#   weather part = forecast over the same refit models under the weather that occurred;
#   refit part   = the same refit models under the weather that occurred, over the best estimate.
# Both scales are given: the probability of presence (the Mosquito Alert model) and the expected catch (the BG
# trap model).
#
#   Rscript scripts/forecast_error_sources.R [<forecast_vs_best_estimate.Rds> [<forecast_error_arms.Rds>]]
# Reads two files and builds nothing: seconds. The output folder is FES_OUT (default notes).
# ============================================================================
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
f_main <- if (length(args) >= 1L) args[1] else file.path("data", "seasonal", "forecast_vs_best_estimate.Rds")
f_arms <- if (length(args) >= 2L) args[2] else file.path("data", "seasonal", "forecast_error_arms.Rds")
out_dir <- Sys.getenv("FES_OUT", "notes"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
x <- readRDS(f_main)
ref <- as.data.table(x$reference)[, .(date = as.Date(date), ref_ma = ma_val, ref_bg = bg_val, year)]
last_ref <- ref[, .(last = max(date)), by = year]
fc <- as.data.table(x$forecasts)[, .(year, cutoff_month = as.integer(cutoff_month), line, date = as.Date(date), ma = ma_val, bg = bg_val)]
has_arms <- file.exists(f_arms)
if (has_arms) { a <- readRDS(f_arms)
  ar <- as.data.table(a$arms)[, .(year, cutoff_month = as.integer(cutoff_month), line, date = as.Date(date), ma = ma_val, bg = bg_val)]
  # the recomputed forecast and observed-weather lines stand in only where the stored file has none (the season in progress)
  key_of <- function(d) d[, paste(year, cutoff_month, line)]
  extra <- ar[line %in% c("operational", "perfect") & !key_of(ar) %in% unique(key_of(fc))]
  fc <- rbind(fc, extra, ar[!line %in% c("operational", "perfect", "reference")]) }
window_end <- function(t, m) { cutoff <- as.Date(sprintf("%d-%02d-01", t, m)); min(cutoff + 179L, as.Date(sprintf("%d-11-30", t)), last_ref[year == t, last]) }
fc[, cutoff := as.Date(sprintf("%d-%02d-01", year, cutoff_month))]
fc[, end := as.Date(mapply(function(t, m) format(window_end(t, m)), year, cutoff_month))]
fc <- merge(fc[date >= cutoff & date <= end], ref[, .(date, ref_ma, ref_bg)], by = "date")
fold <- function(r) exp(mean(abs(log(r)))); gm <- function(r) exp(mean(log(r)))

## ---- one row per season, issue date and line: the ratio to the best estimate ---------------
cell <- fc[, .(days = .N, presence = mean(ma) / mean(ref_ma), count = mean(bg) / mean(ref_bg)), by = .(year, cutoff_month, line)]
cell <- melt(cell, id.vars = c("year", "cutoff_month", "line", "days"), variable.name = "scale", value.name = "ratio")
w <- dcast(cell, year + cutoff_month + scale + days ~ line, value.var = "ratio")
for (nm in c("operational", "perfect", "final_fc", "final_obs", "asissued_fc_finalbg", "asissued_obs_finalbg")) if (!nm %in% names(w)) w[, (nm) := NA_real_]
w[, `:=`(forecast = operational, same_models_observed_weather = perfect, weather_part = operational / perfect, refit_part = perfect,
         final_models_weather_alone = final_fc / final_obs, final_models_observed_weather = final_obs,
         asissued_final_count_forecast = asissued_fc_finalbg, asissued_final_count_observed = asissued_obs_finalbg)]
# a season is complete when its best estimate runs to 30 November; the forecasts of a season in progress are scored over the days observed
w[, complete := year %in% last_ref[format(last, "%m-%d") >= "11-30", year]]
keep <- c("forecast", "same_models_observed_weather", "weather_part", "refit_part", "final_models_weather_alone", "final_models_observed_weather",
          "asissued_final_count_forecast", "asissued_final_count_observed")
fwrite(w[order(scale, year, cutoff_month), c("scale", "year", "cutoff_month", "days", "complete", keep), with = FALSE], file.path(out_dir, "forecast_error_sources.csv"))

## ---- summaries ---------------------------------------------------------------------------------------
summ <- function(d, by) {
  L <- melt(d, id.vars = c("scale", by), measure.vars = keep, variable.name = "quantity", value.name = "ratio")[is.finite(ratio)]
  L[, .(n = .N, fold_error = round(fold(ratio), 3), gm_ratio = round(gm(ratio), 3), above_1 = sum(ratio > 1), min = round(min(ratio), 2), max = round(max(ratio), 2)), by = c("scale", by, "quantity")]
}
comp <- w[complete == TRUE]; comp[, all := "complete seasons"]
comp[, group := fifelse(year <= 2023, "2021-2023", "2024-2025")]
prog <- w[complete == FALSE]; prog[, group := sprintf("%d, days observed", year)]
tab <- function(s, by) { z <- s[, c(by, "quantity", "n", "fold_error", "gm_ratio", "above_1", "min", "max"), with = FALSE]
  c(paste0("| ", paste(names(z), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(z)), collapse = "|"), "|"),
    apply(z, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |"))) }
md <- c("# Where the forecast errors come from", "",
        sprintf("Generated %s by scripts/forecast_error_sources.R from %s (built %s)%s.", format(Sys.time(), "%Y-%m-%d %H:%M"), f_main, x$meta$built,
                if (has_arms) sprintf(" and %s (built %s)", f_arms, a$meta$built) else "; no file of extra lines"),
        "", "Ratio to the best estimate of the mean over the days forecast (to day 180, 30 November or the last observed day). Fold error = exp(mean |log ratio|); gm_ratio = geometric-mean ratio; above_1 = cells above the best estimate.",
        "weather_part = forecast / same refit models under the weather that occurred; refit_part = those models under the weather that occurred / best estimate.",
        "final_models_weather_alone = the models fit on all data under the seasonal forecast / under the weather that occurred. asissued_final_count_* = the as-issued smart-trap and presence models with the count model fit on all data.", "")
for (sc in c("presence", "count")) {
  md <- c(md, sprintf("## %s", if (sc == "presence") "Probability of presence (Mosquito Alert model)" else "Expected catch (BG trap model)"), "",
          "### Complete seasons, all issue dates", "", tab(summ(comp, "all")[scale == sc], "all"), "",
          "### By issue date (month), complete seasons", "", tab(summ(comp, "cutoff_month")[scale == sc][order(quantity, cutoff_month)], "cutoff_month"), "",
          "### By season", "", tab(summ(comp, "year")[scale == sc][order(quantity, year)], "year"), "",
          "### By group of seasons", "", tab(summ(comp, "group")[scale == sc][order(quantity, group)], "group"), "")
  if (nrow(prog)) md <- c(md, "### Season in progress, over the days observed", "",
    tab(melt(prog[scale == sc], id.vars = c("year", "cutoff_month", "days"), measure.vars = keep, variable.name = "quantity", value.name = "ratio")[is.finite(ratio),
        .(year, cutoff_month, days, quantity, n = 1L, fold_error = round(exp(abs(log(ratio))), 3), gm_ratio = round(ratio, 3), above_1 = as.integer(ratio > 1), min = round(ratio, 2), max = round(ratio, 2))][order(quantity, cutoff_month)],
        c("year", "cutoff_month", "days")), "")
}
cw <- comp[is.finite(weather_part) & is.finite(refit_part)]
md <- c(md, "## The two parts together, complete seasons", "",
        "| scale | cells | correlation of the two parts (logs) | weather part's share of the two mean squares | forecast weather raises the prediction | forecast weather moves it away from the best estimate |", "|---|---|---|---|---|---|",
        cw[, sprintf("| %s | %d | %.2f | %.0f%% | %d | %d |", scale[1], .N, cor(log(weather_part), log(refit_part)), 100 * mean(log(weather_part)^2) / (mean(log(weather_part)^2) + mean(log(refit_part)^2)),
                     sum(weather_part > 1), sum(abs(log(forecast)) > abs(log(refit_part)))), by = scale]$V1, "")
cc <- dcast(comp, year + cutoff_month ~ scale, value.var = "weather_part")
md <- c(md, sprintf("A count forecast moves with the %.2fth power of the presence forecast (slope of log count weather part on log presence weather part, r = %.2f, %d cells).",
                    coef(lm(log(count) ~ log(presence), cc))[2], cor(log(cc$count), log(cc$presence)), nrow(cc)), "")

## ---- by calendar month --------------------------------------------------------------------------------
fc[, mon := month(date)]
mo <- fc[, .(n = .N, ma = mean(ma), bg = mean(bg), ref_ma = mean(ref_ma), ref_bg = mean(ref_bg)), by = .(year, cutoff_month, line, mon)][n >= 14L]
mw <- dcast(mo, year + cutoff_month + mon ~ line, value.var = c("ma", "bg"))
mw <- merge(mw, unique(mo[, .(year, cutoff_month, mon, ref_ma, ref_bg)]), by = c("year", "cutoff_month", "mon"))
for (nm in c("ma_final_fc", "ma_final_obs", "bg_final_fc", "bg_final_obs")) if (!nm %in% names(mw)) mw[, (nm) := NA_real_]
by_mon <- function(d, label) d[is.finite(ma_operational) & is.finite(ma_perfect), .(seasons = label, cells = .N,
  presence_forecast = round(fold(ma_operational / ref_ma), 3), presence_weather_part = round(fold(ma_operational / ma_perfect), 3), presence_weather_gm = round(gm(ma_operational / ma_perfect), 3),
  presence_weather_up = sum(ma_operational > ma_perfect), presence_refit_part = round(fold(ma_perfect / ref_ma), 3),
  count_forecast = round(fold(bg_operational / ref_bg), 3), count_weather_part = round(fold(bg_operational / bg_perfect), 3), count_weather_gm = round(gm(bg_operational / bg_perfect), 3),
  count_refit_part = round(fold(bg_perfect / ref_bg), 3),
  final_presence_weather_gm = round(gm(ma_final_fc / ma_final_obs), 3), final_count_weather_gm = round(gm(bg_final_fc / bg_final_obs), 3)), by = mon][order(mon)]
last_complete <- max(comp$year)
bm <- rbind(by_mon(mw[year <= last_complete], "complete"), by_mon(mw[year > last_complete], "in progress"))
fwrite(bm, file.path(out_dir, "forecast_error_sources_by_month.csv"))
md <- c(md, "## By calendar month (monthly means; cells are season by issue date with at least 14 days in the month)", "",
        paste0("| ", paste(names(bm), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(bm)), collapse = "|"), "|"),
        apply(bm, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")), "")
if (has_arms) md <- c(md, "## Reproduction of the stored forecasts by the extra run (absolute log ratio; 0 = identical)", "",
  "| line here | stored line | value | days | max | mean |", "|---|---|---|---|---|---|",
  apply(as.data.frame(a$check), 1, function(r) sprintf("| %s | %s | %s | %s | %s | %s |", r[["here"]], r[["stored"]], r[["value"]], trimws(r[["n"]]), signif(as.numeric(r[["max_abs_log_ratio"]]), 3), signif(as.numeric(r[["mean_abs_log_ratio"]]), 3))), "")
writeLines(md, file.path(out_dir, "forecast_error_sources.md"))
cat(md, sep = "\n")
