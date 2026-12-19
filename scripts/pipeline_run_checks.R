#!/usr/bin/env Rscript
# Checks of the run behind the article, with criteria that were set before the run.
#
# Produces a table with PASS or FAIL for each check, numbered 1 to 23 below, and the numbers behind it. Checks
# 1 to 18 concern the data, the three fits and the settings of the run. Checks 19 to 23 concern the
# year-specific level terms, which are nuisance terms: they are kept in the fits and left out of every
# prediction (in the smart-trap model a device-by-year intercept and no citywide year level; in the presence
# model an exchangeable citywide year effect that no prediction uses). Their thresholds were set from trial
# fits made before the run.
#
# Needs: the pipeline's store, once the pipeline has been built (before or after the comparison of count
# models); notes/hex_context.csv, which scripts/refresh_zone_notes.R writes; notes/highpolys_letters.csv and
# notes/run7_bg_zero_share_reference.csv, which are part of the repository; and, for check 5, the Python
# environment of the weather downloads (.venv) and the ERA5-Land files in data/era5_hourly/.
# Checks 8, 16 and 18 read three files that the launcher of the authors' run wrote in the project root:
# run_tests_pre.log and run_tests_post.log (the output of the tests before and after the run) and
# run_env.log (the environment at launch, from `env | grep -E 'TARGETS_|NOWCAST_|ERA5_' > run_env.log`).
# Without these files the three checks fail, which says nothing about the results.
#
# Run from the project root:
#   NOWCAST_RUN_LAUNCH="<YYYY-mm-dd HH:MM:SS>" Rscript scripts/pipeline_run_checks.R
# NOWCAST_RUN_LAUNCH is the date and time at which the run was launched, in the time zone Europe/Madrid (default
# "2026-11-15 00:00:00"). Check 18 requires the three downloaded input files to be older than it.
#
# Writes notes/pipeline_run_checks.md and notes/pipeline_run_checks.csv, and prints each result.
#
# The checks:
#  1 cap on the count model's predictor (the clamp): no yearly-mean surface value above the cap, and the maxima
#    within the observed range of catches; the share of point-days above the cap is reported
#  2 calibration at the training rows, overall and by year (BG_MODEL_MAIN with its cap)
#  3 BG collections: bg_raw_combined has 2,079 rows, 453 of them from 2018 (the same quality rule in every
#    year), and the share of zero catches by year is that of notes/run7_bg_zero_share_reference.csv, except in
#    2018, whose reference value includes the 11 collections that the quality rule removes
#  4 pseudoabsence weights: the effort term of the sampling-effort model moves the logit by > 1 over the
#    10th-90th percentile of annual expected effort
#  5 ERA5-Land: no interior hole, one grid signature, observed grids end at the last ERA5-Land hour
#  6 INLA draws reproducible on a repeat call (Mosquito Alert and smart-trap fits)
#  7 the cells labelled with letters in the article's map of high-risk cells: every one flagged reliable; their
#    static ranks are reported
#  8 tests: no failure in the two logs of the tests
#  9 smart-trap fit: every trap-hour that passes the pulse rule and has the columns the formula uses is in the fit
# 10 count model: zero-inflated form fitted; R-hat <= 1.02 and bulk ESS >= 400 on every quoted term; 0 divergences
# 11 count model, zero catches by season (in-sample): winter share >= 0.80, shoulder within 0.06 and peak season
#    within 0.04 of the observed share; off-season predicted / observed mean reported
# 12 as-issued chains: nothing dated on or after the issue date in any of them; none carries a year level
# 13 the seasonal sweep used the pipeline's citywide effort reference (trap-equivalents, not pulses)
# 14 lattice population density in the effort model's unit (persons per hectare), both lattices
# 15 zeitgeber midpoint on every device's last day (no hour lost, no NA)
# 16 citywide series drawn at >= 250 posterior draws (the default of _targets.R, and no override below it at launch)
# 17 BG weather coverage includes the 2018 trap-days
# 18 frozen inputs: the three downloaded files are older than the launch, and NOWCAST_FREEZE_INPUTS was set
# 19 smart-trap model: device and device-by-year intercepts, no citywide year level
# 20 citywide signal: the same weather in the same week gives the same value in every year; seasons differ by
#    their weather only (June-October mean, max over min < 1.5)
# 21 presence model: exchangeable citywide year effect in the fit, absent from every prediction path
# 22 the neighbourhood-by-year term carries no citywide level (observation-weighted mean by year within 0.2;
#    its sd below 0.75)
# 23 best estimate: between-season level of the citywide series (June-October mean, max over min <= 2)
suppressMessages({library(targets); library(data.table); library(brms); tar_source()})
# A detail built from a missing field (NULL) is a zero-length string. The check then has to show as FAIL, not vanish from the table.
nz <- function(x) if (is.null(x) || !length(x)) "ABSENT" else as.character(x)
res <- list(); add <- function(id, pass, detail) { detail <- if (length(detail)) paste(detail, collapse = " ") else "(the detail could not be formed: a field it reads is missing)"
  res[[length(res) + 1L]] <<- data.table(check = id, result = if (isTRUE(pass)) "PASS" else "FAIL", detail = detail); cat(sprintf("%-4s %s: %s\n", if (isTRUE(pass)) "PASS" else "FAIL", id, detail)) }

## 1 cap on the count model's predictor (the clamp)
cl <- tar_read(bg_eta_clamp); xy <- as.data.table(tar_read(bg_year_preds_xy))
mx <- xy[, .(max_yearly_mean = max(bg_count_day_mean), q99 = quantile(bg_count_day_mean, .99)), by = year][order(year)]
cap <- cl$cap_per_trap_day_mean
add("1a clamp cap", all(mx$max_yearly_mean <= cap * 1.001), sprintf("cap %.1f per trap-day at eta q%.1f; yearly-mean maxima %s", cap, 100 * cl$prob, paste(sprintf("%d:%.1f", mx$year, mx$max_yearly_mean), collapse = " ")))
add("1b observed range", all(mx$max_yearly_mean <= 60), sprintf("observed catch per trap-day max 29.2 (~60 in 1-trap-day surface units); surfaces max %.1f", max(mx$max_yearly_mean)))
sh <- tar_read(bg_eta_clamped_shares); add("1c clamped shares", TRUE, paste(sprintf("%d: %.1f%% of point-days above the cap (peak week %.0f%%)", sh$year, 100 * sh$share_pointdays_above_cap, 100 * sh$share_peak_week_above_cap), collapse = "; "))

## 2 calibration at the training rows (population-level predictions, without the trap-year intercepts)
fin <- tar_read(BG_MODEL_MAIN); fd <- as.data.table(fin$data); fd[, year := as.integer(sub("^.*?(20[0-9]{2}).*$", "\\1", trap_year))]
fd[, pred := colMeans(bg_epred_latent_eta(fin, as.data.frame(fd), re_formula = NA))]
cal <- fd[, .(obs = mean(females), pred = mean(pred)), by = year][order(year)][, ratio := round(pred / obs, 2)]
ov <- mean(fd$pred) / mean(fd$females)
add("2 calibration", ov > 0.8 && ov < 1.25, sprintf("overall pred/obs %.3f (criterion 0.8-1.25); by year %s", ov, paste(sprintf("%d:%.2f", cal$year, cal$ratio), collapse = " ")))

## 3 BG collections: the expected number of rows and shares of zero catches
rc <-as.data.table(tar_read(bg_raw_combined)); rc[, year := year(as.Date(date))]
now <- rc[, .(rows = .N, zero_share = round(mean(females == 0), 4)), by = year][order(year)]
ref <- fread("notes/run7_bg_zero_share_reference.csv"); refy <- ref[year > 0]
n18 <- rc[year == 2018, .N]; cmp <- now[year != 2018]
same <- nrow(rc) == 2079 && n18 == 453 && isTRUE(all.equal(cmp$zero_share, refy$zero_share[match(cmp$year, refy$year)]))
add("3 BG data frozen", same, sprintf("rows %d (2079 expected; 2090 would mean the 11 invalid 2018 samples are back), 2018 rows %d (453 expected); zero share by year %s", nrow(rc), n18, paste(sprintf("%d:%.3f", now$year, now$zero_share), collapse = " ")))

## 4 pseudoabsence effort weight: the effort term of the sampling-effort model over the annual sums by cell
##   and year that the placement weights use (R/data_prep_functions.R: SE_expected is the annual sum per
##   TigacellID and year). With the daily mean in place of the annual sum the term moves the logit by about 0.01.
asdm <- tar_read(asdm_main); fx <- fixef(asdm); b <- fx["SE_expected", "Estimate"]
trs_nm <- "trs_daily"   # the daily expected-effort table (not trs_daily_filename / trs_daily_file)
tr <- as.data.table(tar_read_raw(trs_nm)); tr[, year := year(as.Date(date))]
ys <- tr[year >= 2018, .(SE_year = sum(SE_expected, na.rm = TRUE)), by = .(TigacellID, year)]
spread <- ys[, .(logit_spread = b * (quantile(SE_year, .9) - quantile(SE_year, .1))), by = year][order(year)]
add("4 effort weight", is.finite(b) && all(spread$logit_spread > 1), sprintf("ASDM coef SE_expected = %.4f x (q90 - q10 of the cell-year annual effort sums, %s) = logit spread by year %s (> 1 required)", b, trs_nm, paste(sprintf("%d:%.2f", spread$year, spread$logit_spread), collapse = " ")))

## 5 ERA5-Land: the assembled hourly record (scripts/verify_era5_hours.py) and the end of the observed grid
v <- system2(".venv/bin/python", c("scripts/verify_era5_hours.py", "2017-12-01", "2026-11-28"), stdout = TRUE, stderr = TRUE); vok <- is.null(attr(v, "status")) || attr(v, "status") == 0
era5 <- as.data.table(tar_read(era5_bcn_hourly)); tcol <- grep("time", names(era5), value = TRUE)[1]; last_era5 <- max(as.POSIXct(era5[[tcol]], tz = "UTC"))
g <- as.data.table(tar_read(sts_hourly_citywide_hourly_pred_grid_2018_2025)); gcol <- intersect(c("date_hour_utc", "date_hour_local"), names(g))[1]; last_grid <- max(as.POSIXct(g[[gcol]], tz = if (gcol == "date_hour_utc") "UTC" else "Europe/Madrid"))
add("5 ERA5", vok && last_grid <= last_era5 + 3600, sprintf("verifier %s (%s); last ERA5 hour %s, observed grid ends %s", if (vok) "clean" else "FAILED", head(v, 1), format(last_era5), format(last_grid)))

## 6 INLA reproducibility
ma <- tar_read(MA_MODEL_MAIN); st <- tar_read(ST_MODEL_MAIN)
same_draws <- function(fit) { a <- inla_sample_seeded(fit, 20L, seed = 1L, verbose = FALSE); b2 <- inla_sample_seeded(fit, 20L, seed = 1L, verbose = FALSE); identical(vapply(a, function(s) s$latent[, 1], numeric(nrow(a[[1]]$latent))), vapply(b2, function(s) s$latent[, 1], numeric(nrow(b2[[1]]$latent)))) }
rma <- same_draws(ma$fit); rst <- same_draws(st$fit)
add("6 INLA draws reproducible", rma && rst, sprintf("MA %s, ST %s (20 draws, seed 1, repeated)", rma, rst))

## 7 lettered cells
hc <- fread("notes/hex_context.csv"); hc[, grid_ID := as.character(grid_ID)]; let <- fread("notes/highpolys_letters.csv"); let[, grid_ID := as.character(grid_ID)]
lt <- merge(let, hc[, .(grid_ID, static_rank_full, reliable, locally_elevated)], by = "grid_ID", all.x = TRUE)[order(letter)]
add("7 lettered cells", all(lt$reliable %in% TRUE), paste(sprintf("%s %s rank %s reliable %s", lt$letter, lt$grid_ID, lt$static_rank_full, lt$reliable), collapse = "; "))

## 8 tests: the summary line of each of the two logs
tl <- c(pre = "run_tests_pre.log", post = "run_tests_post.log"); tr <- sapply(tl, function(f) if (file.exists(f)) { l <- grep("^\\[ FAIL", readLines(f), value = TRUE); if (length(l)) tail(l, 1) else "(no summary)" } else "(missing)")
add("8 tests", all(grepl("FAIL 0", tr)), paste(names(tr), tr, collapse = "; "))

## 9 the smart-trap fit keeps every usable trap-hour: completeness is judged on the columns the formula uses
##   (ST_FIT_COLUMNS), so that a covariate outside the formula, such as meanTM14_lag7d, cannot remove rows
std <- as.data.frame(tar_read(sts_hourly_era5_model_data_zt24)); cad <- tar_read(st_cadence); stf <- tar_read(ST_MODEL_MAIN)
kept <- suppressWarnings(.st_apply_pulse_rule(std, cadence = cad, merge_renames = FALSE)); kept <- kept[stats::complete.cases(kept[, ST_FIT_COLUMNS]), ]
n_fit <- nrow(stf$fit$.args$data); by_yr <- table(format(as.Date(kept$date_local), "%Y"))
lost <- 100 * (1 - n_fit / nrow(std))
add("9 smart-trap rows", n_fit == nrow(kept) && !("meanTM14_lag7d" %in% ST_FIT_COLUMNS), sprintf("rows in the fit %d = rows passing the pulse rule with complete formula columns %d; %.1f%% of the %d trap-hours excluded in all; 2020 rows %d (run 8: 7,400)",
    n_fit, nrow(kept), lost, nrow(std), by_yr[["2020"]]))

## 10 count model: form and convergence
fin <- tar_read(BG_MODEL_MAIN); dr <- posterior::summarise_draws(posterior::as_draws_df(fin, variable = "^(b_|bsp_|sd_)", regex = TRUE), "rhat", "ess_bulk", "ess_tail")
quoted <- dr[grepl("^(b_Intercept|b_shape_Intercept|b_zi_|b_trapping_effort|bsp_me|sd_trap_year__Intercept)", dr$variable), ]
ndiv <- sum(subset(brms::nuts_params(fin), Parameter == "divergent__")$Value)
ok10 <- bg_model_has_zi_signal(fin) && all(quoted$rhat <= 1.02) && all(quoted$ess_bulk >= 400) && ndiv == 0
add("10 count model convergence", ok10, sprintf("family %s; divergences %d; %s", fin$family$family, ndiv,
    paste(sprintf("%s R-hat %.3f ESS %d/%d", sub("^b_|^bsp_", "", quoted$variable), quoted$rhat, round(quoted$ess_bulk), round(quoted$ess_tail)), collapse = "; ")))

## 11 zero catches and mean catch by season, in-sample (trap-year intercepts and the fitted latent eta included)
bmd <- as.data.table(tar_read(bg_model_data)); bmd <- bmd[!(pseudo %in% TRUE)]; stopifnot(nrow(bmd) == nrow(fin$data))
mon <- month(as.Date(bmd$date)); season <- fifelse(mon %in% c(12, 1, 2, 3), "Dec-Mar", fifelse(mon %in% c(4, 5, 11), "Apr-May, Nov", "Jun-Oct"))
yrep <- brms::posterior_predict(fin, ndraws = 1000); epm <- colMeans(brms::posterior_epred(fin, ndraws = 1000)); yobs <- fin$data$females
zs <- rbindlist(lapply(c("Dec-Mar", "Apr-May, Nov", "Jun-Oct"), function(g) { k <- which(season == g)
  data.table(season = g, n = length(k), zero_obs = mean(yobs[k] == 0), zero_pred = mean(yrep[, k] == 0), mean_ratio = mean(epm[k]) / mean(yobs[k])) }))
ok11 <- zs[season == "Dec-Mar", zero_pred >= 0.80] && zs[season == "Apr-May, Nov", abs(zero_pred - zero_obs) <= 0.06] && zs[season == "Jun-Oct", abs(zero_pred - zero_obs) <= 0.04]
add("11 zero catches by season", ok11, paste(sprintf("%s (n %d): zero share %.2f observed, %.2f predicted; predicted / observed mean %.2f", zs$season, zs$n, zs$zero_obs, zs$zero_pred, zs$mean_ratio), collapse = "; "))

## 12 as-issued chains: only what was known on the issue date
chs <- tar_read(chains_as_issued_2026)
leak <- vapply(chs, function(ch) { t0 <- as.Date(ch$issue_date)
  max(as.Date(ch$st_signal$date)) >= t0 || (!is.null(ch$bg) && max(as.Date(attr(ch$bg, "bg_st_daily")$date)) >= t0) || as.Date(ch$st$meta$issue_date) != t0 }, logical(1))
lv <- as_issued_chain_summary(chs)
no_level <- all(vapply(chs, function(ch) is.null(ch$st$meta$yr_smooth) && !isTRUE(ch$ma$meta$year_in_prediction), logical(1)))
add("12 as-issued chains", length(chs) >= 4 && !any(leak) && all(!is.na(lv$bg_collections)) && no_level, paste0(paste(sprintf("%s: %d trap-hours, %d presences, %d collections",
    format(lv$issue_date), lv$st_trap_hours, lv$ma_presences, lv$bg_collections), collapse = "; "), "; no chain carries a year level into a prediction: ", no_level))

## 13 the sweep's citywide effort reference
sw <- tar_read(seasonal_eval_sweep); tp_used <- attr(sw, "tp_ref", exact = TRUE); tp_ref <- tar_read(seasonal_test_pulse_ref)
add("13 sweep effort reference", !is.null(tp_used) && isTRUE(all.equal(as.numeric(tp_used), as.numeric(tp_ref))), sprintf("sweep used %s; seasonal_test_pulse_ref = %.3f; as issued: %s",
    if (is.null(tp_used)) "NOT RECORDED" else sprintf("%.3f", tp_used), tp_ref, isTRUE(attr(sw, "as_issued", exact = TRUE))))

## 14 population density on the lattice in the unit of the sampling-effort model, persons per hectare (a column
##    in persons per m2 would hold 1e-4 of the values the model was trained on)
pp20 <- tar_read(prediction_points_20m); pp100 <- tar_read(prediction_points_100m)
tr_popd <- stats::median(as.numeric(asdm$data$popd), na.rm = TRUE)
med20 <- stats::median(as.numeric(pp20$pop_density), na.rm = TRUE); med100 <- stats::median(as.numeric(pp100$pop_density), na.rm = TRUE)
in_range <- function(m) is.finite(m) && m / tr_popd > 0.1 && m / tr_popd < 10
ok14 <- "pop_density_source" %in% names(pp20) && "pop_density_source" %in% names(pp100) && in_range(med20) && in_range(med100)
add("14 density unit", ok14, sprintf("lattice pop_density median %.1f (20 m) / %.1f (100 m) against the effort model's training median %.1f persons per ha (ratio must lie in 0.1-10; a density per square metre gives about 1e-4); source column %s",
    med20, med100, tr_popd, if ("pop_density_source" %in% names(pp20)) as.character(pp20$pop_density_source[1]) else "ABSENT"))

## 15 zeitgeber midpoint on every device's last day: the day keeps its hours although no next-day row exists
z <- as.data.table(tar_read(sts_hourly_era5_model_data_zt24)); z[, date_local := as.Date(date_local)]
pre <- tryCatch(as.data.table(tar_read(sts_hourly_era5_model_data)), error = function(e) NULL)
if (!is.null(pre)) pre[, date_local := as.Date(date_local)]
last_day <- (if (!is.null(pre)) pre else z)[, .(last = max(date_local)), by = trap_ID]
zl <- merge(z, last_day, by = "trap_ID")[date_local == last, .(rows_zt24 = .N), by = trap_ID]
if (!is.null(pre)) { pl <- merge(pre, last_day, by = "trap_ID")[date_local == last, .(rows_pre = .N), by = trap_ID]; zl <- merge(pl, zl, by = "trap_ID", all.x = TRUE); zl[is.na(rows_zt24), rows_zt24 := 0L] } else zl[, rows_pre := rows_zt24]
n_na <- sum(is.na(z$zt24_mid)); ok15 <- n_na == 0 && all(zl$rows_zt24 == zl$rows_pre)
add("15 zeitgeber last day", ok15, sprintf("NA zt24_mid %d; devices keeping every hour of their last day %d of %d%s; last-day hours %s", n_na, sum(zl$rows_zt24 == zl$rows_pre), nrow(zl),
    if (is.null(pre)) " (pre-zt24 target not found: counted from the zt24 data only)" else "", paste(sprintf("%s %d/%d", zl$trap_ID, zl$rows_zt24, zl$rows_pre), collapse = ", ")))

## 16 citywide series at >= 250 draws: with fewer, Monte Carlo error shows in the quoted peaks (about 1 female per trap-day at 10 draws)
env_log <- if (file.exists("run_env.log")) readLines("run_env.log") else character()
ov <- grep("^TARGETS_PRED_NDRAWS_CITYWIDE=", env_log, value = TRUE); ov_val <- if (length(ov)) suppressWarnings(as.integer(sub(".*=", "", ov[1]))) else NA_integer_
def <- suppressWarnings(as.integer(sub('.*unset = "([0-9]+)".*', "\\1", grep("TARGETS_PRED_NDRAWS_CITYWIDE", readLines("_targets.R"), value = TRUE)[1])))
ok16 <- isTRUE(def >= 250) && (is.na(ov_val) || ov_val >= 250)
add("16 citywide draws", ok16, sprintf("_targets.R default %s; launcher override %s (run_env.log %s)", def, if (is.na(ov_val)) "none" else ov_val, if (length(env_log)) "read" else "MISSING: write `env | grep -E 'TARGETS_|NOWCAST_|ERA5_' > run_env.log` at launch"))

## 17 BG weather coverage includes 2018: the coverage table has to count more BG trap-days with weather than 9,737,
##    their number without the 2018 collections. Weather taken from the smart-trap days would leave 2018 out, a
##    year without smart-trap days.
cov <- tar_read(source_coverage_summary); cc <- as.data.table(cov$continuous)
n_bg_w <- cc[source == "BG" & variable %in% c("meanTM14_lag7d", "temp_2m_c", "meanTM14"), suppressWarnings(max(n))]
add("17 BG weather coverage", is.finite(n_bg_w) && n_bg_w > 9737, sprintf("BG weather trap-days in the coverage table %s (9,737 without 2018; must exceed it)", n_bg_w))

## 18 frozen inputs: the three downloaded files are older than the launch, and NOWCAST_FREEZE_INPUTS was set at
##    launch (as run_env.log records)
launch <- as.POSIXct(Sys.getenv("NOWCAST_RUN_LAUNCH", "2026-11-15 00:00:00"), tz = "Europe/Madrid")
ff <- c(trs_daily_file = tar_read(trs_daily_file), smart_trap_events_file = tar_read(smart_trap_events_file), malert_reports_zenodo_file = tar_read(malert_reports_zenodo_file))
mt <- file.mtime(ff); frz <- any(grepl("^NOWCAST_FREEZE_INPUTS=.+", env_log))
add("18 frozen inputs", all(file.exists(ff)) && all(mt < launch) && frz, sprintf("files written %s (launch %s); NOWCAST_FREEZE_INPUTS in run_env.log: %s", paste(sprintf("%s %s", names(ff), format(mt, "%Y-%m-%d %H:%M")), collapse = "; "), format(launch, "%Y-%m-%d %H:%M"), frz))


## 19 smart-trap model: device and device-by-year intercepts, no citywide year level
st <- tar_read(ST_MODEL_MAIN); rt <- names(st$fit$summary.random); ty <- st$meta$trap_year_ri
sd_of <- function(h, pat) { i <- grep(pat, rownames(h)); if (length(i)) 1 / sqrt(h[i[1], "mean"]) else NA_real_ }
ok19 <- is.null(st$meta$yr_smooth) && identical(st$meta$year_term, "trap_year") && "ty_idx" %in% rt && "trap_idx" %in% rt && !("yr_idx" %in% rt) &&
  !is.null(ty) && nrow(ty) > length(st$meta$trap_levels)
add("19 smart-trap year terms", ok19, sprintf("latent terms %s; year_term %s; %s device-by-year intercepts over %d devices (sd %.2f; between devices %.2f); WAIC %.0f",
    paste(rt, collapse = ", "), nz(st$meta$year_term), if (is.null(ty)) "NO" else nrow(ty), length(st$meta$trap_levels), sd_of(st$fit$summary.hyperpar, "ty_idx"), sd_of(st$fit$summary.hyperpar, "trap_idx"), st$meta$waic))

## 20 citywide signal: no year level
wk29 <- as.Date(vapply(2018:2026, function(y) { d <- as.Date(sprintf("%d-07-10", y)) + 0:16; as.character(d[lubridate::isoweek(d) == 29][1]) }, character(1)))
ndw <- data.frame(temp_2m_c = 25, windspeed = 2, zt24_mid = 14.5, test_pulse = 2, date_local = wk29, rh_dm = 65, rh_monthly = 70)
pw <- predict_st_inla(st, ndw)$st_hourly_pred
sgl <- as.data.table(extract_st_citywide_daily_covs(as.data.table(tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))); sgl[, date := as.Date(date)]
jo <- sgl[format(date, "%m-%d") >= "06-01" & format(date, "%m-%d") <= "10-31" & year(date) <= 2025, .(m = mean(st_hr_total_pp)), by = .(year = year(date))][order(year)]
lvl <- tar_read(st_as_issued_levels)
ok20 <- isTRUE(all.equal(pw, rep(pw[1], length(pw)), tolerance = 1e-10)) && jo[, max(m) / min(m)] < 1.5 && nrow(lvl) == 0
add("20 signal without a year level", ok20, sprintf("same weather, ISO week 29 of 2018-2026: predictions range %.3g to %.3g; June-October signal by year %s, max over min %.2f (< 1.5 required); as-issued level table rows %d (0 required)",
    min(pw), max(pw), paste(sprintf("%d:%.2f", jo$year, jo$m), collapse = " "), jo[, max(m) / min(m)], nrow(lvl)))

## 21 presence model: the citywide year effect is in the fit and in no prediction
ma <- tar_read(MA_MODEL_MAIN); dd <- ma$fit$.args$data; ye <- ma$fit$summary.random$yr1
pts21 <- as.data.frame(tar_read(prepared_prediction_points_100m)); if ("year" %in% names(pts21)) pts21 <- pts21[pts21$year == pts21$year[1], ]
set.seed(1); pts21 <- pts21[sample(nrow(pts21), 40L), c("grid_ID", "BARRI", "code_2018", "dist_nearest_private_green")]; pts21$st_hr_total_pp <- ma$meta$st_mu
yr_hi <- ma$meta$ylab[which.max(abs(ye$mean))]; pts21$year <- yr_hi
sm21 <- inla_sample_seeded(ma$fit, 20L, seed = 1L, verbose = FALSE)
e_def <- qlogis(inla_ma_epred(ma, pts21, .samples = sm21)); e_no <- qlogis(inla_ma_epred(ma, pts21, .samples = sm21, include_year = FALSE)); e_yes <- qlogis(inla_ma_epred(ma, pts21, .samples = sm21, include_year = TRUE))
ok21 <- identical(ma$meta$year_term, "iid") && identical(ma$meta$year_in_prediction, FALSE) && nrow(ye) == ma$meta$Tn &&
  all(is.na(dd$yr1[is.na(dd$y)])) && !anyNA(dd$yr1[!is.na(dd$y)]) && isTRUE(all.equal(e_def, e_no)) && max(abs(e_yes - e_no)) > 0.05
add("21 presence year effect", ok21, sprintf("year_term %s; year_in_prediction %s; year effect by year %s (sd %.2f); prediction rows of the fit with a year index %d (0 required); default prediction equals the one without the year effect: %s; adding it for %d would move the logit by %.2f",
    nz(ma$meta$year_term), nz(ma$meta$year_in_prediction), paste(sprintf("%d:%+.2f", ma$meta$ylab, ye$mean), collapse = " "), sd_of(ma$fit$summary.hyperpar, "yr1"), sum(!is.na(dd$yr1[is.na(dd$y)])), isTRUE(all.equal(e_def, e_no)), yr_hi, mean(e_yes - e_no)))

## 22 the neighbourhood-by-year term carries no citywide level
S22 <- ma$meta$S; Tn22 <- ma$meta$Tn; kk <- ma$fit$summary.random$kidx$mean[seq_len(S22 * Tn22)]
wobs <- tabulate(dd$kidx[!is.na(dd$y)], nbins = S22 * Tn22); yix <- rep(seq_len(Tn22), each = S22)
wm <- vapply(seq_len(Tn22), function(g) if (sum(wobs[yix == g]) > 0) stats::weighted.mean(kk[yix == g], wobs[yix == g]) else NA_real_, numeric(1))
um <- vapply(seq_len(Tn22), function(g) mean(kk[yix == g]), numeric(1)); sdk <- sd_of(ma$fit$summary.hyperpar, "kidx")
ok22 <- max(abs(wm), na.rm = TRUE) <= 0.2 && max(abs(um)) < 1e-3 && sdk < 0.75
add("22 neighbourhood-by-year term", ok22, sprintf("observation-weighted mean by year %s (within 0.2 required); unweighted mean by year within %.1g of zero; sd %.2f (< 0.75 required; laptop trial 0.50)",
    paste(sprintf("%d:%+.3f", ma$meta$ylab, wm), collapse = " "), max(abs(um)), sdk))

## 23 best estimate: between-season level of the citywide lattice series
cw <- as.data.table(tar_read(predictions_ma_bg_citywide_ts)); cw[, date := as.Date(date)]
lv23 <- cw[format(date, "%m-%d") >= "06-01" & format(date, "%m-%d") <= "10-31" & year(date) <= 2025, .(m = mean(bg_count_mean)), by = .(year = year(date))][order(year)]
add("23 between-season level", lv23[, max(m) / min(m)] <= 2, sprintf("citywide expected catch, June-October mean by year %s; max over min %.2f (<= 2 required; seasons differ by their weather and the neighbourhood-by-year term only)",
    paste(sprintf("%d:%.2f", lv23$year, lv23$m), collapse = " "), lv23[, max(m) / min(m)]))

out <- rbindlist(res); fwrite(out, "notes/pipeline_run_checks.csv")
md <- c("# Pre-registered checks of the run behind the article (criteria fixed before the run)", "", sprintf("Store at %s; generated %s.", system("git log --oneline -1 | cut -c1-70", intern = TRUE), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
        "| check | result | detail |", "|---|---|---|", sprintf("| %s | **%s** | %s |", out$check, out$result, gsub("\\|", "/", out$detail)))
writeLines(md, "notes/pipeline_run_checks.md"); cat("\nwrote notes/pipeline_run_checks.md:", sum(out$result == "PASS"), "PASS,", sum(out$result == "FAIL"), "FAIL\n")
