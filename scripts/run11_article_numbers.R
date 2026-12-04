#!/usr/bin/env Rscript
# The numbers quoted in the article.
#
# Prints, in numbered sections, most of the numbers of the article's Results and Materials and Methods: the
# coefficients, convergence diagnostics and variance components of the three models, the calibration and the
# prediction cap of the count model, the citywide signal and the citywide series by year, the season dates, the
# forecast errors and forecast skill, the counts of observations, and the tables that other scripts leave in
# notes/. It reads the store and files, and builds nothing.
#
# Needs: the pipeline's store, complete; the two evaluation files of data/seasonal/
# (scripts/run_forecast_vs_best_estimate.R and scripts/run_seasonal_eval_sweep.R); and, for sections 9 and 12
# to 15, the tables that scripts/refresh_zone_notes.R, scripts/aspb_zone_context.R,
# scripts/propose_highpoly_letters.R and scripts/run_superhires_sants.R write to notes/. Each section runs on
# its own: one whose input is missing prints "SECTION ERROR" with the reason, and the script carries on.
#
# Run from the project root, with the run as the one argument:
#   Rscript scripts/run11_article_numbers.R 11 > run11_numbers_11.out
# 11 is the run behind the article: the store _targets, notes/ as they stand and the evaluation files as the
# two scripts write them. The argument 10 prints the same numbers, by the same code, for the authors' earlier
# run, so that every number can be read beside its earlier value. It reads material that is not part of the
# repository: a second store (_targets_run10), the notes of the git tag run10-final and evaluation files
# named *_run10.Rds. Sections 17 and 18 run with 11 only and compare the two runs; they need the second
# store too (section 18 also the earlier backtest file), and without them each prints its error.
#
# Writes, with 11: notes/run11_trap_year_intercepts.csv (section 5), notes/run11_surfaces_vs_run10.csv and
# notes/run11_signal_by_year.csv (section 17), and notes/run11_year_effects.csv,
# notes/run11_variance_components.csv and notes/run11_timing_errors.csv, each with both runs (section 18).
suppressMessages({library(targets); library(data.table); library(brms); library(posterior); tar_source()})
options(width = 200, datatable.print.nrows = 200)
# The helpers that switch between the two runs:
#   S         the store
#   rd()      a target read from the store
#   nt()      a table of notes/, and ntl() the lines of a file of notes/: as they stand, or from the git tag
#   ckpt()    one of the two evaluation files of data/seasonal/
#   try_sec() a section: its title, then its body, with an error printed and not raised
#   sd_of()   the standard deviation of a random effect from its precision in INLA's hyperparameter table: at
#             the mean precision, at the median, and at the two ends of the 95% interval
RUN <- as.integer(commandArgs(TRUE)[1]); stopifnot(RUN %in% c(10L, 11L))
S <- if (RUN == 11L) "_targets" else "_targets_run10"; stopifnot(dir.exists(S))
rd <- function(n, s = S) tar_read_raw(n, store = s)
nt <- function(f) if (RUN == 11L) fread(file.path("notes", f)) else fread(text = system(sprintf("git show run10-final:notes/%s", f), intern = TRUE))
ntl <- function(f) if (RUN == 11L) readLines(file.path("notes", f)) else system(sprintf("git show run10-final:notes/%s", f), intern = TRUE)
ckpt <- function(stem) readRDS(file.path("data/seasonal", if (RUN == 11L) paste0(stem, ".Rds") else paste0(stem, "_run10.Rds")))
sec <- function(t) cat("\n\n############################## ", t, " [run ", RUN, "] ##############################\n", sep = "")
try_sec <- function(t, expr) { sec(t); tryCatch(force(expr), error = function(e) cat("SECTION ERROR:", conditionMessage(e), "\n")); invisible() }
sd_of <- function(h, pat) { i <- grep(pat, rownames(h), fixed = TRUE); if (!length(i)) return(NULL)
  data.table(term = rownames(h)[i], sd_at_mean_prec = 1 / sqrt(h[i, "mean"]), sd_median = 1 / sqrt(h[i, "0.5quant"]), sd_lo = 1 / sqrt(h[i, "0.975quant"]), sd_hi = 1 / sqrt(h[i, "0.025quant"])) }
cat("RUN", RUN, "; store", S, "; code", system("git log --oneline -1 | cut -c1-70", intern = TRUE), "; generated", format(Sys.time(), "%F %T"), "\n")

try_sec("1 count model", {
  f <- rd("BG_MODEL_MAIN"); v <- variables(f); print(round(fixef(f)[, c("Estimate", "Est.Error", "Q2.5", "Q97.5")], 4))
  want <- c("b_Intercept", grep("^bsp_me", v, value = TRUE), "b_trapping_effort_z", "b_trapping_effort_z2", "b_shape_Intercept", "b_zi_Intercept", grep("^b_zi_st", v, value = TRUE), "sd_trap_year__Intercept")
  print(as.data.frame(summarise_draws(subset_draws(as_draws_array(f), variable = want), "mean", "sd", "rhat", "ess_bulk", "ess_tail")), digits = 4)
  np <- nuts_params(f); cat("divergences", sum(np$Value[np$Parameter == "divergent__"]), "; transitions at tree depth >= 10:", sum(np$Value[np$Parameter == "treedepth__"] >= 10),
                            "; iter per chain", f$fit@sim$iter, "; post-warmup draws", ndraws(f), "; collections", nrow(f$data), "; trap-years", length(unique(f$data$trap_year)), "\n")
  en <- np[np$Parameter == "energy__", ]; cat("E-BFMI by chain:", round(tapply(en$Value, en$Chain, function(e) sum(diff(e)^2) / length(e) / var(e)), 3), "\n")
  dd <- as.data.table(as_draws_df(f, variable = c(grep("^bsp_me", v, value = TRUE), "b_shape_Intercept", "b_Intercept", "sd_trap_year__Intercept")))
  cat("chain-by-chain means:\n"); print(dd[, lapply(.SD, function(x) round(mean(x), 4)), by = .chain, .SDcols = setdiff(names(dd), c(".chain", ".iteration", ".draw"))])
  r2 <- rd("BG_MODEL_MAIN_R2_cmp"); cat("Bayes R2:", round(unlist(r2)[1:4], 4), "\n")
  vc <- VarCorr(f)$trap_year$sd; cat("trap-year sd:", round(vc[1, ], 3), "; dispersion exp(shape)", round(exp(fixef(f)["shape_Intercept", "Estimate"]), 2), "; zero prob at the average log signal", round(plogis(fixef(f)["zi_Intercept", "Estimate"]), 3), "\n")
})

try_sec("2 calibration at the training rows (population level, own effort, clamp attached; check 2's computation)", {
  fin <- rd("BG_MODEL_MAIN"); fd <- as.data.table(fin$data); fd[, year := as.integer(sub("^.*?(20[0-9]{2}).*$", "\\1", trap_year))]
  fd[, pred := colMeans(bg_epred_latent_eta(fin, as.data.frame(fd), re_formula = NA))]
  cal <- fd[, .(collections = .N, traps = uniqueN(trap_year), obs = round(mean(females), 2), pred = round(mean(pred), 2), ratio = round(mean(pred) / mean(females), 3)), by = year][order(year)]; print(cal)
  cat("overall pred/obs", round(mean(fd$pred) / mean(fd$females), 3), "\n")
  re <- as.data.table(ranef(fin)$trap_year[, , "Intercept"], keep.rownames = "trap_year"); re[, year := as.integer(sub("^.*?(20[0-9]{2}).*$", "\\1", trap_year))]
  cat("trap-year intercepts (posterior means) by year: mean, sd, n\n"); print(re[, .(mean = round(mean(Estimate), 3), sd = round(sd(Estimate), 3), n = .N), by = year][order(year)])
})

try_sec("3 clamp, clamped shares, conditional effects", {
  print(as.data.frame(rd("bg_eta_clamp"))); print(as.data.frame(rd("bg_eta_clamped_shares"))); print(as.data.frame(rd("bg_model_ce_table")))
})

try_sec("4 presence model", {
  ma <- rd("MA_MODEL_MAIN"); md <- rd("MA_MODEL_DATA"); fx <- ma$fit$summary.fixed; print(round(fx[, c("mean", "sd", "0.025quant", "0.975quant")], 4))
  cmp <- .ma_fixed_effects_components(ma, md); d <- cmp$p_st$data; cat(sprintf("ST contrast: %.4f (%.4f-%.4f) -> %.4f (%.4f-%.4f)\n", d$estimate[1], d$lower[1], d$upper[1], d$estimate[nrow(d)], d$lower[nrow(d)], d$upper[nrow(d)]))
  h <- ma$fit$summary.hyperpar; print(round(h, 4))
  vcm <- rbindlist(list(sd_of(h, "Precision for node1"), sd_of(h, "Precision for kidx"), sd_of(h, "Precision for code_2018"), sd_of(h, "Precision for yr1")))
  vcm[, `:=`(model = "presence", run = RUN)]; print(vcm[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  cat("ratio spatial / interaction: as SDs", round(vcm$sd_at_mean_prec[1] / vcm$sd_at_mean_prec[2], 2), "; as variances", round((vcm$sd_at_mean_prec[1] / vcm$sd_at_mean_prec[2])^2, 1), "\n")
  ye <- ma$fit$summary.random$yr1; yt <- data.table(run = RUN, year = ma$meta$ylab, mean = ye$mean, sd = ye$sd, lo = ye$`0.025quant`, hi = ye$`0.975quant`)
  cat("citywide year effect (year_term", if (is.null(ma$meta$year_term)) "rw1 [run 10]" else ma$meta$year_term, "; in predictions:", if (is.null(ma$meta$year_in_prediction)) TRUE else ma$meta$year_in_prediction, "):\n"); print(yt[, lapply(.SD, round, 3)])
  S22 <- ma$meta$S; Tn <- ma$meta$Tn; dd <- ma$fit$.args$data; kk <- ma$fit$summary.random$kidx$mean[seq_len(S22 * Tn)]; yix <- rep(seq_len(Tn), each = S22)
  wobs <- tabulate(dd$kidx[!is.na(dd$y)], nbins = S22 * Tn)
  kt <- data.table(year = ma$meta$ylab, obs = as.integer(tapply(wobs, yix, sum)), wmean = sapply(seq_len(Tn), function(g) if (sum(wobs[yix == g]) > 0) weighted.mean(kk[yix == g], wobs[yix == g]) else NA_real_),
                   sd_across_barris = sapply(seq_len(Tn), function(g) sd(kk[yix == g])), min = sapply(seq_len(Tn), function(g) min(kk[yix == g])), max = sapply(seq_len(Tn), function(g) max(kk[yix == g])))
  cat("neighbourhood-by-year term by year (observation-weighted mean, spread across the", S22, "neighbourhoods):\n"); print(kt[, lapply(.SD, round, 3)])
  cat("WAIC", round(ma$meta$waic, 1), "; presences", sum(md$presence == 1), "; pseudoabsences", sum(md$presence == 0), "; rows", nrow(md), "\n")
  cat("pseudoabsences by year:", paste(sprintf("%s:%d", names(table(format(as.Date(md$date[md$presence == 0]), "%Y"))), as.integer(table(format(as.Date(md$date[md$presence == 0]), "%Y")))), collapse = " "), "\n")
  assign("vc_ma", vcm, envir = globalenv()); assign("ye_ma", yt, envir = globalenv())
})

try_sec("5 smart-trap model and the citywide signal", {
  st <- rd("ST_MODEL_MAIN"); cat("latent terms:", paste(names(st$fit$summary.random), collapse = ", "), "; year_term:", if (is.null(st$meta$year_term)) "rw1 [run 10]" else st$meta$year_term, "; rows in the fit", nrow(st$fit$.args$data), "; WAIC", round(st$meta$waic, 1), "; NB size", round(st$meta$nb_size, 3), "\n")
  print(round(st$fit$summary.fixed[, c("mean", "sd", "0.025quant", "0.975quant")], 4)); h <- st$fit$summary.hyperpar; print(round(h, 4))
  vcs <- rbindlist(list(sd_of(h, "Precision for trap_idx"), sd_of(h, "Precision for ty_idx"), sd_of(h, "Precision for yr_idx"), sd_of(h, "Precision for woy"), sd_of(h, "Precision for temp_grp"), sd_of(h, "Precision for zt_grp")))
  vcs[, `:=`(model = "smart-trap", run = RUN)]; print(vcs[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); assign("vc_st", vcs, envir = globalenv())
  if (!is.null(st$meta$yr_smooth)) { cat("citywide year level (run-10 model):\n"); print(data.frame(year = st$meta$year_levels, round(st$meta$yr_smooth[, c("mean", "sd")], 3))) }
  cat("device intercepts:\n"); print(as.data.table(st$meta$trap_ri)[, .(trap_ID, mean = round(mean, 3), sd = round(sd, 3))])
  ty <- st$meta$trap_year_ri
  if (!is.null(ty)) { ty <- as.data.table(ty); cat("device-by-year intercepts:", nrow(ty), "over", uniqueN(ty$trap_ID), "devices; sd of the posterior means", round(sd(ty$mean), 3), "\n"); print(ty[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
    hrs <- as.data.table(st$fit$.args$data)[, .(trap_hours = .N, females = sum(aedes_female)), by = .(trap_ID = as.character(trap_ID), year = year(as.Date(.date)))]
    out <- merge(ty, hrs, by = c("trap_ID", "year"), all.x = TRUE)[order(trap_ID, year)]; fwrite(out, "notes/run11_trap_year_intercepts.csv"); cat("wrote notes/run11_trap_year_intercepts.csv (", nrow(out), "rows)\n")
    cat("by year: n devices, mean of the intercepts:\n"); print(out[, .(devices = .N, mean = round(mean(mean), 3), trap_hours = sum(trap_hours)), by = year][order(year)]) }
  sg <- as.data.table(extract_st_citywide_daily_covs(as.data.table(rd("sts_hourly_citywide_daily_preds_predictive_full_2018_2025")))); sg[, date := as.Date(date)]; sg[, `:=`(year = year(date), md = format(date, "%m-%d"))]
  sy <- sg[, .(annual_mean = round(mean(st_hr_total_pp), 3), jun_oct = round(mean(st_hr_total_pp[md >= "06-01" & md <= "10-31"]), 3), peak = round(max(st_hr_total_pp), 2), peak_date = format(date[which.max(st_hr_total_pp)]), days = .N), by = year][order(year)]
  cat("citywide daily signal by year:\n"); print(sy); cat("June-October mean 2018-2025: max over min", round(sy[year <= 2025, max(jun_oct) / min(jun_oct)], 2), "\n")
  assign("sig", sg[, .(date, st_hr_total_pp)], envir = globalenv()); assign("sig_y", sy, envir = globalenv())
  wk29 <- as.Date(vapply(2018:2026, function(y) { d <- as.Date(sprintf("%d-07-10", y)) + 0:16; as.character(d[lubridate::isoweek(d) == 29][1]) }, character(1)))
  pw <- predict_st_inla(st, data.frame(temp_2m_c = 25, windspeed = 2, zt24_mid = 14.5, test_pulse = 2, date_local = wk29, rh_dm = 65, rh_monthly = 70))$st_hourly_pred
  cat("same weather, ISO week 29, 2018-2026:", paste(sprintf("%d:%.4f", 2018:2026, pw), collapse = " "), "\n")
  lv <- tryCatch(rd("st_as_issued_levels"), error = function(e) NULL); cat("st_as_issued_levels rows:", if (is.null(lv)) NA else nrow(lv), "\n")
})

try_sec("6 citywide daily series at one trap-day", {
  z <- as.data.table(rd("predictions_ma_bg_citywide_ts")); z[, date := as.Date(date)]; z[, year := year(date)]
  zy <- z[, .(peak = round(max(bg_count_mean), 1), peak_date = format(date[which.max(bg_count_mean)]), annual = round(mean(bg_count_mean), 2), jun_oct = round(mean(bg_count_mean[month(date) %in% 6:10]), 2),
              dec_mar = round(mean(bg_count_mean[month(date) %in% c(12, 1, 2, 3)]), 3), days = .N), by = year][order(year)]; print(zy)
  cat("June-October mean 2018-2025: max over min", round(zy[year <= 2025, max(jun_oct) / min(jun_oct)], 2), "; columns:", paste(names(z), collapse = " "), "\n")
  assign("cw", z, envir = globalenv())
})

try_sec("7 variance decomposition of the 20 m presence probability; lattice maxima", {
  xy <- as.data.table(rd("bg_year_preds_xy")); vd <- function(dd) var(dd[, mean(p), by = g]$V1) / var(dd$p); aa <- xy[, .(p = ma_prob_year_mean, g = grid_ID, y = year)]
  cat(sprintf("variance decomposition pooled %.3f; per year %s\n", vd(aa), paste(sprintf("%d:%.3f", sort(unique(aa$y)), aa[, vd(.SD), by = y][order(y)]$V1), collapse = " ")))
  mx <- xy[, .(max = round(max(bg_count_day_mean), 1), q99 = round(quantile(bg_count_day_mean, .99), 1), mean = round(mean(bg_count_day_mean), 2), median = round(median(bg_count_day_mean), 2),
               ma_mean = round(mean(ma_prob_year_mean), 4)), by = year][order(year)]; cat("yearly surfaces (count per trap-day; presence probability):\n"); print(mx)
  cat("yearly-mean count, lattice mean: max over min across years", round(max(mx$mean) / min(mx$mean), 2), "; columns:", paste(names(xy), collapse = " "), "; rows", nrow(xy), "\n")
})

try_sec("8 raw-comparison correlations", print(as.data.frame(rd("raw_comparison_stats"))))

try_sec("9 gates, letters, split-half, raw split", {
  hc <- nt("hex_context.csv"); g <- intersect(c("locally_elevated", "seed_stable", "effort_robust", "corroborated", "sliver", "reliable", "cred_all_full", "dedup_stable", "fragile"), names(hc))
  print(sapply(hc[, ..g], function(x) sum(as.logical(x), na.rm = TRUE))); cat("hexagons", nrow(hc), "\n")
  hc[, grid_ID := as.character(grid_ID)]; let <- nt("highpolys_letters.csv"); let[, grid_ID := as.character(grid_ID)]
  print(merge(let, hc[, .(grid_ID, static_rank_full, reliable, locally_elevated)], by = "grid_ID", all.x = TRUE)[order(letter)])
  cat("proposed letters:\n"); print(nt("highpolys_letters_proposed.csv")[1:8])
  cat("split-half:\n"); print(nt("ma_split_half_summary.csv")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  cat("raw split consistency:\n"); print(nt("ma_raw_split_consistency_summary.csv")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  cat("risk zones:", ntl("risk_zones.md")[3], "\n")
  ds <- tryCatch(nt("riskzone_dedup_stability.csv"), error = function(e) NULL); if (!is.null(ds)) { cat("dedup stability:\n"); print(ds[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]) }
})

try_sec("10 season on the citywide lattice series (the article's season)", {
  z <- rd("predictions_ma_bg_citywide_ts"); b <- season_boundaries_series(z, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L)
  o <- as.data.table(b$observed); print(o[, .(year, start = format(as.Date(obs_start), "%d %b"), end = format(as.Date(obs_end), "%d %b"), length_days, floor = round(floor, 3), peak = round(peak, 2), threshold = round(threshold, 3))])
  if (!is.null(b$current)) print(as.data.table(b$current))
  sens <- as.data.table(season_threshold_sensitivity_series(z)); cat("threshold ladder (start .. end):\n"); print(dcast(sens[, .(year, amp_frac, v = paste(format(as.Date(start), "%d %b"), "..", ifelse(is.na(end), "-", format(as.Date(end), "%d %b"))))], year ~ amp_frac, value.var = "v"))
  sm <- as.data.table(z)[, .(date = as.Date(date), v = bg_count_mean)][order(date)]; sm[, year := year(date)]; sm[, s28 := frollmean(v, 28, align = "center"), by = year]
  cat("peak of the 28-day smoothed curve by year:\n"); print(sm[!is.na(s28), .(peak_day = format(date[which.max(s28)], "%d %b"), peak_s28 = round(max(s28), 2)), by = year][order(year)])
  assign("bnd_cw", o, envir = globalenv())
})

try_sec("11 the backtest: meta, season on its best-estimate curve, forecast errors by issue date and by season", {
  fv <- ckpt("forecast_vs_best_estimate"); cat("meta:\n"); str(fv$meta); b <- attr(fv, "built_from"); if (!is.null(b)) cat("built", format(b$time), "from", paste(names(b$deps), collapse = ", "), "\n")
  ref <- as.data.table(fv$reference); ref[, date := as.Date(date)]
  cat("best estimate at the 150 points, June-October mean expected catch by year:\n"); ry <- ref[month(date) %in% 6:10, .(jun_oct = round(mean(bg_val), 2), ma_jun_oct = round(mean(ma_val), 4)), by = year][order(year)]; print(ry)
  cat("max over min 2018-2025:", round(ry[year <= 2025, max(jun_oct) / min(jun_oct)], 2), "\n")
  fc <- as.data.table(fv$forecasts); cat("forecast rows", nrow(fc), "; lines:", paste(unique(fc$line), collapse = ", "), "; years", paste(range(fc$year), collapse = "-"), "; cutoffs", paste(sort(unique(fc$cutoff_month)), collapse = ","), "\n")
  sb <- season_boundaries_count(fv, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L); o <- as.data.table(sb$observed)
  cat("season on the backtest's best-estimate curve:\n"); print(o[, .(year, start = format(as.Date(obs_start), "%d %b"), end = ifelse(is.na(obs_end), "-", format(as.Date(obs_end), "%d %b")), length_days, peak = round(peak, 2))])
  if ("obs_peak" %in% names(sb$forecasts)) { pk <- unique(as.data.table(sb$forecasts)[, .(year, obs_peak = format(as.Date(obs_peak), "%d %b"))]); cat("observed peaks of the best estimate:", paste(sprintf("%d %s", pk$year, pk$obs_peak), collapse = "; "), "\n") }
  cat("by cutoff (as issued, forecast weather):\n"); print(as.data.table(sb$by_cutoff)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])
  sp <- season_boundaries_count(fv, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, line = "perfect"); cat("by cutoff (same models, observed weather):\n"); print(as.data.table(sp$by_cutoff)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])
  er <- backtest_forecast_errors(fv, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, horizon_days = 180L)
  cat("\nFORECAST ERRORS (horizon 180 d). Magnitude by cutoff:\n"); print(as.data.table(er$magnitude_by_cutoff)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  cat("magnitude ratio by year and cutoff:\n"); print(dcast(as.data.table(er$magnitude)[, .(year, series, cutoff_month, ratio = round(ratio, 3))], series + year ~ cutoff_month, value.var = "ratio"))
  cat("timing by cutoff (n, MAE, bias in days):\n"); print(as.data.table(er$timing_by_cutoff)[n > 0, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])
  tm <- as.data.table(er$timing); cat("timing error in days by event, series, season and cutoff:\n"); print(dcast(tm[, .(event, series, year, cutoff_month, err_days)], event + series + year ~ cutoff_month, value.var = "err_days"))
  by_season <- tm[!is.na(err_days), .(n = .N, mae = round(mean(abs(err_days)), 1), bias = round(mean(err_days), 1)), by = .(event, series, year)][order(event, series, year)]
  cat("timing error BY SEASON (over the cutoffs scored):\n"); print(dcast(by_season[, .(event, series, year, v = sprintf("%.1f (%+.1f) n%d", mae, bias, n))], event + series ~ year, value.var = "v"))
  tm[, run := RUN]; assign("timing", tm, envir = globalenv()); assign("timing_by_season", by_season[, run := RUN], envir = globalenv())
})

try_sec("12 the sweep: boundaries on the presence curve, skill by lead and by init", {
  sw <- ckpt("seasonal_eval_sweep"); cat("as issued:", isTRUE(attr(sw, "as_issued", exact = TRUE)), "; tp_ref", round(as.numeric(attr(sw, "tp_ref", exact = TRUE)), 3), "; skill rows", nrow(sw$skill), "; boundary rows", nrow(sw$boundary), "; years", paste(sort(unique(sw$boundary$year)), collapse = ","), "\n")
  b <- attr(sw, "built_from"); if (!is.null(b)) cat("built", format(b$time), "from", paste(names(b$deps), collapse = ", "), "\n")
  print(make_seasonal_boundary_table(sw))
  oc <- as.data.table(sw$obs_curves); rows <- rbindlist(lapply(sort(unique(oc$year)), function(y) { s <- season_start_end_curve(oc[year == y, .(date, prob)], amp_frac = 0.10, gap_days = 14L, smooth_days = 28L)
    data.table(year = y, start = format(s$start, "%d %b"), end = format(s$end, "%d %b"), length_days = s$length_days, peak = round(s$peak, 4), jun_oct = round(oc[year == y & month(as.Date(date)) %in% 6:10, mean(prob)], 4)) })); cat("observed presence-curve season, every year:\n"); print(rows)
  for (f in c("seasonal_skill_by_lead.csv", "seasonal_skill_by_init.csv")) { x <- tryCatch(nt(f), error = function(e) NULL); if (!is.null(x)) { cat(f, ":\n"); print(x[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)]) } }
})

try_sec("13 cap quantiles, progression, ASPB", {
  print(nt("bg_count_cap_quantiles.csv")[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
  rs <- rd("riskzone_snapshots"); top <- function(r) { cp <- as.data.table(r$cp); as.character(cp$grid_ID[cp$p >= quantile(cp$p, .9, na.rm = TRUE)]) }
  prog <- rbindlist(lapply(2020:2025, function(yy) { rr <- Filter(function(r) r$year == yy, rs); s <- setNames(lapply(rr, top), sapply(rr, `[[`, "label")); sep <- s[["1 Sep"]]; data.table(year = yy, pre = mean(sep %in% s[["1 Jan"]]), june = mean(sep %in% s[["1 Jun"]])) }))
  cat(sprintf("progression: 2020-25 pre-season %.1f%%, early June %.1f%%; 2025 %.1f%% / %.1f%%; by year %s\n", 100 * mean(prog$pre), 100 * mean(prog$june), 100 * prog[year == 2025]$pre, 100 * prog[year == 2025]$june, paste(sprintf("%d:%.0f/%.0f", prog$year, 100 * prog$pre, 100 * prog$june), collapse = " ")))
  cat("ASPB overlap summary:\n"); print(nt("aspb_zone_overlap_summary.csv")); print(nt("aspb_zone_overlap_null.csv")); cat("AUC by year:\n"); print(as.data.frame(rd("aspb_auc_by_year")))
  dg <- rd("aspb_distance_gradient"); if (is.data.frame(dg)) print(head(as.data.frame(dg), 24)) else str(dg, max.level = 1)
  za <- tryCatch(nt("aspb_zone_cell_association.csv"), error = function(e) NULL); if (!is.null(za)) { cat("zone context (aspb_zone_context.R):\n"); print(za) }
})

try_sec("14 land cover, Sants, attribution", {
  lc <- nt("ma_landcover_RIs.csv"); print(lc[credible != "no" | code %in% c(11240, 12100), .(code, name = substr(name, 1, 40), mean = round(mean, 2), q05 = round(q05, 2), q95 = round(q95, 2), credible)])
  cat("Sants:\n"); print(t(nt("superhires_sants_summary.csv")))
  wa <- tryCatch(nt("weather_attribution_2026_july.csv"), error = function(e) NULL); if (!is.null(wa)) { cat("attribution:\n"); print(wa[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)]) }
})

try_sec("15 data counts and the row ledger", {
  md <- rd("MA_MODEL_DATA"); cat("presence frame: presences", sum(md$presence == 1), "pseudoabsences", sum(md$presence == 0), "; BG collections in the fit", nrow(rd("BG_MODEL_MAIN")$data), "; smart-trap rows in the fit", nrow(rd("ST_MODEL_MAIN")$fit$.args$data), "\n")
  rl <- nt("row_ledger_drops.csv"); print(rl[stream == "Smart traps" & grepl("model frame", from_step), .(year, rows_from, rows_to, rows_lost, signal_lost)]); print(rl[, .(lost = sum(rows_lost)), by = stream])
})

try_sec("16 as-issued chains", {
  for (n in c("chains_as_issued_2026_summary", "chains_as_issued_2025_summary")) { x <- tryCatch(rd(n), error = function(e) NULL); cat(n, ":\n"); if (is.null(x)) cat("  not in this store\n") else print(as.data.frame(x)) }
})

if (RUN == 11L) {
  try_sec("17 run 11 against run 10: surfaces, signal, series, presence terms", {
    a <- as.data.table(rd("bg_year_preds_xy", "_targets_run10")); b <- as.data.table(rd("bg_year_preds_xy")); key <- intersect(c("id", "point_id", "x", "y", "grid_ID", "year"), intersect(names(a), names(b)))
    cat("join key:", paste(key, collapse = " "), "; rows run 10", nrow(a), "run 11", nrow(b), "\n")
    m <- merge(a, b, by = key, suffixes = c("_10", "_11")); cat("matched rows", nrow(m), "\n")
    sv <- m[, .(points = .N, spearman_count = cor(bg_count_day_mean_10, bg_count_day_mean_11, method = "spearman"), pearson_count = cor(bg_count_day_mean_10, bg_count_day_mean_11),
                spearman_presence = cor(ma_prob_year_mean_10, ma_prob_year_mean_11, method = "spearman"),
                top_decile_kept = mean(bg_count_day_mean_11[bg_count_day_mean_10 >= quantile(bg_count_day_mean_10, .9)] >= quantile(bg_count_day_mean_11, .9)),
                mean_10 = mean(bg_count_day_mean_10), mean_11 = mean(bg_count_day_mean_11), median_ratio_11_over_10 = median(bg_count_day_mean_11 / bg_count_day_mean_10)), by = year][order(year)]
    print(sv[, lapply(.SD, function(x) if (is.double(x)) round(x, 4) else x)]); fwrite(sv, "notes/run11_surfaces_vs_run10.csv"); cat("wrote notes/run11_surfaces_vs_run10.csv\n")
    s10 <- as.data.table(extract_st_citywide_daily_covs(as.data.table(rd("sts_hourly_citywide_daily_preds_predictive_full_2018_2025", "_targets_run10"))))[, .(date = as.Date(date), s10 = st_hr_total_pp)]
    sm <- merge(s10, sig, by = "date"); sm[, year := year(date)]
    cat(sprintf("citywide daily signal, run 11 against run 10: Pearson %.4f, of logs %.4f over %d days; within year (logs): %s\n", cor(sm$s10, sm$st_hr_total_pp), cor(log(sm$s10), log(sm$st_hr_total_pp)), nrow(sm),
                paste(sprintf("%d:%.4f", sm[, .(r = cor(log(s10), log(st_hr_total_pp))), by = year][order(year)]$year, sm[, .(r = cor(log(s10), log(st_hr_total_pp))), by = year][order(year)]$r), collapse = " ")))
    sy10 <- sm[, .(jun_oct_10 = round(mean(s10[format(date, "%m-%d") >= "06-01" & format(date, "%m-%d") <= "10-31"]), 3)), by = year]; so <- merge(sig_y, sy10, by = "year", all.x = TRUE); fwrite(so, "notes/run11_signal_by_year.csv"); print(so)
    c10 <- as.data.table(rd("predictions_ma_bg_citywide_ts", "_targets_run10"))[, .(date = as.Date(date), c10 = bg_count_mean)]; cm <- merge(c10, cw[, .(date, c11 = bg_count_mean)], by = "date"); cm[, year := year(date)]
    cat(sprintf("citywide count series, run 11 against run 10: Pearson %.4f; within year: %s\n", cor(cm$c10, cm$c11), paste(sprintf("%d:%.3f", cm[, .(r = cor(c10, c11)), by = year][order(year)]$year, cm[, .(r = cor(c10, c11)), by = year][order(year)]$r), collapse = " ")))
    m10 <- rd("MA_MODEL_MAIN", "_targets_run10"); m11 <- rd("MA_MODEL_MAIN"); N <- length(m11$meta$all_ids)
    f10 <- m10$fit$summary.random$node1$mean[seq_len(N)]; f11 <- m11$fit$summary.random$node1$mean[seq_len(N)]
    cat(sprintf("spatial field (BYM2 total, %d nodes): Pearson %.4f, Spearman %.4f; top decile of run 10 kept in run 11's top decile: %.1f%%\n", N, cor(f10, f11), cor(f10, f11, method = "spearman"), 100 * mean(f11[f10 >= quantile(f10, .9)] >= quantile(f11, .9))))
    k10 <- m10$fit$summary.random$kidx$mean[seq_len(m10$meta$S * m10$meta$Tn)]; k11 <- m11$fit$summary.random$kidx$mean[seq_len(m11$meta$S * m11$meta$Tn)]
    if (length(k10) == length(k11)) cat(sprintf("neighbourhood-by-year estimates: Pearson %.4f, Spearman %.4f (n %d)\n", cor(k10, k11), cor(k10, k11, method = "spearman"), length(k10)))
    l10 <- m10$fit$summary.random$code_2018; l11 <- m11$fit$summary.random$code_2018; lm <- merge(as.data.table(l10)[, .(ID, m10 = mean)], as.data.table(l11)[, .(ID, m11 = mean)], by = "ID"); cat(sprintf("land-cover intercepts: Pearson %.4f (n %d)\n", cor(lm$m10, lm$m11), nrow(lm)))
    pp10 <- rd("prepared_prediction_points_20m", "_targets_run10"); pp11 <- rd("prepared_prediction_points_20m"); cat("prepared 20 m lattice identical to run 10's:", isTRUE(all.equal(pp10, pp11)), "; 100 m:", isTRUE(all.equal(rd("prepared_prediction_points_100m", "_targets_run10"), rd("prepared_prediction_points_100m"))), "\n")
  })
  try_sec("18 files for the article: year effects, variance components (both runs), timing errors (both runs)", {
    r10 <- new.env(); m10 <- rd("MA_MODEL_MAIN", "_targets_run10"); s10 <- rd("ST_MODEL_MAIN", "_targets_run10")
    ye10 <- data.table(run = 10L, year = m10$meta$ylab, mean = m10$fit$summary.random$yr1$mean, sd = m10$fit$summary.random$yr1$sd, lo = m10$fit$summary.random$yr1$`0.025quant`, hi = m10$fit$summary.random$yr1$`0.975quant`)
    fwrite(rbind(ye_ma, ye10), "notes/run11_year_effects.csv"); cat("wrote notes/run11_year_effects.csv\n")
    h <- m10$fit$summary.hyperpar; v10m <- rbindlist(list(sd_of(h, "Precision for node1"), sd_of(h, "Precision for kidx"), sd_of(h, "Precision for code_2018"), sd_of(h, "Precision for yr1")))[, `:=`(model = "presence", run = 10L)]
    h <- s10$fit$summary.hyperpar; v10s <- rbindlist(list(sd_of(h, "Precision for trap_idx"), sd_of(h, "Precision for ty_idx"), sd_of(h, "Precision for yr_idx"), sd_of(h, "Precision for woy"), sd_of(h, "Precision for temp_grp"), sd_of(h, "Precision for zt_grp")))[, `:=`(model = "smart-trap", run = 10L)]
    vc <- rbind(vc_st, v10s, vc_ma, v10m)[order(model, term, run)]; fwrite(vc, "notes/run11_variance_components.csv"); print(vc[, lapply(.SD, function(x) if (is.double(x)) round(x, 3) else x)]); cat("wrote notes/run11_variance_components.csv\n")
    f10 <- readRDS("data/seasonal/forecast_vs_best_estimate_run10.Rds"); e10 <- backtest_forecast_errors(f10, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, horizon_days = 180L); t10 <- as.data.table(e10$timing)[, run := 10L]
    fwrite(rbind(timing, t10, fill = TRUE), "notes/run11_timing_errors.csv"); cat("wrote notes/run11_timing_errors.csv (", nrow(timing) + nrow(t10), "rows)\n")
  })
}
cat("\nEND run", RUN, format(Sys.time(), "%F %T"), "\n")
