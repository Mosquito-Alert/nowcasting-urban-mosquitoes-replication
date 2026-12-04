#!/usr/bin/env Rscript
# Where the prediction cap binds: the top 1% of hexagons in June to October.
#
# Produces, by year, the share of posterior draws above the cap on the count model's predictor in the nine
# hexagons with the highest June-October mean expected count (the top 1% of the 845 municipal cells), averaged
# over each hexagon's 20 m points and the days of June to October. The article quotes the range of this
# share over the years.
#
# The store holds the share per lattice point for the whole year and per date over all lattice points, not
# per hexagon for June to October. The script therefore recomputes it outside the store, with the function
# and the arguments of the pipeline (make_bg_year_preds_one_year(), as in the targets bg_year_preds_y<year>:
# 20 m lattice, 250 draws, 7-day window, the year's seeded Mosquito Alert draws and the aligned BG draws), one
# call per candidate hexagon, and reads the per-date table of each call. The candidates are the top 2% of the
# municipal cells by whole-year mean in the stored surface; the top 1% (9 cells) are then taken by
# June-October mean among them. As a check, the per-point whole-year shares of each call have to equal the
# stored ones for the same points, the draws being the same; the largest absolute difference is reported.
#
# Needs: the pipeline's store, with the Mosquito Alert and BG trap models, the 20 m lattice, the inputs of the
# yearly surfaces and the stored surface of the year (bg_year_preds_y<year>, for 2018 to 2025). It only
# reads the store and stores nothing in it.
#
# Run from the project root, one year per process, and then combine the years:
#   Rscript scripts/clamp_top1pct_junoct_run11.R <year> <out_dir>     writes <out_dir>/y<year>.csv
#   Rscript scripts/clamp_top1pct_junoct_run11.R combine <out_dir>    writes notes/clamp_top1pct_junoct_run11.csv
#                                                                     and notes/clamp_top1pct_junoct_run11.md
a <- commandArgs(TRUE); OUTD <- a[2]; dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
suppressMessages({library(targets); library(data.table)})
# Combine: rank each year's candidates by June-October mean, keep the first nine, and summarise them by year
# (means weighted by the number of lattice points in each hexagon).
if (a[1] == "combine") {
  x <- rbindlist(lapply(list.files(OUTD, "^y[0-9]{4}\\.csv$", full.names = TRUE), fread, colClasses = list(character = "grid_ID")))
  x[, rank_junoct := frank(-junoct_mean, ties.method = "first"), by = year]
  top <- x[rank_junoct <= 9]
  by_year <- top[, .(hexagons = .N, junoct_mean_per_trap_day = weighted.mean(junoct_mean, n_points), share_junoct_above_cap = weighted.mean(junoct_share_above_cap, n_points),
                     min_hex = min(junoct_share_above_cap), max_hex = max(junoct_share_above_cap), share_year_above_cap = weighted.mean(year_share_above_cap, n_points),
                     same_set_as_year_mean = all(rank_year <= 9), check_max_abs_diff = max(check_max_abs_diff)), by = year][order(year)]
  fwrite(top[order(year, rank_junoct)], "notes/clamp_top1pct_junoct_run11.csv")
  md <- c("# Item 77(d): where the cap binds, top 1% of hexagons by June-October mean (run 11)", "",
          sprintf("Generated %s by `scripts/clamp_top1pct_junoct_run11.R` at %s (store `_targets`, read only; recomputed outside the store with the production function, one call per candidate hexagon).",
                  format(Sys.time(), "%F %T"), system("git log --oneline -1 | cut -c1-60", intern = TRUE)), "",
          "Share above the cap = the share of posterior draws whose eta exceeds the cap (`bg_eta_clamp`, the 99th percentile of the training eta), averaged over the hexagon's 20 m points and the days of June to October.", "",
          "| year | hexagons | Jun-Oct mean per trap-day | share of Jun-Oct point-day draws above the cap | range over the 9 hexagons | whole-year share | same 9 as by whole-year mean | check: max abs diff from stored per-point shares |",
          "|---|---|---|---|---|---|---|---|",
          by_year[, sprintf("| %d | %d | %.1f | %.1f%% | %.1f%%-%.1f%% | %.1f%% | %s | %.1e |", year, hexagons, junoct_mean_per_trap_day, 100 * share_junoct_above_cap, 100 * min_hex, 100 * max_hex,
                            100 * share_year_above_cap, ifelse(same_set_as_year_mean, "yes", "no"), check_max_abs_diff)])
  writeLines(md, "notes/clamp_top1pct_junoct_run11.md"); cat(md, sep = "\n"); quit(save = "no")
}
# One year: the candidates from the stored surface, then one prediction per candidate hexagon.
Y <- as.integer(a[1]); tar_source(); suppressMessages(targets::tar_load_globals())
M10 <- tar_read(MA_MODEL_MAIN); BG <- tar_read(BG_MODEL_MAIN); se <- tar_read(fixed_asdm_se)
std <- tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025); ma7 <- tar_read(MA_daily_total)
pts <- tar_read(prepared_prediction_points_20m); pts <- pts[pts$year == 2023, ]
muni <- as.character(unique(M10$citywide_pred$grid_ID))
yp <- as.data.table(tar_read_raw(paste0("bg_year_preds_y", Y)))[as.character(grid_ID) %in% muni]
h <- yp[, .(year_mean = mean(bg_count_day_mean), year_share_above_cap = mean(share_clamped_hi), n_points = .N), by = .(grid_ID = as.character(grid_ID))][order(-year_mean)]
h[, rank_year := .I]; cand <- h[seq_len(ceiling(0.02 * length(muni)))]
out <- rbindlist(lapply(seq_len(nrow(cand)), function(i) {
  g <- cand$grid_ID[i]; p <- pts[as.character(pts$grid_ID) == g, ]
  r <- make_bg_year_preds_one_year(this_year = Y, these_pred_points = p, M10 = M10, bg_ma_model = BG, fixed_asdm_se = se,
                                   sts_hourly_citywide_daily_preds_predictive = std, MA_daily_total = ma7, window_days = 7, chunksize = 500, ndraws = 250, progress_dir = NULL)
  cbd <- as.data.table(attr(r, "clamp_by_date")); jo <- cbd[month(date) %in% 6:10]
  chk <- merge(as.data.table(r)[, .(lon, lat, s_new = share_clamped_hi)], yp[as.character(grid_ID) == g, .(lon, lat, s_old = share_clamped_hi)], by = c("lon", "lat"))
  data.table(year = Y, grid_ID = g, n_points = nrow(r), rank_year = cand$rank_year[i], year_mean = cand$year_mean[i], year_share_above_cap = cand$year_share_above_cap[i],
             junoct_mean = weighted.mean(jo$mean_count, jo$n_points), junoct_share_above_cap = weighted.mean(jo$share_clamped_hi, jo$n_points),
             check_points = nrow(chk), check_max_abs_diff = max(abs(chk$s_new - chk$s_old)))
}))
fwrite(out, file.path(OUTD, sprintf("y%d.csv", Y))); print(out)
