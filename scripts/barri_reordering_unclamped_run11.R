#!/usr/bin/env Rscript
# The three neighbourhoods of the article's neighbourhood series, without the prediction cap.
#
# Produces the June-October mean expected count of the three neighbourhoods in 2024 and 2025 without the cap on
# the count model's predictor, beside the capped values of the target
# predictions_ma_bg_dates_barris_selected_barris_article, with each neighbourhood's rank both ways, which
# shows whether the cap changes the order of the three. The cap is taken off by removing its attribute from
# BG_MODEL_MAIN; the points, the draws and the 7-day windows are those of the pipeline's neighbourhood series.
#
# Needs: the pipeline's store (the Mosquito Alert and BG trap models, the 20 m lattice, the citywide smart-trap
# predictions, the daily totals of Mosquito Alert reports and the neighbourhood series). It reads the store
# and builds no target.
#
# Run from the project root:
#   Rscript scripts/barri_reordering_unclamped_run11.R
# Environment variable: BARRI_NDRAWS, the number of posterior draws (default 250). The prediction runs on one
# core, and the script prints the hours it took.
#
# Writes notes/barri_reordering_unclamped_run11.csv and notes/barri_reordering_unclamped_run11.md.
suppressMessages({library(targets); library(data.table); tar_source()})
targets::tar_load_globals()   # the pipeline's packages (tibble, dplyr, RcppRoll, ...): pipeline functions call them without a namespace prefix
say <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...))
ND <- as.integer(Sys.getenv("BARRI_NDRAWS", "250")); three <- c("23", "36", "52")
fit <- tar_read(BG_MODEL_MAIN); fit_u <- fit; attr(fit_u, "bg_eta_clamp_prob") <- NULL; stopifnot(is.null(.bg_eta_clamp_limits(fit_u)), !is.null(.bg_eta_clamp_limits(fit)))
M10 <- tar_read(MA_MODEL_MAIN); pts <- tar_read(prepared_prediction_points_20m); pts <- pts[year == 2023, ]
std <- tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025); ma7 <- tar_read(MA_daily_total)
dates <- c(seq(as.Date("2024-06-01"), as.Date("2024-10-31"), by = "day"), seq(as.Date("2025-06-01"), as.Date("2025-10-31"), by = "day"))
Sys.setenv(TARGETS_CORES = "1", TARGETS_CHUNKSIZE = "30000"); say("unclamped barris prediction: %d dates x %d barris, ndraws %d", length(dates), length(three), ND); t0 <- Sys.time()
out <- predict_ma_bg_dates_barris(these_dates = dates, M10 = M10, bg_ma_model = fit_u, these_pred_points = pts, these_barris = three,
                                  sts_hourly_citywide_daily_preds_predictive = std, MA_daily_total = ma7, ndraws = ND, ncores = 1, window_days = 7, this_chunksize = 30000)
say("done in %.1f h", as.numeric(difftime(Sys.time(), t0, units = "hours")))
u <- as.data.table(out); u[, BARRI := as.character(BARRI)]; u[, year := year(as.Date(date))]
un <- u[, .(jun_oct_mean_unclamped = mean(bg_count_mean), lo_env_unclamped = mean(bg_count_ci90ll), hi_env_unclamped = mean(bg_count_ci90ul)), by = .(BARRI, year)]
s <- as.data.table(tar_read(predictions_ma_bg_dates_barris_selected_barris_article)); s[, BARRI := as.character(BARRI)]; s[, `:=`(year = year(date), m = month(date))]
cl <- s[m %in% 6:10 & year %in% 2024:2025, .(jun_oct_mean_clamped = mean(bg_count_mean)), by = .(BARRI, year)]
bk <- as.data.table(tar_read(barri_key)); bk[, BARRI := as.character(BARRI)]
res <- merge(cl, un, by = c("BARRI", "year"))[order(year, BARRI)]; res[, barri := bk$NOM[match(BARRI, bk$BARRI)]]
res[, rank_clamped := frank(-jun_oct_mean_clamped), by = year]; res[, rank_unclamped := frank(-jun_oct_mean_unclamped), by = year]; res[, ratio := jun_oct_mean_unclamped / jun_oct_mean_clamped]
print(res, digits = 3); fwrite(res, "notes/barri_reordering_unclamped_run11.csv")
f2 <- function(x) formatC(x, digits = 2, format = "f")
md <- c("", "## (iv b) Jun-Oct means WITHOUT the clamp (clamp attribute stripped; same points, draws and windows as the barris branch)", "",
  "| barri | year | clamped mean [rank] | unclamped mean (envelope) [rank] | unclamped / clamped |", "|---|---|---|---|---|",
  sprintf("| %s (%s) | %d | %s [%d] | %s (%s-%s) [%d] | %s |", res$barri, res$BARRI, res$year, f2(res$jun_oct_mean_clamped), as.integer(res$rank_clamped), f2(res$jun_oct_mean_unclamped), f2(res$lo_env_unclamped), f2(res$hi_env_unclamped), as.integer(res$rank_unclamped), f2(res$ratio)), "",
  sprintf("Ranks %s between the clamped and unclamped means in 2024 and 2025.", if (all(res$rank_clamped == res$rank_unclamped)) "are identical" else "DIFFER"))
writeLines(c("# Item 77(b): the three article neighbourhoods without the prediction cap (run 11)",
             paste0("Generated ", format(Sys.time(), "%F %T"), " by `scripts/barri_reordering_unclamped_run11.R`; store `", tar_config_get("store"), "`; ndraws ", ND, "."), md),
           "notes/barri_reordering_unclamped_run11.md"); say("wrote notes/barri_reordering_unclamped_run11.md")
