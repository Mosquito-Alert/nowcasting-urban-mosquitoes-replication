#!/usr/bin/env Rscript
# =============================================================================
# The article's numbers for the two retrospective series with each year's level
# -----------------------------------------------------------------------------
# Produces the numbers the article quotes on the year levels of the citywide series and of the neighbourhood
# series (R/season_level_functions.R). The level of a year is the year effect of the count model refit with a
# year effect and a trap effect beside its trap-year intercepts (BG_MODEL_YEAR_EFFECTS). The script also sets
# that refit beside the count model without the two terms (BG_MODEL_MAIN), parameter by parameter, because the
# article says that the two terms leave the others where they were.
#
# Needs: the pipeline's store, with the targets BG_MODEL_YEAR_EFFECTS, bg_year_levels,
# predictions_ma_bg_citywide_ts_hindsight and predictions_ma_bg_dates_barris_hindsight built. It only reads
# the store and builds nothing.
#
# Run from the project root:
#   Rscript scripts/hindsight_series_numbers.R
# Environment variables:
#   OUT_DIR               the output directory (default notes)
#   HINDSIGHT_FROM_MODEL  the path of a refitted count model saved with saveRDS(): the levels and the two series
#                         with the level are then computed from that model and not read from the store
#
# Writes hindsight_series_numbers.md and four csv files to the output directory (hindsight_refit_fixed_effects,
# hindsight_year_levels, hindsight_citywide_by_year and hindsight_barris_by_year), and prints the first.
# =============================================================================
suppressMessages({library(targets); library(data.table); library(brms); library(posterior)})
tar_source()
OUT <- Sys.getenv("OUT_DIR", "notes"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
DRY <- Sys.getenv("HINDSIGHT_FROM_MODEL")
tbl <- function(x) { x <- as.data.frame(x); x[] <- lapply(x, function(v) if (is.numeric(v) && all(is.na(v) | v == round(v))) ifelse(is.na(v), "", formatC(v, format = "d")) else if (is.numeric(v)) ifelse(is.na(v), "", formatC(v, format = "fg", digits = 3, flag = "#")) else as.character(v))
  c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"), apply(x, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |"))) }

bg <- tar_read(BG_MODEL_MAIN)
cw0 <- as.data.table(tar_read(predictions_ma_bg_citywide_ts)); br0 <- as.data.table(tar_read(predictions_ma_bg_dates_barris_selected_barris_article))
if (!nzchar(DRY)) { ym <- tar_read(BG_MODEL_YEAR_EFFECTS); lv <- as.data.table(tar_read(bg_year_levels)); cw <- as.data.table(tar_read(predictions_ma_bg_citywide_ts_hindsight)); br <- as.data.table(tar_read(predictions_ma_bg_dates_barris_hindsight))
} else { ym <- readRDS(DRY); lv <- make_bg_year_levels(ym, years = sort(unique(as.integer(format(as.Date(cw0$date), "%Y"))))); cw <- apply_bg_year_levels(cw0, lv); br <- apply_bg_year_levels(br0, lv) }

## 1. the refit beside the count model without the two terms (BG_MODEL_MAIN)
fx <- function(m) { f <- fixef(m); data.table(parameter = rownames(f), estimate = f[, "Estimate"], sd = f[, "Est.Error"]) }
F <- merge(fx(bg), fx(ym), by = "parameter", suffixes = c("_production", "_refit"), sort = FALSE)
F[, shift_in_production_sd := (estimate_refit - estimate_production) / sd_production]
sds <- function(m) rbindlist(lapply(names(VarCorr(m)), function(g) data.table(group = g, sd = VarCorr(m)[[g]]$sd[1, "Estimate"], sd_error = VarCorr(m)[[g]]$sd[1, "Est.Error"])))
G <- merge(sds(bg), sds(ym), by = "group", all = TRUE, suffixes = c("_production", "_refit"))
np <- nuts_params(ym); div <- sum(np$Value[np$Parameter == "divergent__"])
ebfmi <- tryCatch(round(vapply(split(np$Value[np$Parameter == "energy__"], np$Chain[np$Parameter == "energy__"]), function(e) sum(diff(e)^2) / length(e) / stats::var(e), numeric(1)), 2), error = function(e) NA)
sm <- as.data.table(summarise_draws(as_draws_array(ym, variable = c("^b_", "^bsp_", "^sd_", "^r_year\\["), regex = TRUE), "rhat", "ess_bulk"))
fwrite(F, file.path(OUT, "hindsight_refit_fixed_effects.csv"))

## 2. the year levels, with the plain mean of BG_MODEL_MAIN's trap-year intercepts beside them
re <- as.data.table(ranef(bg)$trap_year[, , "Intercept"], keep.rownames = "trap_year"); re[, year := as.integer(substr(trap_year, nchar(trap_year) - 3L, nchar(trap_year)))]
L <- merge(lv, re[, .(plain_mean = mean(Estimate)), by = year], by = "year", all.x = TRUE)
fwrite(L, file.path(OUT, "hindsight_year_levels.csv"))

## 3. reports against the BG year effects (the article's paragraph on season size)
ma <- tar_read(MA_MODEL_MAIN); rp <- data.table(year = as.integer(ma$meta$ylab), reports = ma$fit$summary.random$yr1$mean)
R <- merge(L[measured == TRUE, .(year, level, plain_mean)], rp, by = "year"); R23 <- R[year != 2023]
cc <- function(a, b, d = R, m = "pearson") stats::cor(d[[a]], d[[b]], method = m)

## 4. the citywide series by year, without and with the level
stat <- function(d, suffix) { d <- copy(d)[, `:=`(date = as.Date(date))][, `:=`(year = as.integer(format(date, "%Y")), md = format(date, "%m-%d"))]
  o <- d[, .(jun_oct = mean(bg_count_mean[md >= "06-01" & md <= "10-31"]), annual = mean(bg_count_mean), dec_mar = mean(bg_count_mean[md >= "12-01" | md <= "03-31"]),
             peak = max(bg_count_mean), peak_date = format(date[which.max(bg_count_mean)], "%d %b"), peak_lo = bg_count_ci90ll[which.max(bg_count_mean)], peak_hi = bg_count_ci90ul[which.max(bg_count_mean)],
             last_day = format(max(date), "%d %b")), by = year][order(year)]
  setnames(o, setdiff(names(o), c("year", "peak_date", "last_day")), paste0(setdiff(names(o), c("year", "peak_date", "last_day")), suffix)); o }
S <- merge(stat(cw0, "_base"), stat(cw, ""), by = c("year", "peak_date", "last_day"))
S <- merge(S, lv[, .(year, measured, level, level_sd, factor, factor_lo, factor_hi)], by = "year")
fwrite(S, file.path(OUT, "hindsight_citywide_by_year.csv"))
full <- S[last_day == "31 Dec"]

## 5. the neighbourhood series: June-October mean by neighbourhood and year, with the level
bk <- tryCatch(as.data.table(tar_read(barri_key))[, .(BARRI = as.character(BARRI), name = NOM)], error = function(e) NULL)
bj <- function(d) { d <- copy(d)[, date := as.Date(date)][, `:=`(year = as.integer(format(date, "%Y")), md = format(date, "%m-%d"))]
  d[md >= "06-01" & md <= "10-31", .(jun_oct = mean(bg_count_mean), peak = max(bg_count_mean)), by = .(BARRI = as.character(BARRI), year)] }
B <- merge(bj(br0), bj(br), by = c("BARRI", "year"), suffixes = c("_base", "")); if (!is.null(bk)) B <- merge(B, bk, by = "BARRI", all.x = TRUE)
B[, `:=`(rank_base = frank(-jun_oct_base), rank = frank(-jun_oct)), by = year]
fwrite(B[order(year, rank)], file.path(OUT, "hindsight_barris_by_year.csv"))

md <- c("# The retrospective series with each year's level: the article's numbers", "",
  paste0("Generated ", format(Sys.time(), "%F %T"), " by `scripts/hindsight_series_numbers.R` at ", system("git log --oneline -1 | cut -c1-60", intern = TRUE), "; store `", tar_config_get("store"),
         "`", if (nzchar(DRY)) " (DRY RUN: the refit read from a file, not the store)" else "", ". The level of a year is the year effect of the count model refitted with a year effect and a trap effect beside its trap-year intercepts (`BG_MODEL_YEAR_EFFECTS`); every prediction is the production model's (`BG_MODEL_MAIN`)."), "",
  "## The refit beside the production model", "",
  sprintf("Refit: %d collections, %d post-warmup draws; max R-hat %.3f and smallest bulk ESS %.0f over the population-level parameters, the group standard deviations and the year effects; %d divergent transitions; E-BFMI by chain %s.",
          nrow(ym$data), ndraws(ym), max(sm$rhat, na.rm = TRUE), min(sm$ess_bulk, na.rm = TRUE), div, paste(ebfmi, collapse = ", ")), "",
  tbl(F[, .(parameter, estimate_production, sd_production, estimate_refit, sd_refit, shift_in_production_sd)]), "",
  "Group standard deviations (`trap_year` is the whole of the production model's random part; in the refit it is what is left beside the year and the trap):", "",
  tbl(G), "",
  "## Year levels (log scale; factor = exp(level), with its 90% interval)", "",
  tbl(L[, .(year, traps = n_traps, recurring = n_recurring, measured, level, level_sd, factor, factor_lo, factor_hi, plain_mean)]), "",
  "`plain_mean`: the mean of the year's trap-year intercepts in the production model, for comparison (confounded with which traps were running, and not pooled). A year without BG collections is a typical year (level 0) with the spread of a new year's effect.", "",
  "## Reports against the BG traps across the years with collections", "",
  sprintf("Presence year effect against the BG year effect: Pearson %+.2f, Spearman %+.2f (n %d); without 2023: Pearson %+.2f (n %d).", cc("reports", "level"), cc("reports", "level", m = "spearman"), nrow(R), cc("reports", "level", d = R23), nrow(R23)),
  sprintf("Against the plain yearly means: Pearson %+.2f, Spearman %+.2f; without 2023: %+.2f.", cc("reports", "plain_mean"), cc("reports", "plain_mean", m = "spearman"), cc("reports", "plain_mean", d = R23)), "",
  "## Citywide series by year: without (`_base`) and with the year's level (expected females per trap-day)", "",
  tbl(S[, .(year, to = last_day, measured, factor, jun_oct_base, jun_oct, peak_date, peak_base, peak, peak_lo, peak_hi, annual_base, annual, dec_mar_base, dec_mar)]), "",
  sprintf("Complete years: June-October mean %.2f to %.2f (max over min %.2f; without the level %.2f to %.2f, %.2f); daily peak %.1f to %.1f (without: %.1f to %.1f); December-March mean %.3f to %.3f (without: %.3f to %.3f).",
          min(full$jun_oct), max(full$jun_oct), max(full$jun_oct) / min(full$jun_oct), min(full$jun_oct_base), max(full$jun_oct_base), max(full$jun_oct_base) / min(full$jun_oct_base),
          min(full$peak), max(full$peak), min(full$peak_base), max(full$peak_base), min(full$dec_mar), max(full$dec_mar), min(full$dec_mar_base), max(full$dec_mar_base)),
  sprintf("Highest value of the upper bound of the band: %.1f; of the neighbourhood series: mean %.1f, upper bound %.1f.", max(cw$bg_count_ci90ul), max(br$bg_count_mean), max(br$bg_count_ci90ul)), "",
  "## Neighbourhood series: June-October mean by year, with the level", "",
  tbl(dcast(B, year ~ if (is.null(bk)) BARRI else name, value.var = "jun_oct")), "",
  sprintf("The ranks within a year are those of the series without the level in %d of %d neighbourhood-years (a year's level multiplies every neighbourhood alike); they are in hindsight_barris_by_year.csv.", B[rank == rank_base, .N], nrow(B)))
writeLines(md, file.path(OUT, "hindsight_series_numbers.md")); cat(md, sep = "\n")
