#!/usr/bin/env Rscript
# =============================================================================
# Season size in hindsight: what the year-specific terms of the three models say about the level of each
# completed season
# -----------------------------------------------------------------------------
# Produces the article's supplementary table of season size. None of these terms enters a prediction.
#   reports      the presence model's citywide year effect (MA_MODEL_MAIN, logit): reports per unit of estimated
#                effort, so it also moves with participation and with changes to the app (see the article's
#                Materials and Methods);
#   BG traps     the year's level estimated from the count model's trap-year intercepts (BG_MODEL_MAIN, log), which
#                hold how far each trap's catches that year ran above or below what the model predicts for its
#                location (through the presence model's predictor), dates and effort. The level is the target
#                `bg_year_levels` (R/season_level_functions.R: the year effect of the count model refit with a
#                year effect and a trap effect, because the plain mean of a year's intercepts is confounded with
#                which traps were running and is not pooled); the plain mean is kept beside it as `bg_simple`;
#   smart traps  the smart-trap model's device-by-year intercepts (ST_MODEL_MAIN, log), compared within devices:
#                a weighted two-way fit (device + year, weights 1/sd^2) of the device-years with at least 2,000
#                trap-hours, in two blocks that share no device (the five original devices, 2021-2024; the devices
#                running through both 2025 and 2026), each centred within its block.
#
# Needs: the pipeline's store (targets MA_MODEL_MAIN, BG_MODEL_MAIN, bg_year_levels and ST_MODEL_MAIN). It only
# reads the store, and takes seconds.
#
# Run from the project root:
#   Rscript scripts/season_size_hindsight.R
# Environment variables:
#   OUT_DIR               the output directory (default notes)
#   HINDSIGHT_FROM_MODEL  the path of a refitted count model saved with saveRDS(): the BG year levels are then
#                         computed from that model (make_bg_year_levels()) and not read from the store
#
# Writes season_size_hindsight.csv and season_size_hindsight.md to the output directory, and prints the second.
# =============================================================================
suppressMessages({library(targets); library(data.table); library(brms)})
tar_source()
OUT <- Sys.getenv("OUT_DIR", "notes"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_HOURS <- 2000

## reports: the presence model's citywide year effect
ma <- tar_read(MA_MODEL_MAIN); s <- ma$fit$summary.random$yr1
rep_tab <- data.table(year = as.integer(ma$meta$ylab), reports = s$mean, reports_sd = s$sd)
yt <- if (is.null(ma$meta$year_term)) "rw1 (run 10 or earlier)" else ma$meta$year_term
yp <- if (is.null(ma$meta$year_in_prediction)) TRUE else ma$meta$year_in_prediction

## BG traps: mean trap-year intercept by year (the year is the last four characters of the trap-year label)
bg <- tar_read(BG_MODEL_MAIN)
re <- as.data.table(ranef(bg)$trap_year[, , "Intercept"], keep.rownames = "trap_year")
re[, year := as.integer(substr(trap_year, nchar(trap_year) - 3L, nchar(trap_year)))]
stopifnot(!anyNA(re$year))
bg_tab <- re[, .(bg_simple = mean(Estimate), bg_traps = .N), by = year]
DRY <- Sys.getenv("HINDSIGHT_FROM_MODEL")     # optional: a refitted count model read from a file, in place of the stored levels
lv <- if (nzchar(DRY)) make_bg_year_levels(readRDS(DRY), years = sort(unique(re$year))) else as.data.table(tar_read(bg_year_levels))
bg_tab <- merge(bg_tab, lv[measured == TRUE, .(year, bg = level, bg_sd = level_sd, bg_recurring = n_recurring)], by = "year")

## smart traps: device-by-year intercepts compared within devices
st <- tar_read(ST_MODEL_MAIN); ty <- st$meta$trap_year_ri
st_tab <- data.table(year = integer(), smart_traps = numeric(), st_block = character(), st_devices = integer())
if (!is.null(ty)) {
  ty <- as.data.table(ty)[, trap_ID := as.character(trap_ID)]
  hrs <- as.data.table(st$fit$.args$data)[, .(trap_hours = .N), by = .(trap_ID = as.character(trap_ID), year = year(as.Date(.date)))]
  ty <- merge(ty, hrs, by = c("trap_ID", "year"), all.x = TRUE)[trap_hours >= MIN_HOURS]
  fit_block <- function(d, label) {
    d <- copy(d)[, w := 1 / sd^2]
    m <- lm(mean ~ 0 + factor(year) + factor(trap_ID), data = d, weights = w, contrasts = list(`factor(trap_ID)` = "contr.sum"))
    co <- coef(m); yy <- co[grep("^factor\\(year\\)", names(co))]
    data.table(year = as.integer(sub("factor\\(year\\)", "", names(yy))), smart_traps = as.numeric(yy) - mean(yy), st_block = label,
               st_devices = d[, uniqueN(trap_ID), by = year][order(year), V1])
  }
  b1 <- ty[trap_ID %in% paste("ASPB", 1:5) & year %in% 2021:2024]
  both <- ty[year %in% 2025:2026, .N, by = trap_ID][N == 2, trap_ID]
  b2 <- ty[year %in% 2025:2026 & trap_ID %in% both]
  st_tab <- rbind(if (nrow(b1)) fit_block(b1, "2021-2024: the five original devices"),
                  if (length(both)) fit_block(b2, sprintf("2025-2026: the %d devices running in both years", length(both))))
}

x <- merge(merge(rep_tab, bg_tab, by = "year", all = TRUE), st_tab, by = "year", all = TRUE)[order(year)]
fwrite(x, file.path(OUT, "season_size_hindsight.csv"))

cc <- function(a, b, d = x, m = "pearson") { k <- !is.na(d[[a]]) & !is.na(d[[b]]); c(r = cor(d[[a]][k], d[[b]][k], method = m), n = sum(k)) }
r_bg <- cc("reports", "bg"); rs_bg <- cc("reports", "bg", m = "spearman"); r_bg_simple <- cc("reports", "bg_simple")
r_bg_no23 <- cc("reports", "bg", d = x[year != 2023])
x1 <- x[year %in% 2021:2024 & !is.na(smart_traps)][, reports_c := reports - mean(reports)]
r_st <- if (nrow(x1) >= 3) cc("reports_c", "smart_traps", d = x1) else c(r = NA, n = nrow(x1))
d26 <- function(col) x[year == 2026, get(col)] - x[year == 2025, get(col)]
md <- c("# Season size in hindsight: the year-specific terms of the three models",
  "",
  paste0("Generated ", format(Sys.time(), "%F %T"), " by `scripts/season_size_hindsight.R` at ", system("git log --oneline -1 | cut -c1-60", intern = TRUE),
         "; store `", tar_config_get("store"), "`. Presence model year term: ", yt, "; in predictions: ", yp, ". None of these terms enters a prediction in run 11."),
  "",
  "| Year | Reports: year effect (logit, sd) | BG traps: year effect of the refitted count model (log, sd; traps, of which recurring) | BG traps: plain mean of the intercepts | Smart traps: year level within devices (log; devices) |",
  "|---|---|---|---|---|",
  x[, sprintf("| %d | %s | %s | %s | %s |", year,
              ifelse(is.na(reports), "", sprintf("%+.2f (%.2f)", reports, reports_sd)),
              ifelse(is.na(bg), "", sprintf("%+.2f (%.2f; %d, %d)", bg, bg_sd, bg_traps, bg_recurring)),
              ifelse(is.na(bg_simple), "", sprintf("%+.2f", bg_simple)),
              ifelse(is.na(smart_traps), "", sprintf("%+.2f (%d)", smart_traps, st_devices)))],
  "",
  sprintf("Reports against the BG year levels across years: Pearson %+.2f, Spearman %+.2f (n %d); without 2023: Pearson %+.2f. Against the plain means of the intercepts: Pearson %+.2f.", r_bg[["r"]], rs_bg[["r"]], r_bg[["n"]], r_bg_no23[["r"]], r_bg_simple[["r"]]),
  sprintf("Reports (centred over 2021-2024) against the smart traps' 2021-2024 block: Pearson %+.2f (n %d).", r_st[["r"]], r_st[["n"]]),
  if (nrow(x[year %in% 2025:2026 & !is.na(smart_traps)]) == 2) sprintf("2026 against 2025: reports %+.2f, smart traps %+.2f (no BG data for 2026).", d26("reports"), d26("smart_traps")),
  "Smart-trap blocks share no device, so their values are comparable only within a block: 2021-2024 among the five original devices, 2025-2026 among the devices that ran through both years.")
writeLines(md, file.path(OUT, "season_size_hindsight.md")); cat(md, sep = "\n")
