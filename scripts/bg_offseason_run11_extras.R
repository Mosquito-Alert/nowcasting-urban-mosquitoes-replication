#!/usr/bin/env Rscript
# Hurdle forms of the count model, and the Mosquito Alert predictor split into its temporal and spatial parts.
#
# Produces the numbers the article quotes on both. The script runs scripts/bg_offseason_candidates.R unchanged
# (it is sourced) on a subset of its models, with 4,000 iterations, and then writes what that script does not
# give: the pairwise ELPD differences, with their standard errors, against the zero-inflated plug-in form
# (Z2); and, for the split model T, the catch ratio between the most and least favourable trap sites with its
# 90% interval, beside the ratios that the single-slope models imply.
#
# Needs: what scripts/bg_offseason_candidates.R needs (the pipeline's store, notes/hex_context.csv and
# CmdStan). It builds no target.
#
# Run from the project root, with the mode as the one argument:
#   Rscript scripts/bg_offseason_run11_extras.R split    # models T and Z2 (and P0)        -> notes/run11_split_check/
#   Rscript scripts/bg_offseason_run11_extras.R hurdle   # models H1 to H4 and Z2 (and P0) -> notes/run11_hurdle_check/
#
# Writes, in the directory of the mode, the two files of scripts/bg_offseason_candidates.R and a third whose
# name ends in _extras.md. The fits and their leave-one-out objects are saved in the project root as
# bg_offseason_<mode>_fits.rds.
mode <- commandArgs(TRUE)[1]; stopifnot(mode %in% c("split", "hurdle"))
OUTD <- if (mode == "split") "notes/run11_split_check" else "notes/run11_hurdle_check"
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(BG_OFFSEASON_ONLY = if (mode == "split") "T,Z2" else "H1,H2,H3,H4,Z2", BG_OFFSEASON_ITER = "4000", BG_OFFSEASON_OUT = OUTD)
source("scripts/bg_offseason_candidates.R")
suppressMessages(library(posterior))
saveRDS(list(fits = fits, loos = loos), sprintf("bg_offseason_%s_fits.rds", mode))

# The reference of the pairwise differences is the zero-inflated plug-in form.
ref <- "Z2"
pw <- function(a, b) { p <- pair(a, b); sprintf("%s minus %s: %+.1f (SE %.1f; %.1f SE)", a, b, p[["diff"]], p[["se"]], p[["diff"]] / p[["se"]]) }
L <- c(sprintf("# Off-season forms of the BG trap model, further checks (%s): what %s/%s.md does not give", mode, OUTD, STEM), "",
       sprintf("Generated %s by `scripts/bg_offseason_run11_extras.R %s` at %s; store `%s`; iter %d; %d collections.", format(Sys.time(), "%F %T"), mode,
               system("git log --oneline -1 | cut -c1-60", intern = TRUE), tar_config_get("store"), ITER, nrow(d)), "",
       "## ELPD differences (pairwise, from the pointwise LOO values; Z2 is the zero-inflated plug-in form)", "",
       paste0("- ", c(vapply(setdiff(names(fits), c(ref, "P0")), pw, character(1), b = ref), pw(ref, "P0"))), "",
       "Pareto k > 0.7 before refits, and whether they were refitted: the log's \"Pareto k\" lines (the script refits up to 25).")

if (mode == "split") {
  # Slopes per logit (per unit of the log signal for st_log_z): the models are fit on standardised covariates,
  # so each coefficient is divided by the standard deviation of its covariate. R is the range across trap
  # sites of the spatial part of eta, averaged over each site's collections; the catch ratio between the
  # most and the least favourable site under a slope b is exp(R * b).
  dr <- function(fit, v, sc) as.numeric(as_draws_matrix(fit, variable = v)) / sc
  bT_sp <- dr(fits$T, "b_eta_space_z", es_sd); bT_sig <- dr(fits$T, "b_st_log_z", st_log_sd)
  bZ <- dr(fits$Z2, "b_mean_ma_eta_z", eta_sd); bP <- dr(fits$P0, "b_mean_ma_eta_z", eta_sd)
  site <- d[, .(eta_space = mean(eta_space), n = .N), by = trap_name]; R <- diff(range(site$eta_space))
  q <- function(x) sprintf("%.2f (SD %.2f; 90%% %.2f to %.2f)", mean(x), sd(x), quantile(x, .05), quantile(x, .95))
  rat <- function(b, r) { x <- exp(r * b); sprintf("%.1f (90%% %.1f to %.1f)", median(x), quantile(x, .05), quantile(x, .95)) }
  sd2 <- function(b, r) sprintf("%.1f (%.1f to %.1f with the slope +/- 2 SD)", exp(r * mean(b)), exp(r * (mean(b) - 2 * sd(b))), exp(r * (mean(b) + 2 * sd(b))))
  L <- c(L, "", "## Slopes per logit (posterior mean, SD, 90% interval)", "",
         sprintf("- T, on the spatial part (eta_space): %s", q(bT_sp)), sprintf("- T, on the log citywide signal: %s", q(bT_sig)),
         sprintf("- Z2, single slope on eta: %s", q(bZ)), sprintf("- P0, single slope on eta: %s", q(bP)), "",
         "## Catch ratio between the most and least favourable trap sites (posterior median, 90% interval)", "",
         sprintf("%d trap sites; the spatial part of eta averaged over each site's collections runs from %.2f to %.2f logits (range %.2f; site quartiles %.2f to %.2f).",
                 nrow(site), min(site$eta_space), max(site$eta_space), R, quantile(site$eta_space, .25), quantile(site$eta_space, .75)), "",
         sprintf("- T (its slope on the spatial part): %s", rat(bT_sp, R)), sprintf("- Z2 (single slope): %s", rat(bZ, R)), sprintf("- P0 (single slope): %s", rat(bP, R)), "",
         "Over five logits, the arithmetic of the run-10 reply (exp(5 x slope), slope +/- 2 SD):", "",
         sprintf("- T: %s", sd2(bT_sp, 5)), sprintf("- Z2: %s", sd2(bZ, 5)), sprintf("- P0: %s", sd2(bP, 5)))
}
writeLines(L, file.path(OUTD, paste0(STEM, "_extras.md"))); cat(L, sep = "\n"); msg("wrote %s", file.path(OUTD, paste0(STEM, "_extras.md")))
