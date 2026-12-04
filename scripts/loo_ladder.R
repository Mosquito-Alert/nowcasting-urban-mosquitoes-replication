# The comparison of count models by leave-one-out cross-validation (the "ladder").
#
# Produces the article's supplementary table that compares specifications of the BG trap model. The script
# builds the target bg_eta_model_comparison with whatever it still needs (the models and their leave-one-out
# objects), checks that each of them built without error in this store, and prints the table.
#
# Needs: the pipeline's store, with the data of the BG trap model built, and CmdStan. Unlike the other
# scripts, this one runs the pipeline (for that one target).
#
# Run from the project root, after the rest of the pipeline:
#   nice -4 Rscript scripts/loo_ladder.R
# It takes most of a day: the observations that approximate leave-one-out cross-validation cannot handle
# are refitted, and for the model with the measurement-error term those refits are long (docs/running.md).
#
# Writes the targets to the store and the table to loo_ladder_result.rds in the project root.
library(targets)
# The seven models (rungs): full (the pipeline's count model, the only fit with the measurement-error term),
# plugin, etaonly, stonly, nomamod and noma, all zero-inflated, and nozi (the plug-in form without zero
# inflation).
# The leave-one-out targets use reloo = TRUE, which is required: with reloo = FALSE the ranking flips.
# moment_match = TRUE makes brms recompile each cmdstanr fit through rstan, that is, through R's own Makeconf
# toolchain and not through CmdStan's make/local, so the compiler has to work for both.
tar_make(names = bg_eta_model_comparison, reporter = "balanced")
# The pipeline runs with error = "continue", so tar_make() returns normally even when every rung failed,
# and tar_read() then hands back the comparison of an earlier run. Nothing is reported unless every rung
# built without error in this store.
rungs <- c("loo_bg_eta_cmp_full", "loo_bg_eta_cmp_etaonly", "loo_bg_eta_cmp_nomamod",
           "loo_bg_eta_cmp_noma", "loo_bg_eta_cmp_plugin", "loo_bg_eta_cmp_stonly", "loo_bg_eta_cmp_nozi",
           "bg_eta_model_comparison")
m <- tar_meta(fields = c(name, error, time), targets_only = TRUE)
m <- m[m$name %in% rungs, ]
bad <- m$name[!is.na(m$error)]
if (length(bad)) stop("ladder rungs errored (tar_read() would return a stale object): ",
                      paste(bad, collapse = ", "), "\n  first error: ", m$error[m$name == bad[1]][1])
missing <- setdiff(rungs, m$name)
if (length(missing)) stop("ladder rungs never built: ", paste(missing, collapse = ", "))
cmp <- tar_read(bg_eta_model_comparison)
if (is.data.frame(cmp) && nrow(cmp) < 7) stop("expected seven rungs in bg_eta_model_comparison, got ", nrow(cmp))
cat("\n===== bg_eta_model_comparison (rungs built", format(min(m$time), "%Y-%m-%d %H:%M"), "to",
    format(max(m$time), "%Y-%m-%d %H:%M"), ") =====\n"); print(cmp)
saveRDS(cmp, "loo_ladder_result.rds")
