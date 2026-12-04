#!/usr/bin/env Rscript
# The trapping-effort curve of the BG trap model with and without the longest deployments.
#
# Produces the numbers the article quotes on the 13 collections that lasted longer than three weeks. Under
# two fits it reports the turning point of the quadratic effort curve, -b1 / (2 b2), in days, with its 90%
# interval (from the posterior draws); the slope on the Mosquito Alert predictor (eta); and the expected catch
# at Mosquito Alert probabilities of 25% and 50% (at mean effort, with a 90% interval, the predictor capped at
# the 99th percentile as in the pipeline). The first fit is the model fit on all 2,079 collections
# (BG_MODEL_MAIN, read from the store). The second is a refit on the collections with effort <= 21 days, with
# the same measurement-error term (me()), quadratic effort term and trap-year intercepts. As it is called
# here the refit has 2,000 iterations and no zero-inflation part (zi_signal is left at its default).
#
# Needs: the pipeline's store (targets BG_MODEL_MAIN and bg_model_data) and CmdStan, for the refit. No target
# is built.
#
# Run from the project root:
#   Rscript scripts/bg_effort_tail_refit_run11.R
# It prints the minutes the refit took, its largest R-hat and its number of divergent transitions.
#
# Writes notes/bg_effort_tail_refit_run11.csv.
suppressMessages({library(targets); library(data.table); library(brms); library(posterior); tar_source()})
nchains <- 4L; threads_per_chain <- 2L   # as in the pipeline's fit (the two are set in _targets.R, not in R/)
fin <- tar_read(BG_MODEL_MAIN); bd <- as.data.table(tar_read(bg_model_data))
sub <- bd[trapping_effort <= 21]; cat("bg_model_data rows", nrow(bd), "-> effort <= 21 days:", nrow(sub), "\n")
t0 <- Sys.time()
ref <- make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(bg_model_data = as.data.frame(sub), nchains = nchains, threads_per_chain = threads_per_chain,
        iter = 2000, use_me = TRUE, effort_term = "quad_raw", include_eta = TRUE, include_ma7 = FALSE, shape_eta = FALSE)
ref <- set_bg_eta_clamp(ref, 0.99); cat(sprintf("refit: %d rows, %.1f min, max R-hat %.3f, divergences %d\n", nrow(ref$data), as.numeric(difftime(Sys.time(), t0, units = "mins")), max(rhat(ref), na.rm = TRUE), sum(nuts_params(ref)$Value[nuts_params(ref)$Parameter == "divergent__"])))
turn <- function(fit) { sc <- attr(fit, "bg_ma_model_scalers")$trapping_effort; d <- as_draws_matrix(fit); b1 <- d[, "b_trapping_effort_z"]; b2 <- d[, "b_trapping_effort_z2"]
  zs <- -b1 / (2 * b2); days <- zs * sc$sd + sc$mean; c(median = median(days), q05 = quantile(days, .05), q95 = quantile(days, .95), mean_effort = sc$mean, sd_effort = sc$sd) }
row <- function(fit, lab) { tp <- turn(fit); fx <- fixef(fit, probs = c(.05, .95)); ce <- make_bg_model_ce_table(fit, ma_probs = c(0.25, 0.50)); r2 <- bayes_R2(fit)
  data.table(fit = lab, collections = nrow(fit$data), max_effort = max(fit$data$trapping_effort_z * attr(fit, "bg_ma_model_scalers")$trapping_effort$sd + attr(fit, "bg_ma_model_scalers")$trapping_effort$mean),
    turning_point_days = round(tp[["median"]], 1), tp_q05 = round(tp[["q05.5%"]], 1), tp_q95 = round(tp[["q95.95%"]], 1),
    eta_slope = round(fx["memean_ma_eta_zmean_ma_eta_sd_z", "Estimate"], 3), eta_q05 = round(fx["memean_ma_eta_zmean_ma_eta_sd_z", "Q5"], 3), eta_q95 = round(fx["memean_ma_eta_zmean_ma_eta_sd_z", "Q95"], 3),
    effort_z = round(fx["trapping_effort_z", "Estimate"], 3), effort_z2 = round(fx["trapping_effort_z2", "Estimate"], 4),
    ce25 = round(ce$median[1], 1), ce25_lo = round(ce$lower[1], 1), ce25_hi = round(ce$upper[1], 1), ce50 = round(ce$median[2], 1), ce50_lo = round(ce$lower[2], 1), ce50_hi = round(ce$upper[2], 1),
    ce_effort_ref_days = round(ce$effort_ref_days[1], 2), bayes_R2 = round(r2[1, "Estimate"], 3), max_rhat = round(max(rhat(fit), na.rm = TRUE), 3)) }
out <- rbind(row(fin, sprintf("production (all %d, me())", nrow(fin$data))), row(ref, "effort <= 21 days (me() refit)"))
print(as.data.frame(out)); fwrite(out, "notes/bg_effort_tail_refit_run11.csv"); cat("wrote notes/bg_effort_tail_refit_run11.csv\n")
