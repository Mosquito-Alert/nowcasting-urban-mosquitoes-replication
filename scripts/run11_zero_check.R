#!/usr/bin/env Rscript
# Posterior predictive check of the BG trap model against the catches.
#
# Produces the numbers the article quotes on the fit of the count model to the trap data: the share of zero
# catches and the mean catch, predicted against observed, by season, by quintile of the Mosquito Alert
# predictor (eta), by length of deployment and by year; the calibration by year; the table of the cap on the
# predictor (the clamp); and the expected catch at Mosquito Alert probabilities of 25% and 50%.
# Every group has two predicted means. The in-sample one is the posterior predictive mean of the model fit on
# all data (1,000 draws, trap-year intercepts included). The population-level one, which is what the maps
# show, leaves the trap-year intercepts out, takes each row at its own trapping effort and applies the cap.
#
# Needs: the pipeline's store (targets BG_MODEL_MAIN and bg_model_data). It stops unless BG_MODEL_MAIN is the
# zero-inflated negative binomial model with the smart-trap signal in its zero-inflation part.
#
# Run from the project root:
#   Rscript scripts/run11_zero_check.R
#
# Writes notes/run11_zero_check.md (all the tables), notes/run11_zero_ppc.csv (the groups) and
# notes/run11_calibration_by_year.csv.
suppressMessages({library(targets); library(data.table); library(brms); library(posterior); tar_source()})
fit <- tar_read(BG_MODEL_MAIN); bmd <- as.data.table(tar_read(bg_model_data))
stopifnot(bg_model_has_zi_signal(fit), fit$family$family == "zero_inflated_negbinomial")
# The data frame of the fit has no dates. Each of its rows is matched to bg_model_data on the trap-year, the
# catch and the standardised effort and predictor, which gives its date and its trapping effort.
fd <- as.data.table(fit$data); sc <- attr(fit, "bg_ma_model_scalers"); bd <- copy(bmd)
bd[, eff_z := (trapping_effort - sc$trapping_effort$mean) / sc$trapping_effort$sd]; bd[, eta_z := (mean_ma_mean_eta - sc$mean_ma_eta$mean) / sc$mean_ma_eta$sd]
bd[, key := paste(trap_year, females, round(eff_z, 6), round(eta_z, 6))]; fd[, key := paste(trap_year, females, round(trapping_effort_z, 6), round(mean_ma_eta_z, 6))]
bd2 <- bd[match(fd$key, bd$key)]; stopifnot(!anyNA(bd2$date)); fd[, `:=`(date = as.Date(bd2$date), effort = bd2$trapping_effort, year = as.integer(format(as.Date(bd2$date), "%Y")))]
fd[, month := as.integer(format(date, "%m"))]; fd[, season := fifelse(month %in% c(12, 1, 2, 3), "Dec-Mar", fifelse(month %in% c(4, 5, 11), "Apr-May, Nov", "Jun-Oct"))]
qs <- quantile(fd$mean_ma_eta_z, 0:5 / 5)
fd[, eta_q := cut(mean_ma_eta_z, qs, include.lowest = TRUE, labels = paste0("Q", 1:5))]; fd[, depl := cut(effort, c(0, 1, 5, 8, Inf), labels = c("1 day", "2-5 days", "6-8 days", "9+ days"))]
set.seed(1); pp <- posterior_predict(fit, ndraws = 1000); z <- pp == 0
ep_pop <- colMeans(bg_epred_latent_eta(fit, as.data.frame(fd), re_formula = NA, prepared = TRUE))   # population level, each row at its own effort, with the cap
grp <- function(lab, idx) data.table(group = lab, n = length(idx), zero_obs = mean(fd$females[idx] == 0), zero_pred = mean(rowMeans(z[, idx, drop = FALSE])), zero_lo = quantile(rowMeans(z[, idx, drop = FALSE]), .05), zero_hi = quantile(rowMeans(z[, idx, drop = FALSE]), .95), mean_obs = mean(fd$females[idx]), mean_pred_insample = mean(colMeans(pp[, idx, drop = FALSE])), mean_ratio_insample = mean(colMeans(pp[, idx, drop = FALSE])) / mean(fd$females[idx]), mean_pred_pop = mean(ep_pop[idx]), ratio_pop = mean(ep_pop[idx]) / mean(fd$females[idx]))
rows <- list(grp("all", seq_len(nrow(fd)))); for (s in c("Dec-Mar", "Apr-May, Nov", "Jun-Oct")) rows[[length(rows) + 1]] <- grp(paste("season", s), which(fd$season == s))
for (q in paste0("Q", 1:5)) rows[[length(rows) + 1]] <- grp(paste("eta", q), which(fd$eta_q == q)); for (d in levels(fd$depl)) rows[[length(rows) + 1]] <- grp(paste("deployment", d), which(fd$depl == d)); for (y in sort(unique(fd$year))) rows[[length(rows) + 1]] <- grp(paste("year", y), which(fd$year == y))
chk <- rbindlist(rows); cal <- fd[, .(collections = .N, traps = uniqueN(trap_year), obs_mean = mean(females), pred_mean = mean(ep_pop[.I]), ratio = mean(ep_pop[.I]) / mean(females)), by = year][order(year)]
cl <- make_bg_eta_clamp_table(fit); ce <- make_bg_model_ce_table(fit, ma_probs = c(0.25, 0.50))
f3 <- function(x) formatC(x, digits = 3, format = "f"); f1 <- function(x) formatC(x, digits = 1, format = "f")
qb <- sprintf("eta quintile bounds (training eta_z): %s", paste(formatC(qs, digits = 2, format = "f"), collapse = ", "))
md <- c("## Zero check and mean catch on the run-11 production fit (in-sample posterior predictive, 1000 draws; population-level ratio at each row's own effort, clamp attached)", "", qb, "",
  "| group | n | zero obs | zero pred (90%) | mean obs | mean pred in-sample | ratio | mean pred population | ratio |", "|---|---|---|---|---|---|---|---|---|",
  sprintf("| %s | %d | %s | %s (%s-%s) | %s | %s | %s | %s | %s |", chk$group, chk$n, f3(chk$zero_obs), f3(chk$zero_pred), f3(chk$zero_lo), f3(chk$zero_hi), f1(chk$mean_obs), f1(chk$mean_pred_insample), f3(chk$mean_ratio_insample), f1(chk$mean_pred_pop), f3(chk$ratio_pop)), "",
  "## Calibration by year (population level, own effort)", "", "| year | collections | traps | observed mean | predicted mean | ratio |", "|---|---|---|---|---|---|",
  sprintf("| %d | %d | %d | %s | %s | %s |", cal$year, cal$collections, cal$traps, f1(cal$obs_mean), f1(cal$pred_mean), f3(cal$ratio)), "",
  "## Clamp table", "", paste(capture.output(print(as.data.frame(cl))), collapse = "\n"), "", "## Conditional-effect anchors (25%, 50%)", "", paste(capture.output(print(as.data.frame(ce))), collapse = "\n"))
writeLines(md, "notes/run11_zero_check.md"); fwrite(chk, "notes/run11_zero_ppc.csv"); fwrite(cal, "notes/run11_calibration_by_year.csv")
cat("wrote notes/run11_zero_check.md\n"); print(chk[, .(group, n, zero_obs = round(zero_obs, 3), zero_pred = round(zero_pred, 3), ratio_insample = round(mean_ratio_insample, 2), ratio_pop = round(ratio_pop, 2))])
