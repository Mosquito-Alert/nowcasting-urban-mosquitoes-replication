#!/usr/bin/env Rscript
# ============================================================================
# The BG count model off-season: zero-inflated and hurdle candidates, in plug-in form
# ----------------------------------------------------------------------------
# Produces the comparison of alternative forms of the count model's zero part. Run through
# scripts/bg_hurdle_and_split_models.R, it gives the numbers the article quotes on hurdle forms and on the
# split of the Mosquito Alert predictor into its temporal and spatial parts.
#
# A negative binomial count model with no zero part predicts too few zero catches off-season (94% of the
# December-March collections are empty) and the right share in the peak season. Two readings: (i)
# dispersion: one negative-binomial shape for winter and summer; (ii) the mean is too high off-season:
# the model maps the Mosquito Alert predictor (eta = place + time, additive on the logit scale) to counts
# with one slope, the seasonal swing of eta is too small for the seasonal swing of catches, so a
# high-risk cell in winter is predicted like an average cell in summer. The readings call for different
# models; this script tells them apart.
#
# Candidates, all without the measurement-error term (plug-in eta), so that exact leave-one-out
# cross-validation needs no or few refits and the whole script takes about 25 minutes. They are fit to
# identical rows with the priors of the pipeline's count model, and the mean is always that model's
# mean (eta + quadratic effort + trap-year intercepts).
#   P0  negative binomial, constant shape                    (no zero part: the reference of the differences)
#   P1  negative binomial, shape ~ eta                       (dispersion varies with eta)
#   Z0  zero-inflated NB, zi ~ 1
#   Z1  zero-inflated NB, zi ~ off-season flag               (no Mosquito Alert report citywide in the
#       past 7 days)
#   Z1m Z1 with the flag in the mean as well
#   Z2  zero-inflated NB, zi ~ log citywide smart-trap signal (a continuous season; the zero part of
#       the count model that the pipeline fits)
#   Z3  zero-inflated NB, zi ~ eta
#   H1, H2, H3  hurdle NB with hu ~ flag, ~ log citywide signal, ~ eta (one covariate in the zero part)
#   H4  the fair hurdle: hu ~ eta + log signal + effort + trap-year intercepts (in a hurdle model every
#       zero comes from the zero part, so it needs the full predictor)
#   Z2f Z2 with the off-season flag added to zi (does the flag add anything to the signal?)
#   T   for the article's text only, not a candidate for the count model: eta split into eta_space +
#       log citywide signal, where eta_space = eta - b_st * (signal - st_mu) / st_sd (the presence
#       model's own smart-trap term taken out; exact, because that term is linear in the signal). Its
#       slope on eta_space answers "how much do catches rise per unit of the presence model's spatial
#       signal?", the number the article needs in order to say how far the traps validate the spatial
#       pattern. In P0 the single slope is fitted mostly on variation over time and then applied to
#       space.
# What each candidate implies for the prediction of counts (bg_epred_latent_eta() propagates the
# Mosquito Alert draws with E = E_ref * exp(b * delta), which is exact for a log-linear mean):
#   Z0, Z1, Z1m, Z2: nothing changes in the mathematics. The zero part depends on the date only, so
#       E = (1 - zi(date)) * mu(eta) and the multiplier is the same; the prediction rows must carry
#       the flag or the signal;
#   Z3: one extra factor per draw, (1 - zi(eta)) / (1 - zi(eta_ref));
#   H1-H3: the hurdle mean is (1 - hu) * mu / (1 - P_NB(0 | mu)), which is not log-linear in eta, so
#       the function would have to be rewritten around draws of mu, shape and hu.
# The citywide signal is the mean of the daily signal over the deployment (the window of the eta
# covariate); the flag is taken at the collection's end date, as bg_model_data carries it.
#
# Reports, per candidate: ELPD and differences; the eta slope (does a temporal term take the
# seasonal swing off it?); zero share and mean catch, observed against predicted, by season and by
# eta quintile (in-sample, trap-year intercepts included); and population-level expected counts per
# trap-day, without the cap, for a median cell, a 90th-percentile cell and a cell of Sants in winter,
# in a typical July and at the 2024 peak.
#
# Needs: the pipeline's store (targets bg_model_data, MA_MODEL_MAIN and
# sts_hourly_citywide_daily_preds_predictive_full_2018_2025; bg_eta_cmp_plugin if it is there),
# notes/hex_context.csv, which scripts/refresh_zone_notes.R writes, and CmdStan. It builds no target.
#
# Run from the project root:
#   Rscript scripts/bg_offseason_candidates.R
# Environment variables:
#   BG_OFFSEASON_ITER       iterations per chain (default 2000). At exactly 2000, P0 is not fit here
#                           when the store holds bg_eta_cmp_plugin: that fit is used as P0. In
#                           _targets.R that target has a zero-inflation part, which P0 as specified
#                           here has not. scripts/bg_hurdle_and_split_models.R sets 4000, and so fits P0
#                           as specified.
#   BG_OFFSEASON_ONLY       a subset of the candidates, separated by commas (default: all). P0 is always
#                           kept, and the names of the output files then carry the subset.
#   BG_OFFSEASON_RELOO_MAX  the most observations with Pareto k > 0.7 that are refitted exactly
#                           (default 25); with more, the ELPD stays approximate and the log says so
#   BG_OFFSEASON_OUT        the output directory (default notes)
#
# Writes bg_offseason_candidates.md and bg_offseason_candidates.csv to the output directory.
# ============================================================================
suppressMessages({library(targets); library(data.table); library(brms); tar_source()})
ITER <- as.integer(Sys.getenv("BG_OFFSEASON_ITER", "2000")); RELOO_MAX <- as.integer(Sys.getenv("BG_OFFSEASON_RELOO_MAX", "25"))
OUT <- Sys.getenv("BG_OFFSEASON_OUT", "notes")
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n")

## ---- the modelling frame --------------------------------------------------------------------------
# Built as make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr() builds it.
d <- as.data.table(tar_read(bg_model_data)); if ("pseudo" %in% names(d)) d <- d[!(pseudo %in% TRUE)]
d[, trapping_effort := pmax(as.numeric(trapping_effort), 1e-3)]
eta_mu <- mean(d$mean_ma_mean_eta, na.rm = TRUE); eta_sd <- sd(d$mean_ma_mean_eta, na.rm = TRUE)
te_mu <- mean(d$trapping_effort); te_sd <- sd(d$trapping_effort)
d[, `:=`(mean_ma_eta_z = (mean_ma_mean_eta - eta_mu) / eta_sd,
         trapping_effort_z = (trapping_effort - te_mu) / te_sd)][, trapping_effort_z2 := trapping_effort_z^2]
# The citywide signal averaged over each deployment (the eta covariate is a deployment mean too).
ma <- tar_read(MA_MODEL_MAIN); fxm <- ma$fit$summary.fixed; b_st <- fxm["st_z", "mean"]
sig <- as.data.table(extract_st_citywide_daily_covs(tar_read(sts_hourly_citywide_daily_preds_predictive_full_2018_2025)))[, .(date = as.Date(date), s = st_hr_total_pp)]
setkey(sig, date); d[, date := as.Date(date)]
d[, .start := date - pmax(floor(trapping_effort), 0)]      # the window make_ma_bg_preds_sds() averages eta over: end - floor(effort) .. end, inclusive
d[, st_mean := vapply(seq_len(.N), function(i) mean(sig[date >= d$.start[i] & date <= d$date[i], s], na.rm = TRUE), numeric(1))]
d[!is.finite(st_mean), st_mean := st_hr_total_pp]
d[, st_log := log(pmax(st_mean, 1e-3))]; st_log_mu <- mean(d$st_log, na.rm = TRUE); st_log_sd <- sd(d$st_log, na.rm = TRUE)
d[, st_log_z := (st_log - st_log_mu) / st_log_sd]
d[, eta_space := mean_ma_mean_eta - b_st * (st_mean - ma$meta$st_mu) / ma$meta$st_sd]
es_mu <- mean(d$eta_space, na.rm = TRUE); es_sd <- sd(d$eta_space, na.rm = TRUE); d[, eta_space_z := (eta_space - es_mu) / es_sd]
d[, offseason := as.numeric(data.table::fcoalesce(as.numeric(MA_total_7d), 0) == 0)]
d <- d[is.finite(mean_ma_eta_z) & is.finite(st_log_z) & is.finite(eta_space_z) & is.finite(females)]
d[, month := month(date)]
d[, season := fifelse(month %in% c(12, 1, 2, 3), "1 Dec-Mar", fifelse(month %in% c(4, 5, 11), "2 Apr-May, Nov", "3 Jun-Oct"))]
d[, eta_q := paste("eta quintile", cut(mean_ma_eta_z, quantile(mean_ma_eta_z, 0:5 / 5), include.lowest = TRUE, labels = 1:5))]
msg("%d collections, %d zero catches (%.1f%%); eta mean %.3f sd %.3f; eta_space sd %.3f; log signal sd %.3f; cor(eta_space, log signal) %.2f", nrow(d), sum(d$females == 0),
    100 * mean(d$females == 0), eta_mu, eta_sd, es_sd, st_log_sd, cor(d$eta_space, d$st_log))
# How much of eta's variance at the training rows is time, and how much is place.
ty_sd <- d[, .(w = sd(mean_ma_mean_eta), n = .N), by = trap_year][n >= 5]
msg("off-season flag: %d collections (%.1f%%), of which zero catches %.1f%%; other collections: zero catches %.1f%%", sum(d$offseason), 100 * mean(d$offseason),
    100 * d[offseason == 1, mean(females == 0)], 100 * d[offseason == 0, mean(females == 0)])
msg("sd of eta at the training rows %.2f; within trap-years (time) %.2f on average; of the trap-year means (place and year) %.2f",
    eta_sd, weighted.mean(ty_sd$w, ty_sd$n), sd(d[, mean(mean_ma_mean_eta), by = trap_year]$V1))
# Guard: the same rows and scalers as the plug-in model of the pipeline's comparison of count models
# (bg_eta_cmp_plugin), when that target is in the store.
p0_store <- tryCatch(tar_read(bg_eta_cmp_plugin), error = function(e) NULL)
if (!is.null(p0_store)) stopifnot(nrow(p0_store$data) == nrow(d), isTRUE(all.equal(p0_store$data$mean_ma_eta_z, d$mean_ma_eta_z, tolerance = 1e-8)),
                                   isTRUE(all.equal(as.numeric(p0_store$data$females), as.numeric(d$females))))

## ---- the candidates -------------------------------------------------------------------------------
pri <- c(prior(student_t(3, 0, 2.5), class = Intercept), prior(normal(log(2), 0.5), class = Intercept, dpar = "shape"),
         prior(exponential(2), class = sd), prior(normal(0, 0.7), class = b))
mu0 <- females ~ mean_ma_eta_z + (1 | trap_year) + trapping_effort_z + trapping_effort_z2
pzi <- function(dp) c(pri, prior_string("normal(0, 1.5)", class = "b", dpar = dp))
zinb <- zero_inflated_negbinomial(); hnb <- hurdle_negbinomial()
specs <- list(
  P0  = list(label = "NB, constant shape (the form of the article's model; the plug-in rung)", f = bf(mu0, shape ~ 1), fam = negbinomial(), prior = pri),
  P1  = list(label = "NB, shape ~ eta", f = bf(mu0, shape ~ mean_ma_eta_z), fam = negbinomial(), prior = c(pri, prior(normal(0, 0.5), class = b, dpar = "shape"))),
  Z0  = list(label = "ZINB, zi ~ 1", f = bf(mu0, shape ~ 1, zi ~ 1), fam = zinb, prior = pri),
  Z1  = list(label = "ZINB, zi ~ off-season flag", f = bf(mu0, shape ~ 1, zi ~ offseason), fam = zinb, prior = pzi("zi")),
  Z1m = list(label = "ZINB, zi ~ flag, flag also in the mean", f = bf(update(mu0, . ~ . + offseason), shape ~ 1, zi ~ offseason), fam = zinb, prior = pzi("zi")),
  Z2  = list(label = "ZINB, zi ~ log citywide signal", f = bf(mu0, shape ~ 1, zi ~ st_log_z), fam = zinb, prior = pzi("zi")),
  Z3  = list(label = "ZINB, zi ~ eta", f = bf(mu0, shape ~ 1, zi ~ mean_ma_eta_z), fam = zinb, prior = pzi("zi")),
  H1  = list(label = "hurdle NB, hu ~ off-season flag", f = bf(mu0, shape ~ 1, hu ~ offseason), fam = hnb, prior = pzi("hu")),
  H2  = list(label = "hurdle NB, hu ~ log citywide signal", f = bf(mu0, shape ~ 1, hu ~ st_log_z), fam = hnb, prior = pzi("hu")),
  H3  = list(label = "hurdle NB, hu ~ eta", f = bf(mu0, shape ~ 1, hu ~ mean_ma_eta_z), fam = hnb, prior = pzi("hu")),
  # H1-H3 give the hurdle's zero part one covariate, but in a hurdle model every zero comes from that part, whereas in the
  # NB and zero-inflated NB the count part's own zeros respond to eta, effort and the trap-year intercepts. H4 is the fair
  # hurdle: the zero part gets the full predictor.
  H4  = list(label = "hurdle NB, hu ~ eta + log signal + effort + (1 | trap_year)  [the fair hurdle]", fam = hnb, prior = pzi("hu"),
             f = bf(mu0, shape ~ 1, hu ~ mean_ma_eta_z + st_log_z + trapping_effort_z + trapping_effort_z2 + (1 | trap_year))),
  Z2f = list(label = "ZINB, zi ~ log citywide signal + off-season flag", f = bf(mu0, shape ~ 1, zi ~ st_log_z + offseason), fam = zinb, prior = pzi("zi")),
  T   = list(label = "eta split, eta_space + log citywide signal (NB; reported in the text, not a candidate)", fam = negbinomial(), prior = pri,
             f = bf(females ~ eta_space_z + st_log_z + (1 | trap_year) + trapping_effort_z + trapping_effort_z2, shape ~ 1)))
only <- Sys.getenv("BG_OFFSEASON_ONLY", ""); if (nzchar(only)) specs <- specs[intersect(names(specs), c("P0", strsplit(only, ",")[[1]]))]
STEM <- if (nzchar(only)) paste0("bg_offseason_candidates_", gsub("[^A-Za-z0-9]+", "_", only)) else "bg_offseason_candidates"   # a subset run writes its own files
fit_one <- function(s) brm(s$f, data = d, family = s$fam, prior = s$prior, iter = ITER, chains = 4, cores = 4, backend = "cmdstanr",
                           control = list(adapt_delta = 0.97), refresh = 0, silent = 2, seed = 1, save_pars = save_pars(all = TRUE))
fits <- list(); loos <- list()
# At 2,000 iterations the stored bg_eta_cmp_plugin stands in for P0 (see BG_OFFSEASON_ITER in the header).
# Leave-one-out cross-validation is first approximate (Pareto-smoothed importance sampling); the observations
# with Pareto k > 0.7 are then refitted exactly, unless there are more than RELOO_MAX of them.
for (k in names(specs)) {
  msg("fitting %s: %s", k, specs[[k]]$label)
  fits[[k]] <- if (k == "P0" && !is.null(p0_store) && ITER == 2000L) p0_store else fit_one(specs[[k]])
  l <- loo(fits[[k]]); bad <- sum(l$diagnostics$pareto_k > 0.7)
  if (bad > 0 && bad <= RELOO_MAX) l <- tryCatch(loo(fits[[k]], reloo = TRUE, reloo_args = list(cores = 4, refresh = 0, silent = 2)), error = function(e) l)
  loos[[k]] <- l; msg("  %s: elpd %.1f (SE %.1f); Pareto k > 0.7 before refits: %d%s", k, l$estimates["elpd_loo", 1], l$estimates["elpd_loo", 2], bad,
                     if (bad > RELOO_MAX) " -- NOT refitted, treat the ELPD as approximate" else "")
}

## ---- tables --------------------------------------------------------------------------------------
cmp <- as.data.table(loo_compare(loos), keep.rownames = "model")
pair <- function(a, b) { dlt <- loos[[a]]$pointwise[, "elpd_loo"] - loos[[b]]$pointwise[, "elpd_loo"]; c(diff = sum(dlt), se = sqrt(length(dlt) * var(dlt))) }
elpd <- rbindlist(lapply(names(fits), function(k) { fx <- fixef(fits[[k]]); pr <- pair(k, "P0")
  per <- function(r, sc) if (r %in% rownames(fx)) sprintf("%.2f (%.2f)", fx[r, 1] / sc, fx[r, 2] / sc) else ""
  zero_part <- rownames(fx)[grepl("^(zi|hu)_", rownames(fx))]
  data.table(model = k, what = specs[[k]]$label, elpd_loo = round(loos[[k]]$estimates["elpd_loo", 1], 1), se = round(loos[[k]]$estimates["elpd_loo", 2], 1),
             diff_vs_P0 = sprintf("%.1f (%.1f)", pr["diff"], pr["se"]), p_loo = round(loos[[k]]$estimates["p_loo", 1]),
             eta_slope_per_logit = per("mean_ma_eta_z", eta_sd), eta_SPACE_slope_per_logit = per("eta_space_z", es_sd), log_signal_slope = per("st_log_z", st_log_sd),
             shape = sprintf("%.2f", exp(fx["shape_Intercept", 1])), shape_eta = if ("shape_mean_ma_eta_z" %in% rownames(fx)) sprintf("%.2f (%.2f)", fx["shape_mean_ma_eta_z", 1], fx["shape_mean_ma_eta_z", 2]) else "",
             zero_part = paste(sprintf("%s %.2f (%.2f)", zero_part, fx[zero_part, 1], fx[zero_part, 2]), collapse = "; "),
             sd_trap_year = sprintf("%.2f", VarCorr(fits[[k]])$trap_year$sd[1, 1]), max_rhat = round(max(rhat(fits[[k]]), na.rm = TRUE), 3)) }))
elpd <- elpd[order(-elpd_loo)]

ppc <- rbindlist(lapply(names(fits), function(k) {
  nd_k <- min(1000L, ndraws(fits[[k]])); yrep <- posterior_predict(fits[[k]], ndraws = nd_k); ep <- colMeans(posterior_epred(fits[[k]], ndraws = nd_k))
  one <- function(idx, grp) { z <- rowMeans(yrep[, idx, drop = FALSE] == 0)
    data.table(model = k, group = grp, n = length(idx), zero_obs = mean(d$females[idx] == 0), zero_pred = mean(z), zero_lo = quantile(z, .05), zero_hi = quantile(z, .95),
               mean_obs = mean(d$females[idx]), mean_pred = mean(ep[idx]), mean_ratio = mean(ep[idx]) / mean(d$females[idx])) }
  rbind(one(seq_len(nrow(d)), "all"), rbindlist(lapply(sort(unique(d$season)), function(s) one(which(d$season == s), s))),
        rbindlist(lapply(sort(unique(d$eta_q)), function(q) one(which(d$eta_q == q), q)))) }))

# Population-level expected count per trap-day, without the cap, for three kinds of cell at three moments.
hc <- fread("notes/hex_context.csv")
cells <- c(`median cell` = median(hc$static_med_full), `90th-percentile cell` = unname(quantile(hc$static_med_full, .9)),
           `Sants (844)` = hc[as.character(grid_ID) == "844", static_med_full])
lc <- 1.0                                                   # the land-cover intercept of continuous urban fabric, taken as 1.0
moments <- c(`winter (signal 0.3)` = 0.3, `typical July (12)` = 12, `2024 peak (25)` = 25)
grid <- CJ(cell = names(cells), moment = names(moments), sorted = FALSE)
grid[, signal := moments[moment]][, eta := fxm["(Intercept)", "mean"] + fxm["st_z", "mean"] * (signal - ma$meta$st_mu) / ma$meta$st_sd + lc + cells[cell]]
nd <- data.frame(mean_ma_eta_z = (grid$eta - eta_mu) / eta_sd, st_log_z = (log(grid$signal) - st_log_mu) / st_log_sd,
                 eta_space_z = (fxm["(Intercept)", "mean"] + lc + cells[grid$cell] - es_mu) / es_sd,
                 offseason = as.numeric(grepl("^winter", grid$moment)),
                 trapping_effort_z = (1 - te_mu) / te_sd, trap_year = "new")
nd$trapping_effort_z2 <- nd$trapping_effort_z^2
surf <- rbindlist(lapply(names(fits), function(k) { e <- posterior_epred(fits[[k]], newdata = nd, re_formula = NA, ndraws = min(1000L, ndraws(fits[[k]])))
  data.table(model = k, grid[, .(cell, moment, eta = round(eta, 2))], per_trap_day = apply(e, 2, median)) }))
surf_w <- dcast(surf, cell + moment + eta ~ model, value.var = "per_trap_day")

## ---- write ----------------------------------------------------------------------------------------
fwrite(rbind(ppc[, .(table = "ppc", model, group, n, v1 = zero_obs, v2 = zero_pred, v3 = mean_obs, v4 = mean_pred)],
             surf[, .(table = "surface", model, group = paste(cell, moment, sep = " | "), n = NA_integer_, v1 = eta, v2 = per_trap_day, v3 = NA_real_, v4 = NA_real_)]),
       file.path(OUT, paste0(STEM, ".csv")))
md_tab <- function(x) c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
                        apply(x, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
fmt <- function(x, digits = 3) { x <- copy(x); for (j in names(x)) if (is.numeric(x[[j]])) set(x, j = j, value = formatC(x[[j]], format = "fg", digits = digits)); x }
writeLines(c("# Off-season fit of the BG count model: zero-inflated and hurdle candidates, plug-in form", "",
  sprintf("Store at `%s`; %d collections; iter %d; generated %s. Plug-in eta (no measurement-error term); priors as in the article's model.",
          system("git log --oneline -1 | cut -c1-60", intern = TRUE), nrow(d), ITER, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Models and LOO", "", md_tab(fmt(elpd, 4)), "",
  "## Zero share and mean catch, observed vs predicted (in-sample, trap-year intercepts included)", "",
  md_tab(fmt(ppc[, .(model, group, n, zero_obs, zero_pred, zero_lo, zero_hi, mean_obs, mean_pred, mean_ratio)])), "",
  "## Expected females per trap-day at the population level, unclamped (continuous urban fabric, year terms at zero)", "",
  md_tab(fmt(surf_w)), "",
  "Reading guide. Slopes per logit are comparable across models: P0's single slope is applied to place and time alike; model T (for the",
  "text only) gives the slope on the presence model's spatial signal alone. The winter rows of the last table are to be read against",
  "actual winter catches of about 0.02 females per trap-day (the winter rows assume the off-season flag is on), the peak rows against the",
  "largest catch on record (29). `mean_ratio` in the second table is predicted over observed mean catch: the off-season rows are the test."),
  file.path(OUT, paste0(STEM, ".md")))
msg("wrote %s/%s.md and .csv", OUT, STEM)
