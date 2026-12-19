#!/usr/bin/env Rscript
# =============================================================================
# The article's robustness check for releases of the Mosquito Alert app
# -----------------------------------------------------------------------------
# Produces the numbers of the article's supplementary text on app releases: the change in fit when the
# presence model is given an intercept for each period between releases, the era effects, where the change in
# fit falls, and how far the hexagon predictions and their top sets change.
#
# The presence model of the article (make_ma_model_inla()) has no app-era term: its citywide year effect,
# a nuisance term in no prediction, takes up whatever shifts a whole season's reports per unit of estimated effort.
# A release that changed how background positions are recorded within a season (4.1.0, late June 2025) is taken up
# only as that season's average. This script refits the presence model with app-era intercepts by the rules of
# R/app_era_functions.R (make_ma_model_inla_eras(): an era per release that changed how background positions or
# report locations are recorded; its own intercept once it holds 25 presences; fixed effects summing to zero by
# rows; in no prediction), on the same inputs, and compares fit, effects and maps with the model without eras.
#
# Needs: the pipeline's store (the Mosquito Alert model and its inputs) and INLA. It only reads the store.
# It makes three INLA fits and takes a few minutes.
#
# Run from the project root:
#   Rscript scripts/app_era_sensitivity.R
# Environment variable: OUT_DIR, the output directory (default notes).
#
# Writes app_era_sensitivity.md, app_era_sensitivity_effects.csv and app_era_sensitivity_maps.csv to the
# output directory.
# =============================================================================
suppressMessages({library(targets); library(data.table); library(INLA)})
tar_source()
OUT <- Sys.getenv("OUT_DIR", "notes"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
lines <- character(0); say <- function(...) { s <- paste0(...); lines <<- c(lines, s); cat(s, "\n") }
tbl <- function(x) { x <- as.data.frame(x); x[] <- lapply(x, function(v) trimws(format(v)))   # by column: a row of an all-numeric table formatted as one vector would get 4 decimals or e-notation
  c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
  apply(x, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))) }

tar_load(c(D_mod_df_M10_sts_hourly_predictive_full, car_grid, W_barri, prepared_prediction_points_100m))
prod <- tar_read(MA_MODEL_MAIN)
args <- list(D_mod_df_M10_sts_hourly_predictive = D_mod_df_M10_sts_hourly_predictive_full, car_grid = car_grid,
             W_barri = W_barri, prepared_prediction_points = prepared_prediction_points_100m, config = FALSE)
t0 <- Sys.time()
m0 <- do.call(make_ma_model_inla, args)                                        # main specification
m0b <- do.call(make_ma_model_inla_eras, c(args, list(era_term = "none")))      # the copy without eras: must be m0
m1 <- do.call(make_ma_model_inla_eras, args)                                   # app eras by the rule
cat("three fits in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

n_obs <- function(m) nrow(m$fit$summary.fitted.values) - nrow(m$citywide_pred)
lw <- function(m) m$fit$waic$local.waic[seq_len(n_obs(m))]
stopifnot(n_obs(m0) == n_obs(m1), n_obs(m0) == n_obs(m0b))
copy_ok <- abs(m0b$fit$waic$waic - m0$fit$waic$waic) < 0.5
if (!copy_ok) warning("make_ma_model_inla_eras(era_term = 'none') does not reproduce make_ma_model_inla(): the copy has drifted")

# the modelling rows, rebuilt as make_ma_model_inla() builds them (same filters, same order)
g <- make_ma_inla_graphs(car_grid, W_barri)
d0 <- as.data.table(D_mod_df_M10_sts_hourly_predictive_full)
d0 <- d0[as.character(grid_ID) %in% g$all_ids & !is.na(code_2018)]
d0 <- d0[!is.na(match(as.character(BARRI), g$barri_ids)) & !is.na(st_hr_total_pp)]
stopifnot(nrow(d0) == n_obs(m1))
d0[, `:=`(date = as.Date(date), yr = as.integer(as.character(year)), y = as.integer(presence))]
d0[, era := as.character(assign_app_era(date))]
d0[, dw := lw(m1) - lw(m0)]

say("# App eras in the presence model: robustness check on the article's inputs")
say("")
say("Generated ", format(Sys.time(), "%F %T"), " by `scripts/app_era_sensitivity.R` at ", system("git log --oneline -1 | cut -c1-60", intern = TRUE),
    "; store `", tar_config_get("store"), "`. Production fit `MA_MODEL_MAIN` (the article model) against the same model with app-era intercepts ",
    "(`make_ma_model_inla_eras()`, R/app_era_functions.R: coarse eras, own intercept from ", m1$meta$era_min_presences,
    " presences, fixed effects summing to zero by rows, in no prediction). Rows: ", nrow(d0), " (", sum(d0$y), " presences, ", sum(1 - d0$y), " pseudoabsences).")
say("")
say("## Fit (WAIC; lower is better; SE of a difference from the pointwise values)")
dd <- lw(m1) - lw(m0); se <- sqrt(length(dd)) * sd(dd)
fit_tab <- data.table(model = c("MA_MODEL_MAIN as stored", "article model refitted", "the era copy with era_term = 'none'", "with app-era intercepts"),
                      WAIC = round(c(prod$meta$waic, m0$fit$waic$waic, m0b$fit$waic$waic, m1$fit$waic$waic), 1))
lines <- c(lines, tbl(fit_tab)); print(fit_tab)
say("")
say(sprintf("Difference, app eras minus the article model: %+.1f (SE %.1f). The era copy reproduces the production model: %s.", sum(dd), se, if (copy_ok) "yes" else "NO"))
say("")
say("## Eras")
say("Eras kept: ", paste(m1$meta$era_levels, collapse = ", "), if (length(m1$meta$era_merged)) paste0("; merged (fewer than ", m1$meta$era_min_presences, " presences): ", paste(m1$meta$era_merged, collapse = "; ")) else "; none merged", ".")
cnt <- d0[, .(presences = sum(y), pseudoabsences = sum(1 - y)), by = era][order(match(era, levels(assign_app_era(Sys.Date()))))]
lines <- c(lines, "", tbl(cnt)); print(cnt)
eff <- function(m, term, labels, model) { s <- m$fit$summary.random[[term]]; if (is.null(s)) return(NULL)
  data.table(model = model, term = term, level = labels[seq_len(nrow(s))], mean = s$mean, sd = s$sd, lo = s$`0.025quant`, hi = s$`0.975quant`) }
E <- rbindlist(list(eff(m1, "era1", m1$meta$era_levels, "app eras"),
                    eff(m0, "yr1", m0$meta$ylab, "article model"), eff(m1, "yr1", m1$meta$ylab, "app eras")))
fx <- function(m, model) { s <- m$fit$summary.fixed; data.table(model = model, term = "fixed", level = rownames(s), mean = s$mean, sd = s$sd, lo = s$`0.025quant`, hi = s$`0.975quant`) }
E <- rbind(E, fx(m0, "article model"), fx(m1, "app eras"))
sdh <- function(m, model) { h <- m$fit$summary.hyperpar; i <- grep("^Precision for", rownames(h))
  data.table(model = model, term = "sd", level = sub("Precision for ", "", rownames(h)[i]), mean = 1 / sqrt(h$mean[i]), sd = NA_real_, lo = 1 / sqrt(h$`0.975quant`[i]), hi = 1 / sqrt(h$`0.025quant`[i])) }
E <- rbind(E, sdh(m0, "article model"), sdh(m1, "app eras"))
fwrite(E, file.path(OUT, "app_era_sensitivity_effects.csv"))
say("")
say("Era effects (logit; sum to zero weighted by rows): ", paste(E[model == "app eras" & term == "era1", sprintf("%s %+.2f (sd %.2f)", level, mean, sd)], collapse = ", "), ".")
say("")
say("## Where the difference in fit falls (sum of pointwise WAIC changes, eras minus the article model; rows)")
dec <- dcast(d0[, .(v = sprintf("%+.1f (%d)", sum(dw), .N)), by = .(yr, era)], yr ~ factor(era, levels = levels(assign_app_era(Sys.Date()))), value.var = "v", fill = "")
lines <- c(lines, tbl(dec)); print(dec)
say("")
say("## Year effects (logit; neither enters a prediction)")
ye <- merge(E[model == "article model" & term == "yr1", .(year = level, article = sprintf("%+.2f (%.2f)", mean, sd))],
            E[model == "app eras" & term == "yr1", .(year = level, eras = sprintf("%+.2f (%.2f)", mean, sd))], by = "year")
lines <- c(lines, tbl(ye)); print(ye)
say("")
sl <- E[term == "fixed" & level == "st_z"]; dg <- E[term == "fixed" & level == "dgr_z"]
say(sprintf("Smart-trap signal slope: article model %.3f (%.3f), app eras %.3f (%.3f). Distance to private green: %.3f, %.3f.",
            sl[model == "article model", mean], sl[model == "article model", sd], sl[model == "app eras", mean], sl[model == "app eras", sd], dg[model == "article model", mean], dg[model == "app eras", mean]))
say("")
say("## Maps: hexagon predictions by year (eras and years out of both), app eras against the article model")
h <- merge(as.data.table(m0$citywide_pred)[, .(grid_ID, year, p0 = p)], as.data.table(m1$citywide_pred)[, .(grid_ID, year, p1 = p)], by = c("grid_ID", "year"))
kept <- function(a, b, q) { A <- a >= quantile(a, q); B <- b >= quantile(b, q); sum(A & B) / sum(A) }   # share of the article's top set still in the top set
mp <- h[, .(hexagons = .N, logit_r = round(cor(qlogis(p0), qlogis(p1)), 3), spearman = round(cor(p0, p1, method = "spearman"), 3),
            top10_kept_pct = round(100 * kept(p0, p1, 0.9)), top5_kept_pct = round(100 * kept(p0, p1, 0.95)), top2_kept_pct = round(100 * kept(p0, p1, 0.98)),
            mean_p_article = round(mean(p0), 4), mean_p_eras = round(mean(p1), 4)), by = year][order(year)]
fwrite(mp, file.path(OUT, "app_era_sensitivity_maps.csv")); lines <- c(lines, tbl(mp)); print(mp)
fld <- cor(m0$fit$summary.random$node1$mean[seq_along(m0$meta$all_ids)], m1$fit$summary.random$node1$mean[seq_along(m1$meta$all_ids)])
kx <- cor(m0$fit$summary.random$kidx$mean, m1$fit$summary.random$kidx$mean)
say("")
say(sprintf("Spatial field (BYM2), correlation of posterior means: %.4f. Neighbourhood-by-year term: %.3f.", fld, kx))
say(sprintf("Across years: Spearman %.3f-%.3f; top decile kept %d-%d%%; top 5%% kept %d-%d%%; top 2%% kept %d-%d%%.",
            min(mp$spearman), max(mp$spearman), min(mp$top10_kept_pct), max(mp$top10_kept_pct), min(mp$top5_kept_pct), max(mp$top5_kept_pct), min(mp$top2_kept_pct), max(mp$top2_kept_pct)))
writeLines(lines, file.path(OUT, "app_era_sensitivity.md"))
cat("wrote", file.path(OUT, c("app_era_sensitivity.md", "app_era_sensitivity_effects.csv", "app_era_sensitivity_maps.csv")), sep = "\n  ")
