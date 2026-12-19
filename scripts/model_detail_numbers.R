#!/usr/bin/env Rscript
# Four sets of numbers read from the pipeline's store, each beside the same number from the authors' earlier run.
#
# Produces numbers quoted in the article. The letters label the four parts in the code and in the output:
#   (c) the temperature response of the smart-trap model (ST_MODEL_MAIN; temp_grp, a second-order random walk
#       on hourly 2 m temperature): the temperature at which the posterior-mean effect peaks, and the contiguous
#       range around it where the effect on the count scale is within 10% of the peak (exp(f) >= 0.9
#       exp(f_peak), crossings interpolated between nodes);
#   (d) where the prediction cap binds. The store holds the share of posterior draws above the cap per lattice
#       point for the whole year (averaged over the year's days) and per date over all points, not per hexagon
#       for June to October. This part prints the whole-year shares for the top 1% of hexagons and the
#       citywide June-October share; scripts/clamp_share_top_hexagons.R computes the June-October shares
#       of the top hexagons;
#   (e) the count model without zero inflation (target bg_eta_cmp_nozi, one of the models in the comparison of
#       count models): the December-March mean, predicted over observed, in-sample (trap-year intercepts
#       included) and at the population level;
#   (i) the alternative with an intercept for each cell and year (grid_ri_boxplots, from MA_MODEL_GRID_RI): the
#       cell-years whose 90% interval lies entirely below or above zero.
#
# Needs: the pipeline's store (_targets). Parts (c), (d) and (i) also print the values of the authors' earlier
# run when its store is present in a folder _targets_run10, which is not part of the repository; without that
# folder they print the present run alone. It only reads: nothing is built and nothing is refit.
#
# Run from the project root:
#   Rscript scripts/model_detail_numbers.R
#
# Writes notes/model_detail_numbers.md and notes/model_detail_numbers.csv, and prints the first.
suppressMessages({library(targets); library(data.table); library(brms)})
S11 <- "_targets"; S10 <- "_targets_run10"
runs <- if (dir.exists(S10)) list(c("11", S11), c("10", S10)) else list(c("11", S11))
rows <- list(); add <- function(item, quantity, run, value) rows[[length(rows) + 1L]] <<- data.table(item = item, quantity = quantity, run = run, value = as.character(value))
md <- c(if (length(runs) > 1L) "# Item 77 (c), (d), (e), (i): run 11 beside run 10" else "# Item 77 (c), (d), (e), (i): run 11", "",
        sprintf("Generated %s by `scripts/model_detail_numbers.R` at %s; %s, read only.", format(Sys.time(), "%F %T"),
                system("git log --oneline -1 | cut -c1-60", intern = TRUE),
                if (length(runs) > 1L) sprintf("stores `%s` (run 11) and `%s` (run 10)", S11, S10) else sprintf("store `%s` (run 11); no store `%s` here, so run 10 is not printed beside it", S11, S10)), "")

## (c) temperature response of the smart-trap model -----------------------------------------------------------------
# The curve is the posterior mean of temp_grp at its nodes. Within 10% of the peak on the count scale means
# above the maximum plus log(0.9). Each end of the range is interpolated linearly between the two nodes on
# either side of the crossing, and is NA when the curve does not cross before its last node.
st_peak <- function(store) {
  st <- tar_read_raw("ST_MODEL_MAIN", store = store); s <- as.data.table(st$fit$summary.random$temp_grp)[order(ID)]
  x <- s$ID; y <- s$mean; i <- which.max(y); thr <- y[i] + log(0.9)
  below_l <- which(y[seq_len(i)] < thr); below_r <- which(y[i:length(y)] < thr)
  cr <- function(a, b) x[a] + (thr - y[a]) * (x[b] - x[a]) / (y[b] - y[a])
  lo <- if (length(below_l)) cr(max(below_l), max(below_l) + 1L) else NA_real_
  hi <- if (length(below_r)) { j <- i + below_r[1] - 1L; cr(j - 1L, j) } else NA_real_
  tt <- st$fit$.args$data$temp_2m_c; q <- if (is.null(tt)) c(NA, NA, NA, NA) else quantile(tt, c(.01, .05, .95, .99), na.rm = TRUE)
  list(peak = x[i], lo = lo, hi = hi, nodes = length(x), node_min = min(x), node_max = max(x), q = q,
       ratio_peak_to_min = exp(y[i] - min(y)), sd_at_peak = s$sd[i])
}
md <- c(md, "## (c) Smart-trap model, temperature response (temp_grp, RW2 on hourly 2 m temperature)", "",
        "| run | peak (deg C) | within 10% of the peak (deg C) | nodes (range) | training hours q01 / q05 / q95 / q99 | peak over lowest point of the curve |",
        "|---|---|---|---|---|---|")
for (r in runs) {
  p <- st_peak(r[2]); f1 <- function(v) if (is.na(v)) "beyond the last node" else sprintf("%.1f", v)
  md <- c(md, sprintf("| %s | %.1f | %s to %s | %d (%.1f to %.1f) | %s | %.1fx |", r[1], p$peak, f1(p$lo), f1(p$hi), p$nodes, p$node_min, p$node_max,
                      paste(sprintf("%.1f", p$q), collapse = " / "), p$ratio_peak_to_min))
  add("c", "temperature at the peak of the posterior-mean effect (deg C)", r[1], round(p$peak, 1))
  add("c", "lower end of the within-10%-of-peak range (deg C)", r[1], round(p$lo, 1)); add("c", "upper end of the within-10%-of-peak range (deg C)", r[1], round(p$hi, 1))
}
md <- c(md, "", "Within 10% on the count scale: exp(f(T)) >= 0.9 exp(f(peak)), i.e. f within log(0.9) = -0.105 of its maximum; the range is the contiguous one around the peak, its ends interpolated linearly between nodes.", "")

## (d) where the cap binds --------------------------------------------------------------------------------------------
# For each year: the hexagons ranked by the whole-year mean expected count of their lattice points, the top 1%
# of them, and their share of posterior draws above the cap (weighted by the number of points). The citywide
# shares by date come from the attribute clamp_by_date of the yearly surface.
clamp_top <- function(store) rbindlist(lapply(2018:2025, function(y) {
  o <- tar_read_raw(paste0("bg_year_preds_y", y), store = store); bd <- as.data.table(attr(o, "clamp_by_date")); yp <- as.data.table(o); rm(o)
  h <- yp[, .(mean_day = mean(bg_count_day_mean), share_hi = mean(share_clamped_hi), share_any = mean(share_clamped), n_pts = .N), by = grid_ID]
  k <- ceiling(0.01 * nrow(h)); top <- h[order(-mean_day)][seq_len(k)]
  bd[, m := month(date)]; jo <- bd[m %in% 6:10]
  data.table(year = y, hexagons = nrow(h), top_k = k, top_mean_per_day = weighted.mean(top$mean_day, top$n_pts),
             top_share_above_cap_year = weighted.mean(top$share_hi, top$n_pts), top_share_clamped_either_side_year = weighted.mean(top$share_any, top$n_pts),
             city_share_above_cap_year = weighted.mean(h$share_hi, h$n_pts), city_share_above_cap_junoct = weighted.mean(jo$share_clamped_hi, jo$n_points),
             city_frac_of_above_cap_in_junoct = sum(jo$share_clamped_hi * jo$n_points) / sum(bd$share_clamped_hi * bd$n_points), days = yp$n_dates[1], junoct_days = nrow(jo))
}))
md <- c(md, "## (d) Where the cap binds: top 1% of hexagons", "",
        "NOT IN THE STORE AS ASKED: the store holds the clamp share per lattice point for the whole year (the share of posterior draws above the cap, averaged over the year's days; `bg_year_preds_y*`) and per date over all lattice points (their `clamp_by_date` attribute), not per hexagon for June to October. The June-October shares asked for were therefore recomputed outside the store for run 11: notes/clamp_share_top_hexagons.md (scripts/clamp_share_top_hexagons.R). What the stores hold, for reference and for run 10: the top 1% of the 878 lattice hexagons by whole-year mean, their whole-year share of point-day draws above the cap, the citywide shares, and the share of the city's above-cap point-day draws that fall in June to October.", "")
for (r in runs) {
  ct <- clamp_top(r[2])
  md <- c(md, sprintf("Run %s:", r[1]), "", "| year | hexagons (top 1%) | top: mean per trap-day | top: share above cap, whole year | top: either side, whole year | city: above cap, whole year | city: above cap, Jun-Oct | city: share of above-cap draws in Jun-Oct |",
          "|---|---|---|---|---|---|---|---|",
          ct[, sprintf("| %d | %d (%d) | %.1f | %.1f%% | %.1f%% | %.1f%% | %.1f%% | %.0f%% |", year, hexagons, top_k, top_mean_per_day, 100 * top_share_above_cap_year,
                       100 * top_share_clamped_either_side_year, 100 * city_share_above_cap_year, 100 * city_share_above_cap_junoct, 100 * city_frac_of_above_cap_in_junoct)], "")
  for (i in seq_len(nrow(ct))) add("d", sprintf("%d top-1%% hexagons by whole-year mean: share of point-day draws above the cap, whole year (store)", ct$year[i]), r[1], round(ct$top_share_above_cap_year[i], 4))
}

## (e) the count model without zero inflation -------------------------------------------------------------------------
# The rows of the fit are matched to bg_model_data, which gives their dates and so their season (the same
# matching as in scripts/bg_zero_check.R). 1,000 draws, seed 1.
fz <- tar_read(bg_eta_cmp_nozi); bmd <- as.data.table(tar_read(bg_model_data)); sc <- attr(fz, "bg_ma_model_scalers"); fd <- as.data.table(fz$data)
bd <- copy(bmd); bd[, eff_z := (trapping_effort - sc$trapping_effort$mean) / sc$trapping_effort$sd]; bd[, eta_z := (mean_ma_mean_eta - sc$mean_ma_eta$mean) / sc$mean_ma_eta$sd]
bd[, key := paste(trap_year, females, round(eff_z, 6), round(eta_z, 6))]; fd[, key := paste(trap_year, females, round(trapping_effort_z, 6), round(mean_ma_eta_z, 6))]
bd2 <- bd[match(fd$key, bd$key)]; stopifnot(!anyNA(bd2$date))
fd[, date := as.Date(bd2$date)]; fd[, month := as.integer(format(date, "%m"))]
fd[, season := fifelse(month %in% c(12, 1, 2, 3), "Dec-Mar", fifelse(month %in% c(4, 5, 11), "Apr-May, Nov", "Jun-Oct"))]
set.seed(1); ep_pop <- colMeans(posterior_epred(fz, newdata = as.data.frame(fd), re_formula = NA, ndraws = 1000)); ep_in <- colMeans(posterior_epred(fz, ndraws = 1000)); pp <- posterior_predict(fz, ndraws = 1000)
g <- function(lab, idx) data.table(group = lab, n = length(idx), zero_obs = round(mean(fd$females[idx] == 0), 3), zero_pred = round(mean(rowMeans(pp[, idx, drop = FALSE] == 0)), 3),
                                   mean_obs = round(mean(fd$females[idx]), 3), pred_insample = round(mean(ep_in[idx]), 2), ratio_insample = round(mean(ep_in[idx]) / mean(fd$females[idx]), 1),
                                   pred_pop = round(mean(ep_pop[idx]), 2), ratio_pop = round(mean(ep_pop[idx]) / mean(fd$females[idx]), 1))
nz <- rbindlist(list(g("all", seq_len(nrow(fd))), g("Dec-Mar", which(fd$season == "Dec-Mar")), g("Apr-May, Nov", which(fd$season == "Apr-May, Nov")), g("Jun-Oct", which(fd$season == "Jun-Oct"))))
md <- c(md, "## (e) Count model without zero inflation (the ladder's nozi rung, `bg_eta_cmp_nozi`, run 11; item 67f's code, 1,000 draws, seed 1)", "",
        sprintf("Fit rows %d (all matched to bg_model_data). Run 10: Dec-Mar 25.1 in-sample, 20.9 at the population level, zero share 0.450 against 0.944.", nrow(fd)), "",
        "| group | n | zero share observed | zero share predicted | mean observed | predicted in-sample | ratio in-sample | predicted, population level | ratio, population level |",
        "|---|---|---|---|---|---|---|---|---|",
        nz[, sprintf("| %s | %d | %.3f | %.3f | %.3f | %.2f | %.1f | %.2f | %.1f |", group, n, zero_obs, zero_pred, mean_obs, pred_insample, ratio_insample, pred_pop, ratio_pop)], "")
add("e", "nozi: Dec-Mar mean predicted over observed, in-sample", "11", nz[group == "Dec-Mar", ratio_insample]); add("e", "nozi: Dec-Mar mean predicted over observed, in-sample", "10", 25.1)
add("e", "nozi: Dec-Mar mean predicted over observed, population level", "11", nz[group == "Dec-Mar", ratio_pop]); add("e", "nozi: Dec-Mar mean predicted over observed, population level", "10", 20.9)
add("e", "nozi: Dec-Mar zero share predicted (observed 0.944)", "11", nz[group == "Dec-Mar", zero_pred]); add("e", "nozi: Dec-Mar zero share predicted (observed 0.944)", "10", 0.450)
rm(fz, pp, ep_in, ep_pop); invisible(gc())

## (i) yearly cell intercepts with a 90% interval entirely on one side of zero ----------------------------------------
gri <- function(store) { m <- tar_read_raw("MA_MODEL_GRID_RI", store = store); r <- ranef(m, probs = c(0.05, 0.95))$`grid_ID:year`[, , "Intercept"]; rm(m); invisible(gc())
  d <- as.data.table(r, keep.rownames = "grid_year"); d[, year := as.integer(substr(grid_year, nchar(grid_year) - 3L, nchar(grid_year)))]; d }
md <- c(md, "## (i) The cell-by-year specification (grid_ri_boxplots, MA_MODEL_GRID_RI): cell-years with the 90% interval entirely below / above zero", "")
for (r in runs) {
  d <- gri(r[2]); tb <- d[, .(cell_years = .N, below = sum(Q95 < 0), above = sum(Q5 > 0)), by = year][order(year)]
  bel <- d[Q95 < 0][order(Estimate)]
  ab <- d[Q5 > 0, .(years = .N), by = .(cell = substr(grid_year, 1L, nchar(grid_year) - 5L))]
  md <- c(md, sprintf("Run %s: %d cell-years; below zero %d, above zero %d in all.", r[1], nrow(d), sum(tb$below), sum(tb$above)),
          sprintf("The %d cell-years above zero lie in %d cells, %d of them in a single year.", sum(tb$above), nrow(ab), sum(ab$years == 1L)), "",
          "| year | cell-years | entirely below zero | entirely above zero |", "|---|---|---|---|", tb[, sprintf("| %d | %d | %d | %d |", year, cell_years, below, above)], "",
          if (nrow(bel)) paste0("Below zero: ", paste(bel[, sprintf("%d at %.2f (90%% %.2f to %.2f)", year, Estimate, Q5, Q95)], collapse = "; "), ".") else "None below zero.", "")
  for (i in seq_len(nrow(tb))) { add("i", sprintf("%d cell-years entirely below zero", tb$year[i]), r[1], tb$below[i]); add("i", sprintf("%d cell-years entirely above zero", tb$year[i]), r[1], tb$above[i]) }
}

writeLines(md, "notes/model_detail_numbers.md"); fwrite(rbindlist(rows), "notes/model_detail_numbers.csv"); cat(md, sep = "\n"); cat("wrote notes/model_detail_numbers.md and .csv\n")
