# ============================================================================
# Leave-future-out cross-validation: the models are refit on the past only and
# scored on what follows.
# ----------------------------------------------------------------------------
#   log_mean_exp(), score_bernoulli_epred_elpd(), auc_rank()   scoring helpers
#   make_ma_inla_lfo_cv()    the Mosquito Alert model, by held-out year
#   make_bg_lfo_cv_skill()   the whole chain (smart-trap, Mosquito Alert and BG
#                            trap models), scored against the BG trap counts
#                            of a held-out year by lead time
# and the figures drawn from the two.
# ============================================================================

log_mean_exp <- function(x) {
  # log(mean(exp(x))) of a numeric vector, computed without overflow
  m <- max(x)
  m + log(mean(exp(x - m)))
}

score_bernoulli_epred_elpd <- function(epred, y) {
  # epred: draws x N matrix of probabilities
  # y: length N, 0/1
  # Returns, for each observation, the log of its likelihood averaged over the draws (its
  # contribution to the expected log predictive density).
  stopifnot(is.matrix(epred))
  stopifnot(length(y) == ncol(epred))

  y <- as.integer(y)
  stopifnot(all(y %in% c(0L, 1L)))

  out <- numeric(length(y))
  for (i in seq_along(y)) {
    p <- epred[, i]
    # avoid log(0)
    p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
    lp <- if (y[[i]] == 1L) log(p) else log1p(-p)
    out[[i]] <- log_mean_exp(lp)
  }

  out
}

# ---------------------------------------------------------------------------
# Leave-future-out cross-validation of the Mosquito Alert model, by year.
# For each held-out year t the model is refit on the records of the years
# before t, with its year grid extended to t (forecast_to = t), so that the
# neighbourhood-by-year term has nodes for a year the model has not seen.
# Presence is then predicted at the records of year t and scored. The question
# is whether the model, knowing only the past, predicts the next year's
# presences.
# ---------------------------------------------------------------------------

#' Rank-based (Mann-Whitney) AUC, computed without a package dependency.
#' Equivalent to pROC::auc(y, p, direction = "<"): cases (y == 1) are expected
#' to have the higher scores. Average ranks are used, so ties contribute 0.5
#' (the standard convention for ties). Returns NA if either class is empty.
auc_rank <- function(y, p) {
  y <- as.integer(y)
  ok <- !is.na(y) & !is.na(p)
  y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Leave-future-out cross-validation of the Mosquito Alert model.
#' @param D Modelling data (target `D_mod_df_M10_sts_hourly_predictive_full`):
#'   presence, year, grid_ID, BARRI, code_2018, st_hr_total_pp,
#'   dist_nearest_private_green.
#' @param car_grid,W_barri,prediction_points Spatial inputs of the model.
#' @param holdout_years Years to predict one at a time, each from a model fit on
#'   the years before it. A year with fewer than two earlier years, or fewer
#'   than 20 records to score, is left out.
#' @param ndraws Posterior draws used for the predictions.
#' @param st_model,era5_bcn_hourly,tp_ref,persist_st_level When a smart-trap
#'   model and the weather record are given, the smart-trap signal of the
#'   held-out year is recomputed with `level_year = t - 1` (see the comment in
#'   the body).
#' @param seed Seed of the posterior draws (inla_ma_epred()).
#' @return data.frame, one row per held-out year: the ELPD per observation, the
#'   AUC and the Brier score of the model, and the ELPD and Brier score of a
#'   baseline that predicts the training prevalence everywhere.
make_ma_inla_lfo_cv <- function(D, car_grid, W_barri, prediction_points,
                                holdout_years = c(2021, 2022, 2023, 2024),
                                ndraws = 500, st_model = NULL, era5_bcn_hourly = NULL,
                                tp_ref = NULL, persist_st_level = TRUE, seed = 1L) {
  D <- as.data.frame(D)
  D$year_int <- as.integer(as.character(D$year))
  rows <- lapply(holdout_years, function(t) {
    train <- D[D$year_int < t, , drop = FALSE]
    test  <- D[D$year_int == t, , drop = FALSE]
    test <- test[!is.na(test$st_hr_total_pp) & !is.na(test$presence) & !is.na(test$code_2018), ]
    if (nrow(test) < 20 || length(unique(train$year_int)) < 2) return(NULL)

    fit_t <- make_ma_model_inla(train, car_grid, W_barri, prediction_points,
                                forecast_to = t, config = TRUE)
    nd <- data.frame(
      grid_ID = as.character(test$grid_ID), BARRI = as.character(test$BARRI),
      code_2018 = as.character(test$code_2018), year = t,
      dist_nearest_private_green = test$dist_nearest_private_green,
      st_hr_total_pp = test$st_hr_total_pp)
    if (isTRUE(persist_st_level) && !is.null(st_model) && !is.null(era5_bcn_hourly)) {
      # The signal of the held-out year is recomputed with `level_year = t - 1`. For a
      # smart-trap model object with a citywide year level, this holds the level at the year
      # before: the level of year t is information that no forecast made before that year
      # had. The model of the article has no such level, and the argument is then ignored.
      sig <- st_citywide_daily_signal(st_model, era5_bcn_hourly, tp_ref,
                                      start_date = sprintf("%d-01-01", t), end_date = sprintf("%d-12-31", t),
                                      level_year = t - 1L)
      hon <- sig$st_hr_total_pp[match(as.Date(test$date), sig$date)]
      nd$st_hr_total_pp <- ifelse(is.na(hon), nd$st_hr_total_pp, hon)
    }
    ep <- inla_ma_epred(fit_t, nd, ndraws = ndraws, seed = seed)   # ndraws x n_test of P(presence)
    y <- as.integer(test$presence)
    p_mean <- colMeans(ep)

    elpd_i <- score_bernoulli_epred_elpd(ep, y)
    p0 <- mean(as.integer(train$presence), na.rm = TRUE)
    p0 <- min(max(p0, 1e-6), 1 - 1e-6)
    elpd0 <- ifelse(y == 1L, log(p0), log1p(-p0))
    auc <- auc_rank(y, p_mean)
    data.frame(holdout_year = t, n_test = length(y), n_train = nrow(train),
               prevalence = mean(y),
               elpd_per_obs = mean(elpd_i),
               elpd_per_obs_baseline = mean(elpd0),
               elpd_gain = mean(elpd_i) - mean(elpd0),
               auc = auc,
               brier = mean((p_mean - y)^2),
               brier_baseline = mean((p0 - y)^2))
  })
  do.call(rbind, rows)
}

#' Plot the leave-future-out results of the Mosquito Alert model (AUC and ELPD gain by held-out year).
#' Saves a PNG to `path_to_article_plots`; returns the path.
make_ma_inla_lfo_cv_plot <- function(lfo_cv, path_to_article_plots,
                                     file = "ma_inla_lfo_cv.png") {
  d <- as.data.frame(lfo_cv)
  p_auc <- ggplot2::ggplot(d, ggplot2::aes(x = factor(holdout_year), y = auc, group = 1)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = 2, color = "grey50") +
    ggplot2::geom_line(color = "#2c7fb8") + ggplot2::geom_point(size = 2.5, color = "#2c7fb8") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", auc)), vjust = -0.9, size = 3) +
    ggplot2::ylim(0.4, 1) + ggplot2::theme_bw() +
    ggplot2::labs(x = "Forecast (held-out) year", y = "AUC")
  p_elpd <- ggplot2::ggplot(d, ggplot2::aes(x = factor(holdout_year))) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
    ggplot2::geom_col(ggplot2::aes(y = elpd_gain), fill = "#41ab5d", width = 0.6) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Forecast (held-out) year",
                  y = "ELPD gain per obs vs prevalence baseline")
  pg <- cowplot::plot_grid(p_auc, p_elpd, ncol = 1, rel_heights = c(1, 0.9))
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, pg, width = 8, height = 8, dpi = 150)
  this_path
}

# ---------------------------------------------------------------------------
# Leave-future-out forecast skill of the whole chain (smart-trap model ->
# Mosquito Alert model -> BG trap model), scored on the BG trap counts.
#
# For a single test year Y:
#   * the BG trap model is fit only on real trap counts from years < Y;
#   * the smart-trap hourly model is fit on years < Y and predicts the citywide
#     Aedes activity signal of year Y from the weather that occurred
#     (a perfect-weather-forecast bound); this signal is used at every lead;
#   * the Mosquito Alert model is refit at every forecast origin t0 on the data
#     up to t0 (so it never sees the future);
#   * at lead 0 (nowcast) the 7-day Mosquito Alert total is the observed one; at
#     leads 1-6 the total of the origin is carried forward.
# Predictions are scored against the real BG trap counts at lead 0 (nowcast)
# through lead `max(leads)` days ahead.
#
# The function takes its inputs as arguments and returns the scored predictions
# and the skill summary by lead.
#
# @return list(scored = data.table, by_lead = data.table); both carry a `year`
#   column so several years can be row-bound for a multi-year figure/table.
make_bg_lfo_cv_skill <- function(year,
                                 st_cadence = NULL,   # per-device pulse cadence; NULL = threshold rule
                                 eta_clamp_prob = NULL,   # prediction clamp on the Mosquito Alert eta; NULL = none
                                 D,
                                 car_grid,
                                 W_barri,
                                 prediction_points,
                                 sts_hourly_era5_model_data,          # the per-device trap-hour table the main smart-trap model is fitted on
                                 bg_wrangled,
                                 sts_hourly_citywide_daily_preds_predictive,
                                 MA_daily_total,
                                 st_hourly_grid = NULL,               # the observed city-wide hourly grid (trap-equivalents effort); the fold-year signal is predicted on it
                                 era5_bcn_hourly = NULL,              # for the fold model's humidity terms (as in the main model)
                                 leads = 0:6,
                                 workers = 6,
                                 ndraws_ma = 250,
                                 ndraws_bg = 400,
                                 bg_iter = 1500) {
  stopifnot(requireNamespace("data.table", quietly = TRUE))
  stopifnot(requireNamespace("future", quietly = TRUE))
  Y <- as.integer(year)
  `%dt%` <- data.table::`:=`
  logd <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

  ## ---- inputs ----
  D <- data.table::as.data.table(D); D[, date := as.Date(date)]
  cg <- car_grid; Wb <- W_barri; pp100 <- prediction_points
  sth <- data.table::as.data.table(sts_hourly_era5_model_data)
  dl <- intersect(c("date_local", "date_hour_local", "date"), names(sth))[1]
  sth[, .d := as.Date(get(dl))]
  bg <- bg_wrangled; if (inherits(bg, "sf")) bg <- sf::st_drop_geometry(bg)
  data.table::setDT(bg); bg[, date := as.Date(date)]
  stp <- data.table::as.data.table(sts_hourly_citywide_daily_preds_predictive)
  st_covs <- data.table::as.data.table(extract_st_citywide_daily_covs(stp))
  mad <- data.table::as.data.table(MA_daily_total); mad[, date := as.Date(date)]
  ma7 <- mad[, .(MA_total = sum(MA_total, na.rm = TRUE)), by = date][order(date)]
  fgd <- data.table::data.table(date = seq(min(ma7$date), max(ma7$date), by = "day"))
  ma7 <- ma7[fgd, on = "date"]
  ma7[is.na(MA_total), MA_total := 0]
  ma7[, MA_total_7d := RcppRoll::roll_sum(MA_total, 7, fill = 0, align = "right")]
  ma7_lk <- function(d) { v <- ma7[date == d, MA_total_7d]; if (length(v)) v else 0 }

  compute_eta_at_traps <- function(ma_fit, rows, st_value_by_date, ndraws = 250) {
    nd <- data.table::copy(rows)
    nd[, grid_ID := as.character(grid_ID)][, BARRI := as.character(BARRI)][, code_2018 := as.character(code_2018)]
    nd[, year := data.table::year(date)]
    nd[, st_hr_total_pp := st_value_by_date[as.character(date)]]
    nd[is.na(st_hr_total_pp), st_hr_total_pp := stats::median(st_value_by_date, na.rm = TRUE)]
    ep <- inla_ma_epred(ma_fit, nd, ndraws = ndraws)
    eta <- stats::qlogis(pmin(pmax(ep, 1e-6), 1 - 1e-6))
    nd[, mean_ma_mean_prob := colMeans(ep)][, mean_ma_mean_prob_sd := apply(ep, 2, stats::sd)]
    nd[, mean_ma_mean_eta := colMeans(eta)][, mean_ma_mean_eta_sd := apply(eta, 2, stats::sd)]
    nd[, trapping_effort := pmax(as.numeric(trapping_effort), 1)]
    nd[, mean_ma_expected := pmax(mean_ma_mean_prob * trapping_effort, 0)]
    nd[, mean_ma_expected_sd := pmax(mean_ma_mean_prob_sd * trapping_effort, 1e-6)]
    nd[, trap_year := paste0(trap_name, data.table::year(date))]
    nd
  }

  ## ---- Phase 1: models fit on the years before Y ----
  logd("year %d Phase 1: fitting <=%d models (bg_wrangled + quad_raw effort)", Y, Y - 1)
  # Smart-trap fit and daily predictions for the fold (R/lfo_st_helpers.R): they
  # handle folds with a single year (the year RW1 is dropped) and subsets with
  # missing weeks (week-of-year nodes are mapped by ID). They are separate from
  # the functions of the main smart-trap model, so the main targets do not depend
  # on them.
  # The fold's smart-trap model is fitted the way the main model is: on the per-device
  # trap-hours before the fold year, under the per-device pulse rule, with the humidity terms.
  # The per-device series is needed here: under the cadence rule the synthetic device of the citywide
  # aggregate series has no cadence.
  st_y1 <- .st_fit_lfo(sth[data.table::year(.d) < Y], era5_hourly = era5_bcn_hourly, cadence = st_cadence)
  # The fold-year citywide daily signal is predicted on the city-wide grid at the trap-equivalents
  # reference effort, as the main signal is: predicting on the per-device rows would make the
  # signal depend on how many devices happened to be operating (the composition bias the grid removes).
  grid_Y <- if (!is.null(st_hourly_grid)) {
    g <- data.table::as.data.table(st_hourly_grid)
    gl <- intersect(c("date_local", "date_hour_local", "date"), names(g))[1]
    g[data.table::year(as.Date(get(gl))) == Y]
  } else { warning("make_bg_lfo_cv_skill(): no st_hourly_grid; the fold-year signal is predicted on the per-device rows", call. = FALSE); sth[data.table::year(.d) == Y] }
  stppY <- data.table::as.data.table(.st_daily_preds_lfo(st_y1, grid_Y, ndraws = 100))
  tcol <- intersect(c("st_daily_total_pp", "st_daily_total"), names(stppY))[1]
  stppY <- stppY[, .(date = as.Date(date), st_hr_total_pp = get(tcol))]
  ma_y1 <- make_ma_model_inla(D[data.table::year(date) < Y], cg, Wb, pp100, forecast_to = Y - 1)
  st_lk <- stats::setNames(st_covs$st_hr_total_pp, as.character(st_covs$date))
  bgtr <- bg[pseudo == FALSE & data.table::year(date) < Y,
             .(trap_name, date, females, trapping_effort, grid_ID, BARRI, code_2018, dist_nearest_private_green)]
  bgtr <- compute_eta_at_traps(ma_y1, bgtr, st_lk, ndraws = ndraws_ma)
  bgtr[, MA_total_7d := sapply(date, ma7_lk)]; bgtr[, pseudo := FALSE]
  # the zero-inflation part's covariate: the citywide signal averaged over the deployment (as in the main model)
  bgtr[, st_hr_total_pp_deploy := bg_deployment_mean_signal(date, trapping_effort, st_covs)]
  bg_fit <- make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    bgtr, nchains = 4, threads_per_chain = 2, iter = bg_iter, use_me = TRUE, effort_term = "quad_raw",
    include_ma7 = FALSE, shape_eta = FALSE, zi_signal = TRUE)
  bg_fit <- set_bg_eta_clamp(bg_fit, eta_clamp_prob)   # same clamp as BG_MODEL_MAIN
  # the test rows carry the leave-future-out signal themselves (st_hr_total_pp, set by compute_eta_at_traps)
  stppY_lk <- stats::setNames(stppY$st_hr_total_pp, as.character(stppY$date))
  stobs_lk <- stats::setNames(st_covs$st_hr_total_pp, as.character(st_covs$date))

  ## ---- Phase 2: predict + score at real year-Y traps ----
  test <- bg[pseudo == FALSE & data.table::year(date) == Y,
             .(trap_name, date, females, trapping_effort, grid_ID, BARRI, code_2018, dist_nearest_private_green)]
  if (!nrow(test)) {
    logd("year %d: no real BG observations; skipping", Y)
    return(list(scored = data.table::data.table(), by_lead = data.table::data.table()))
  }
  logd("year %d test: %d real obs, %d traps, dates %s..%s", Y, nrow(test), data.table::uniqueN(test$trap_name),
       as.character(min(test$date)), as.character(max(test$date)))
  origins <- sort(unique(as.Date(unlist(lapply(leads, function(L) test$date - L)))))
  logd("year %d origins to refit MA: %d", Y, length(origins))

  nw <- min(workers, length(origins))
  old_plan <- future::plan(future::multisession, workers = nw)
  on.exit(future::plan(old_plan), add = TRUE)
  ochunks <- split(origins, (seq_along(origins) - 1) %% nw)
  fs <- lapply(ochunks, function(ods) future::future({
    suppressMessages({
      library(data.table); library(brms); library(INLA); library(Matrix)
      library(dplyr); library(lubridate); library(sf)
    })
    data.table::setDTthreads(1L)
    invisible(lapply(list.files("R", "\\.R$", full.names = TRUE), source))
    data.table::rbindlist(lapply(ods, function(t0) {
      ma_t <- make_ma_model_inla(D[date <= t0], cg, Wb, pp100, forecast_to = Y)
      data.table::rbindlist(lapply(leads, function(L) {
        d <- t0 + L; obs_d <- test[date == d]; if (!nrow(obs_d)) return(NULL)
        # The same leave-future-out smart-trap signal at every lead. The signal of
        # the main model carries year Y's fitted level; using it at lead 0 only
        # would make the difference between lead 0 and the later leads a change of
        # covariate rather than a loss of skill.
        st_lk <- stppY_lk
        m7d   <- if (L == 0) ma7_lk(d) else ma7_lk(t0)
        nd <- compute_eta_at_traps(ma_t, obs_d, st_lk, ndraws = ndraws_ma); nd[, MA_total_7d := m7d]
        nd <- prepare_newdata_for_bg_model(bg_fit, nd)
        pp <- brms::posterior_predict(bg_fit, newdata = bg_clamp_newdata(bg_fit, nd), re_formula = NA, allow_new_levels = TRUE, ndraws = ndraws_bg)
        ce <- bg_epred_latent_eta(bg_fit, nd, ndraws = ndraws_bg, re_formula = NA, allow_new_levels = TRUE, prepared = TRUE)
        y  <- obs_d$females
        crps <- sapply(seq_len(ncol(pp)), function(j) { x <- pp[, j]; mean(abs(x - y[j])) - 0.5 * mean(abs(x - sample(x))) })
        data.table::data.table(trap_name = obs_d$trap_name, date = d, origin = t0, lead = L, females = y,
                   pred_mean = colMeans(ce), q05 = apply(pp, 2, stats::quantile, .05),
                   q95 = apply(pp, 2, stats::quantile, .95), crps = crps)
      }))
    }))
  }, seed = TRUE, globals = list(ods = ods, D = D, cg = cg, Wb = Wb, pp100 = pp100, test = test,
     leads = leads, Y = Y, ndraws_ma = ndraws_ma, ndraws_bg = ndraws_bg, bg_fit = bg_fit,
     stobs_lk = stobs_lk, stppY_lk = stppY_lk, ma7 = ma7, ma7_lk = ma7_lk,
     compute_eta_at_traps = compute_eta_at_traps)))
  res <- data.table::rbindlist(lapply(seq_along(fs), function(i) {
    r <- tryCatch(future::value(fs[[i]]), error = function(e) { logd("year %d worker %d ERR: %s", Y, i, conditionMessage(e)); NULL })
    logd("year %d worker %d done (%s rows)", Y, i, if (is.null(r)) 0 else nrow(r)); r
  }))
  res[, year := Y]
  logd("year %d scored rows: %d", Y, nrow(res))

  ## ---- aggregate skill by lead ----
  res[, cover := females >= q05 & females <= q95]
  agg <- res[, .(n = .N,
                 rmse = sqrt(mean((pred_mean - females)^2)),
                 mae = mean(abs(pred_mean - females)),
                 crps = mean(crps),
                 coverage90 = mean(cover),
                 cor = suppressWarnings(stats::cor(pred_mean, females)),
                 spearman = suppressWarnings(stats::cor(pred_mean, females, method = "spearman"))),
             by = lead][order(lead)]
  agg[, year := Y]
  list(scored = res, by_lead = agg)
}

#' Combine the leave-future-out skill results of several test years into one table by lead.
#' @param ... `make_bg_lfo_cv_skill()` outputs (lists with $by_lead, $scored).
#' @return list(by_lead = data.table, scored = data.table) row-bound over years.
combine_bg_lfo_cv_skill <- function(...) {
  parts <- list(...)
  by_lead <- data.table::rbindlist(lapply(parts, `[[`, "by_lead"), fill = TRUE)
  scored  <- data.table::rbindlist(lapply(parts, `[[`, "scored"),  fill = TRUE)
  list(by_lead = by_lead[order(year, lead)], scored = scored)
}

#' Figure of the BG trap forecast skill by lead, one line per test year.
#' Plots RMSE, CRPS, rank correlation (Spearman) and 90% interval coverage
#' against forecast lead (0 = nowcast ... 6 days ahead), one line per test year.
#' Saves a PNG to `path_to_article_plots`; returns the path.
make_bg_lfo_cv_skill_plot <- function(bg_lfo_cv_skill, path_to_article_plots,
                                      file = "bg_lfo_cv_skill_by_lead.png") {
  bl <- data.table::as.data.table(bg_lfo_cv_skill$by_lead)
  bl[, Year := factor(year)]
  long <- data.table::rbindlist(list(
    bl[, .(Year, lead, metric = "CRPS",                  value = crps)],
    bl[, .(Year, lead, metric = "RMSE",                  value = rmse)],
    bl[, .(Year, lead, metric = "Rank correlation (Spearman)", value = spearman)],
    bl[, .(Year, lead, metric = "90% interval coverage", value = coverage90)]
  ))
  long[, metric := factor(metric, levels = c("Rank correlation (Spearman)", "CRPS",
                                             "RMSE", "90% interval coverage"))]
  cov_ref <- data.frame(metric = factor("90% interval coverage",
                                        levels = levels(long$metric)), yint = 0.90)
  p <- ggplot2::ggplot(long, ggplot2::aes(x = lead, y = value, colour = Year, group = Year)) +
    ggplot2::geom_hline(data = cov_ref, ggplot2::aes(yintercept = yint),
                        linetype = 2, colour = "grey55") +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::scale_x_continuous(breaks = 0:6) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(x = "Forecast lead (days ahead; 0 = nowcast)", y = NULL, colour = "Test year")
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 10, height = 7.5, dpi = 150)
  this_path
}
