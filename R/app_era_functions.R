# ============================================================================
# Mosquito Alert app eras: dated blocks in which the app recorded reports and background positions the same way.
#
# Used only by the article's robustness check (scripts/app_era_sensitivity.R). The article's model has no
# era term: its exchangeable citywide year effect, a nuisance term in no prediction, takes up whatever shifts a whole
# season's reports per unit of estimated effort, from participation and from the app alike. The
# check refits that model with era intercepts by the rules below, on the same inputs, and compares the two.
#
# Source: the release history of the Mosquito Alert app.
# Each era starts on the first day on which the new release supplied most of that day's reports on the
# platform concerned (both platforms where a release reached both). The fine set has six eras; the coarse set merges
# E2, E3 and E4 (E2 is five winter months in which iOS, then about a tenth of the reports, was still on the native app,
# and nothing was found to change at the start of E4).
#
# Why eras could matter: the presence model's pseudoabsences are allocated to years and to days in proportion to the
# published sampling effort, which is built from background positions ("fixes") and report locations. What a fix
# means changed at each major release (five random fixes a day on Android under the native app; fixes only while the
# app is open from the 2020 app; opt-in random fixes and about a quarter as many from 4.1.0; recovering from 4.3.0),
# so the number of pseudoabsences per report can step at these dates for reasons unrelated to mosquitoes ("algorithm
# dynamics", Lazer et al. 2014, Science 343:1203). A year effect absorbs such a step only when it falls between
# seasons; 4.1.0 (late June 2025) fell within one.
#
# Eras are assigned by date: the report extract the pipeline reads carries no app version or platform, and fixes,
# hence sampling effort and pseudoabsences, can only be dated.
#
# The rules:
# 1. Which releases start an era: those that change how the app records background positions or report locations,
#    the two inputs of the published sampling effort and so of the pseudoabsences (2020 app, 4.1.0, 4.3.0 so far).
#    Releases that change only report forms, translations or stability start none (2.2.0, 4.1.1-4.1.3, 4.3.1,
#    4.4.0). One date per release for both platforms: the first day on which it supplied most of that day's
#    reports (the coarse set; the iOS lag of 2020-21 falls in a winter with no presences).
# 2. When an era gets its own intercept: once it holds at least 25 presences among the modelling rows
#    (era_min_presences = 25); until then it shares the intercept of the era before it.
# 3. Form: fixed effects (vague fixed prior), summing to zero weighted by rows, in the fit only.
# A later release of kind 1 is added as a row of app_era_table().
# ============================================================================

#' The app eras (fine and coarse), with the first day of each.
#' @return data.table(era, era_coarse, start); `start` is the first day of the era (E1 runs from before 2018).
app_era_table <- function() {
  data.table::data.table(
    era        = c("E1_native", "E2_new_android", "E3_new_both", "E4_v33", "E5_v34", "E6_v43"),
    era_coarse = c("native", "app2020", "app2020", "app2020", "v34", "v43"),
    start      = as.Date(c("2018-01-01", "2020-09-28", "2021-03-10", "2024-04-03", "2025-06-27", "2026-05-28")))
}

#' The era of each date.
#' @param date Dates (anything as.Date() accepts). Dates before the first era start fall in the first era.
#' @param level "coarse" (native, app2020, v34, v43) or "fine" (E1 to E6).
#' @return A factor with the era levels in time order (all levels kept, used or not).
assign_app_era <- function(date, level = c("coarse", "fine")) {
  level <- match.arg(level); tab <- app_era_table()
  i <- findInterval(as.numeric(as.Date(date)), as.numeric(tab$start)); i[!is.na(i) & i < 1L] <- 1L
  lab <- if (identical(level, "fine")) tab$era else tab$era_coarse
  factor(lab[i], levels = unique(lab))
}

#' Era index of the presence model's rows, with the minimum-data rule.
#' @param date,presence Dates and presence flags (TRUE/1 = presence) of the modelling rows.
#' @param level "coarse" or "fine" (assign_app_era()).
#' @param min_presences An era with fewer presences shares the intercept of the era before it (the first era, that
#'   of the era after it); repeated until every remaining era holds at least that many, or one era is left.
#' @return list(idx = integer index per row, levels = the eras kept, in time order, merged = "X into Y" strings).
ma_era_index <- function(date, presence, level = c("coarse", "fine"), min_presences = 25L) {
  level <- match.arg(level); y <- as.numeric(presence)
  f <- assign_app_era(date, level = level); lev <- levels(droplevels(f)); lab <- as.character(f); merged <- character(0)
  npres <- function() vapply(lev, function(l) sum(y[lab == l]), numeric(1))
  while (length(lev) > 1L && any(npres() < min_presences)) {
    i <- which(npres() < min_presences)[1]; j <- if (i > 1L) i - 1L else 2L
    merged <- c(merged, sprintf("%s into %s", lev[i], lev[j])); lab[lab == lev[i]] <- lev[j]; lev <- lev[-i]
  }
  list(idx = match(lab, lev), levels = lev, merged = merged)
}

#' The presence model of make_ma_model_inla() (the article's model) with app-era intercepts added.
#'
#' A copy of make_ma_model_inla() plus the era term, kept separate so that no target and nothing in
#' the store depends on it; it is used only by scripts/app_era_sensitivity.R (the article's robustness check).
#' With era_term = "none" it fits exactly the article's model (the script checks that the two give the same WAIC).
#'
#' Fit the INLA MA model and the full-city predictive surface (all years + forecast).
#'
#' Presence/pseudoabsence Bernoulli model on the 400 m grid:
#' BYM2 spatial field + a citywide year effect + a Type-IV space-time interaction over
#' neighbourhoods, with the city-wide smart-trap signal and distance to private
#' green as the two fixed effects, and a land-cover random intercept.
#'
#' The citywide year effect is a nuisance term. Pseudoabsences are
#' allocated to years in proportion to estimated sampling effort, so this term is the year's
#' reports per unit of estimated effort, which is not a measure of how large a season was (one
#' month of outreach, June 2023, carries ten times the effort of any other June; tracked
#' participation has fallen since 2020 while reports have not). The term stays in the fit, as an
#' exchangeable intercept (`year_term = "iid"`), because without it the yearly level leaks into the
#' neighbourhood-by-year interaction through the data-rich neighbourhoods (its spread rises from
#' 0.50 to 0.87 and its estimates follow the observation counts). It is left out of every
#' prediction (`year_in_prediction = FALSE`): the prediction rows of this fit, inla_ma_epred(),
#' predict_ma_inla_surface(), and therefore the predictor handed to the count model. The
#' neighbourhood-by-year interaction, which sums to zero across neighbourhoods within a year and
#' so carries no citywide level, stays in predictions. `year_term = "rw1", year_in_prediction =
#' TRUE` gives the alternative specification: a random-walk year effect that enters the predictions.
#'
#' There is no effort offset and no effort covariate: reporting effort enters
#' this model only through where the pseudoabsences were placed
#' (see make_ma_model_data()). That is worth remembering before reading any
#' statement about effort correction.
#'
#' @param D_mod_df_M10_sts_hourly_predictive Modelling rows: presence, year,
#'   grid_ID, BARRI, code_2018, st_hr_total_pp, dist_nearest_private_green.
#' @param car_grid,W_barri Grid geometry and the neighbourhood adjacency.
#' @param prepared_prediction_points Lattice for the predictive surface.
#' @param forecast_to Extend the year grid (the Type-IV structure and the year effect's nodes) to
#'   this year, so the model can predict a season it has not seen. Defaults to the last observed
#'   year, i.e. no forecast.
#' @param year_term "iid" (default) or "rw1": the prior of the citywide
#'   year effect.
#' @param year_in_prediction Whether predictions include the citywide year effect (FALSE in the article's
#'   model; stored in `meta` and read by the prediction functions).
#'   `year_term = "none"` drops the year effect from the fit (for comparisons only).
#' @param era_term "coarse" (default), "none" (exactly the article's model, make_ma_model_inla()) or "fine": an intercept for each app era
#'   (assign_app_era(), R/app_era_functions.R), assigned by the date of each row, presences and
#'   pseudoabsences alike. A nuisance term like the citywide year effect: kept in the fit and left out of
#'   every prediction (the fit's prediction rows carry no era index, and the prediction functions sum
#'   named components only, none of which is the era term). The era effects sum to zero weighted by
#'   their rows, so predictions stay at the level of the record as a whole.
#' @param year_prior "pc" (default; the article's model) or "fixed": with `year_term = "iid"`, the year
#'   effects get the same vague fixed prior as `era_prior = "fixed"`. With both fixed, the era contrasts
#'   rest only on the years that straddle an era boundary (a within-year step at the release date), and
#'   the year effects are year levels net of those steps (not used for the article).
#' @param era_min_presences An era is given its own intercept only once it holds at least this many
#'   presences among the modelling rows (default 25, about one season month of Barcelona's validated
#'   reports); a shorter era shares the intercept of the era before it (the first era, that of the era
#'   after it). The rule protects an as-issued fit from a release that has only just come into use: given
#'   its own fixed intercept at once, such an era's intercept rests on a handful of presences and is
#'   estimated far from zero with a very wide interval.
#' @param era_prior "fixed" (default): sum-to-zero era intercepts with a vague fixed prior (sd 30), i.e.
#'   fixed effects, because four to six levels say little about a variance between eras; "pc": an
#'   exchangeable intercept with the PC prior of the other terms (a sensitivity check; it held 4.1.0's
#'   step at +1.35 with 40 presences, against +2.3 under fixed effects).
#' @param config Keep the INLA configuration needed by inla.posterior.sample().
#' @param lc_constr Constrain the land-cover random intercepts to sum to zero.
#'   With an intercept, an unconstrained BYM2 level and an unconstrained
#'   land-cover term, the overall level is shared between three places and
#'   "class X is credibly positive" has no fixed baseline. TRUE makes each class
#'   a deviation from the average class. Set FALSE for the unconstrained form.
make_ma_model_inla_eras <- function(D_mod_df_M10_sts_hourly_predictive, car_grid, W_barri,
                               prepared_prediction_points, forecast_to = NULL,
                               config = TRUE, lc_constr = TRUE,
                               year_term = c("iid", "rw1", "none"), year_in_prediction = FALSE,
                               era_term = c("coarse", "none", "fine"), era_prior = c("fixed", "pc"),
                               year_prior = c("pc", "fixed"), era_min_presences = 25L) {
  year_term <- match.arg(year_term); year_in_prediction <- isTRUE(year_in_prediction) && !identical(year_term, "none")
  era_term <- match.arg(era_term); era_prior <- match.arg(era_prior); year_prior <- match.arg(year_prior)
  graphs <- make_ma_inla_graphs(car_grid, W_barri)
  all_ids <- graphs$all_ids; barri_ids <- graphs$barri_ids; S <- length(barri_ids)

  d0 <- D_mod_df_M10_sts_hourly_predictive |>
    dplyr::mutate(grid_ID = as.character(grid_ID)) |>
    dplyr::filter(grid_ID %in% all_ids, !is.na(code_2018)) |>
    dplyr::mutate(y = as.integer(presence), node = match(grid_ID, all_ids),
                  barri = match(as.character(BARRI), barri_ids),
                  code_2018 = as.character(code_2018))
  d0 <- d0[!is.na(d0$barri) & !is.na(d0$st_hr_total_pp), ]
  st_mu <- mean(d0$st_hr_total_pp); st_sd <- stats::sd(d0$st_hr_total_pp)
  dgr_mu <- mean(d0$dist_nearest_private_green); dgr_sd <- stats::sd(d0$dist_nearest_private_green)
  d0$st_z <- (d0$st_hr_total_pp - st_mu) / st_sd
  d0$dgr_z <- (d0$dist_nearest_private_green - dgr_mu) / dgr_sd

  ylab <- sort(unique(as.integer(as.character(d0$year))))
  # By default predict only observed years (no future forecast). Pass forecast_to
  # = <future year> to extend the RW1 / Type-IV temporal structure for forecasting.
  if (is.null(forecast_to)) forecast_to <- max(ylab)
  ylab9 <- ylab[1]:forecast_to
  Tn <- length(ylab9)
  # Index observed years by their position in the year grid, not by a dense rank
  # over the years that happen to be present. For contiguous years the two agree
  # (for the article's model: 2018-2025 -> 1..8 either way), but the interleaved split-half
  # control fits odd years only: a dense rank would put 2019/2021/2023/2025 on RW1
  # slots 1,2,3,4 while the grid runs 2019..2025 (7 slots), fitting the control with
  # its years compressed in time, not comparable with the temporal split it is
  # meant to calibrate.
  d0$yr <- match(as.integer(as.character(d0$year)), ylab9)
  if (anyNA(d0$yr)) stop("make_ma_model_inla_eras(): observed years fall outside the year grid")

  era_levels <- NULL; era_merged <- character(0); era_term_used <- FALSE
  if (!identical(era_term, "none")) {
    if (!"date" %in% names(d0)) stop("make_ma_model_inla_eras(): era_term needs a `date` column in the modelling rows")
    ei <- ma_era_index(d0$date, d0$y, level = era_term, min_presences = era_min_presences)
    d0$era <- ei$idx; era_levels <- ei$levels; era_merged <- ei$merged
    era_term_used <- length(era_levels) >= 2L        # one era left: nothing to separate, no era term
  }

  hex <- make_ma_hex_lookup(prepared_prediction_points, graphs, dgr_mu, dgr_sd)
  pred <- tidyr::crossing(hi = seq_len(nrow(hex)), yr = seq_len(Tn)) |>
    dplyr::mutate(node = hex$node[hi], barri = hex$barri[hi], code_2018 = hex$code_2018[hi],
                  dgr_z = hex$dgr_z[hi], st_z = 0, y = NA_integer_)

  mk <- function(df) data.frame(y = df$y, st_z = df$st_z, dgr_z = df$dgr_z,
                                code_2018 = df$code_2018, node1 = df$node, yr1 = df$yr,
                                kidx = (df$yr - 1) * S + df$barri,
                                era1 = if (is.null(df$era)) NA_integer_ else df$era)
  dall <- rbind(cbind(mk(d0), set = "obs"), cbind(mk(pred), set = "pred"))
  dall$code_2018 <- factor(dall$code_2018)
  pred_idx <- which(dall$set == "pred")
  # A prediction row with no year index gets no citywide year effect (INLA drops a term whose index
  # is NA), so the fitted surface is the one every other prediction path gives. The year effect's
  # nodes are declared through `values`, so a year without observations still has one.
  if (!year_in_prediction) dall$yr1[pred_idx] <- NA_integer_
  yr_values <- seq_len(Tn)

  kh <- make_ma_typeIV(graphs$Wb, S, Tn)
  R_int <- kh$R_int; A_kh <- kh$A_kh; e_kh <- kh$e_kh; Wg <- graphs$Wg
  pc_bym  <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = list(prior = "pc", param = c(0.5, 0.5)))
  pc_prec <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
  vague_fixed <- list(prec = list(initial = log(1 / 900), fixed = TRUE))   # sd 30: fixed effects under sum-to-zero
  year_hyper <- if (identical(year_prior, "fixed")) vague_fixed else pc_prec

  # The RW1 and the Type-IV interaction are already sum-to-zero constrained, but
  # an unconstrained land-cover iid term is not, and neither is BYM2's overall level. With an
  # intercept present that leaves the level shared between three unconstrained
  # places, so a land-cover intercept absorbs an arbitrary part of it and the
  # statement "class X is credibly positive" has no fixed baseline. Constraining
  # the iid to sum to zero makes each class a deviation from the average class,
  # which is what the article's land-cover paragraph reads as.
  # lc_constr = FALSE gives the unconstrained form.
  form <- if (identical(year_term, "rw1")) {
    y ~ st_z + dgr_z +
      f(code_2018, model = "iid", hyper = pc_prec, constr = lc_constr) +
      f(node1, model = "bym2", graph = Wg, scale.model = TRUE, hyper = pc_bym) +
      f(yr1, model = "rw1", values = yr_values, scale.model = TRUE, constr = TRUE, hyper = pc_prec) +
      f(kidx, model = "generic0", Cmatrix = R_int, rankdef = nrow(A_kh),
        constr = FALSE, extraconstr = list(A = A_kh, e = e_kh), hyper = pc_prec)
  } else if (identical(year_term, "iid")) {
    y ~ st_z + dgr_z +
      f(code_2018, model = "iid", hyper = pc_prec, constr = lc_constr) +
      f(node1, model = "bym2", graph = Wg, scale.model = TRUE, hyper = pc_bym) +
      f(yr1, model = "iid", values = yr_values, constr = TRUE, hyper = year_hyper) +
      f(kidx, model = "generic0", Cmatrix = R_int, rankdef = nrow(A_kh),
        constr = FALSE, extraconstr = list(A = A_kh, e = e_kh), hyper = pc_prec)
  } else {
    y ~ st_z + dgr_z +
      f(code_2018, model = "iid", hyper = pc_prec, constr = lc_constr) +
      f(node1, model = "bym2", graph = Wg, scale.model = TRUE, hyper = pc_bym) +
      f(kidx, model = "generic0", Cmatrix = R_int, rankdef = nrow(A_kh),
        constr = FALSE, extraconstr = list(A = A_kh, e = e_kh), hyper = pc_prec)
  }
  # App-era intercepts (nuisance). They sum to zero weighted by the rows of each era, so leaving them out
  # of a prediction puts it at the level of the record as a whole, as without the term (an unweighted
  # constraint would put it at the mean of the eras, and one short era with an extreme level, such as
  # 4.1.0's, would then move every prediction). "fixed": precision fixed at 1/900 (sd 30), i.e. fixed effects.
  era_weights <- NULL
  if (!identical(era_term, "none") && isTRUE(era_term_used)) {
    era_values <- seq_along(era_levels)
    era_hyper <- if (identical(era_prior, "fixed")) vague_fixed else pc_prec
    era_weights <- tabulate(d0$era, nbins = length(era_levels))
    era_A <- matrix(era_weights / sum(era_weights), nrow = 1)
    form <- stats::update(form, . ~ . + f(era1, model = "iid", values = era_values, constr = FALSE,
                                          extraconstr = list(A = era_A, e = 0), hyper = era_hyper))
  }

  fit <- INLA::inla(form, family = "binomial", data = dall, quantiles = c(0.025, 0.05, 0.5, 0.95, 0.975),
                    control.compute = list(waic = TRUE, dic = FALSE, config = config),
                    control.predictor = list(compute = TRUE, link = 1),
                    control.inla = list(strategy = "adaptive"))

  pf <- fit$summary.fitted.values[pred_idx, c("mean", "0.025quant", "0.975quant")]
  citywide_pred <- cbind(pred[, c("hi", "yr", "node", "barri")],
                         grid_ID = hex$grid_ID[pred$hi], year = ylab9[pred$yr],
                         p = pf$mean, p_lo = pf[["0.025quant"]], p_hi = pf[["0.975quant"]])

  list(fit = fit,
       meta = list(all_ids = all_ids, barri_ids = barri_ids, ylab = ylab9, S = S, Tn = Tn,
                   st_mu = st_mu, st_sd = st_sd, dgr_mu = dgr_mu, dgr_sd = dgr_sd,
                   code_levels = levels(dall$code_2018), forecast_to = forecast_to,
                   year_term = year_term, year_in_prediction = year_in_prediction,
                   era_term = era_term, era_prior = era_prior, era_levels = era_levels, era_rows = era_weights,
                   era_min_presences = era_min_presences, era_merged = era_merged,
                   year_prior = year_prior,
                   waic = fit$waic$waic),
       hex = hex, citywide_pred = citywide_pred)
}
