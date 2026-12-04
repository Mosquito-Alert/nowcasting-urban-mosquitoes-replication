#' The Mosquito Alert (presence) model: an areal space-time model fitted with INLA
#'
#' A Bernoulli model of presences (reports of Aedes albopictus) against pseudoabsences. Each row
#' is a point; the random effects are defined on the areal units that contain it:
#'   fixed effects : the citywide smart-trap signal and the distance to the nearest private green
#'                   space, both standardised, with no interaction
#'   land cover    : an exchangeable (iid) random intercept for each land-cover class (code_2018),
#'                   constrained to sum to zero
#'   space         : a BYM2 field on the lattice of 400 m hexagons (car_grid), constant over time
#'   year          : a citywide year effect, exchangeable by default; a nuisance term, fitted but
#'                   left out of every prediction (see make_ma_model_inla())
#'   space-time    : a Knorr-Held type IV interaction, Besag over neighbourhoods (x) first-order
#'                   random walk over years, built as one generic0 term with a Kronecker-product
#'                   precision and the full set of sum-to-zero constraints
#' There is no sampling-effort offset: effort enters only through the placement of the
#' pseudoabsences.
#'
#' The model can predict a year without observations: the temporal structures are extended to
#' `forecast_to`, and one row per hexagon and year is added to the fit with a missing response,
#' so that INLA returns the predicted surface for every year of the year grid. `config = TRUE`
#' keeps the configuration of the latent field, which inla.posterior.sample() needs: joint draws
#' are what carries this model's uncertainty into the BG trap model.

# ---- adjacency graphs -------------------------------------------------------
# Two graphs. Hexagons of `car_grid` are neighbours where they touch (for the BYM2 field);
# neighbourhoods are neighbours as given by the adjacency matrix `W_barri` (for the type IV
# interaction). The order of `all_ids` and of `barri_ids` is the node numbering that every
# function in this file uses.
make_ma_inla_graphs <- function(car_grid, W_barri) {
  cg <- sf::st_transform(car_grid, 4326)
  cg$grid_ID <- as.character(cg$grid_ID)
  all_ids <- cg$grid_ID
  N <- length(all_ids)
  tl <- sf::st_touches(sf::st_geometry(cg))
  ii <- rep(seq_along(tl), lengths(tl)); jj <- unlist(tl)
  Wg0 <- Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(N, N))
  Wg <- methods::as(pmax(Wg0, Matrix::t(Wg0)), "CsparseMatrix")
  Wb_mat <- as.matrix(W_barri)
  barri_ids <- rownames(Wb_mat)
  if (is.null(barri_ids)) barri_ids <- as.character(seq_len(nrow(Wb_mat)))
  Wb <- methods::as(Matrix::Matrix(Wb_mat, sparse = TRUE), "CsparseMatrix")
  list(cg = cg, Wg = Wg, Wb = Wb, all_ids = all_ids, barri_ids = barri_ids)
}

# ---- Knorr-Held Type IV precision + constraints -----------------------------
# The structure matrix of the interaction is the Kronecker product of a first-order random walk
# over the `Tn` years and a Besag (intrinsic conditional autoregressive) structure over the `S`
# neighbourhoods. Each factor is scaled with inla.scale.model() so that the geometric mean of its
# marginal variances is one, which lets the prior on the interaction's standard deviation mean
# the same thing as for the other terms of the model. The product has rank deficiency
# S + Tn - 1, and the term is identified by as many linear constraints: the interaction sums to
# zero over the neighbourhoods within each year (A1) and over the years within each
# neighbourhood (A2).
make_ma_typeIV <- function(Wb, S, Tn) {
  R_space <- INLA::inla.scale.model(
    methods::as(Matrix::Diagonal(x = Matrix::rowSums(Wb)) - Wb, "CsparseMatrix"),
    constr = list(A = matrix(1, 1, S), e = 0))
  Rt <- matrix(0, Tn, Tn); diag(Rt) <- c(1, rep(2, Tn - 2), 1)
  for (i in 1:(Tn - 1)) { Rt[i, i + 1] <- -1; Rt[i + 1, i] <- -1 }
  R_time <- INLA::inla.scale.model(
    methods::as(Matrix::Matrix(Rt, sparse = TRUE), "CsparseMatrix"),
    constr = list(A = matrix(1, 1, Tn), e = 0))
  R_int <- methods::as(kronecker(R_time, R_space), "CsparseMatrix")  # row of (year g, neighbourhood s) = (g-1)*S + s
  A1 <- matrix(0, Tn, S * Tn); for (g in 1:Tn) A1[g, ((g - 1) * S + 1):(g * S)] <- 1
  A2 <- matrix(0, S,  S * Tn); for (s in 1:S)  A2[s, ((0:(Tn - 1)) * S + s)] <- 1
  A_kh <- rbind(A1, A2)[-(Tn + S), , drop = FALSE]   # one of the Tn + S constraints is redundant: rank S + Tn - 1
  list(R_int = R_int, A_kh = A_kh, e_kh = rep(0, nrow(A_kh)))
}

# ---- hex prediction scaffold from the prediction points ---------------------
# One row per hexagon, for the prediction rows of the fit: over the prediction points that fall
# in it (those of one year, the year of the first row of `prediction_points`), the most frequent
# neighbourhood and land-cover class, the mean distance to private green space and the mean
# coordinates. The distance is standardised with the constants of the model rows.
make_ma_hex_lookup <- function(prediction_points, graphs, dgr_mu, dgr_sd) {
  pp <- as.data.frame(prediction_points)
  pp <- pp[pp$year == pp$year[1], ]
  modal <- function(x) names(which.max(table(x)))
  dplyr::summarise(
    dplyr::group_by(dplyr::mutate(pp, grid_ID = as.character(grid_ID)), grid_ID),
    BARRI = modal(BARRI), code_2018 = modal(as.character(code_2018)),
    dgr = mean(dist_nearest_private_green, na.rm = TRUE),
    lon = mean(lon), lat = mean(lat), .groups = "drop") |>
    dplyr::filter(grid_ID %in% graphs$all_ids, BARRI %in% graphs$barri_ids) |>
    dplyr::mutate(node = match(grid_ID, graphs$all_ids),
                  barri = match(BARRI, graphs$barri_ids),
                  dgr_z = (dgr - dgr_mu) / dgr_sd)
}

#' Draw from an INLA posterior so that the draws repeat.
#'
#' INLA's sampler does not use R's random number generator. With INLA 24.12.11, set.seed() alone
#' gives different draws on every call and so does `seed =` alone: only the two together give
#' identical draws. A non-zero seed makes INLA sample serially and warn about it; the warning is
#' suppressed here because serial sampling is what makes the draws repeat. Every surface that is
#' cut at a threshold (the model's risk zones, their overlap with the risk zones of the Barcelona
#' Public Health Agency, the colour cap of a map) varies from one run to the next wherever draws
#' are taken without this function.
#'
#' @param fit An inla object fitted with config = TRUE.
#' @param n Number of draws.
#' @param seed Integer seed; NULL restores INLA's own unseeded behaviour.
#' @param ... Passed to INLA::inla.posterior.sample (e.g. intern = FALSE).
inla_sample_seeded <- function(fit, n, seed = 1L, ...) {
  if (!is.null(seed)) set.seed(as.integer(seed))
  suppressWarnings(INLA::inla.posterior.sample(
    n, fit, seed = if (is.null(seed)) 0L else as.integer(seed), ...))
}

#' Fit the Mosquito Alert model and its predicted surface for every hexagon and every year of the
#' year grid.
#'
#' A Bernoulli model of presences and pseudoabsences. The linear predictor is an intercept, two
#' fixed effects (the citywide smart-trap signal and the distance to the nearest private green
#' space), a land-cover random intercept, a BYM2 spatial field on the 400 m hexagons, a citywide
#' year effect and a type IV space-time interaction over neighbourhoods and years.
#'
#' The citywide year effect is a nuisance term. Pseudoabsences are allocated to years in
#' proportion to estimated sampling effort, so this term is the year's reports per unit of
#' estimated effort, which is not a measure of how large a season was (one month of outreach,
#' June 2023, carries ten times the effort of any other June; tracked participation has fallen
#' since 2020 while reports have not). The term stays in the fit, as an exchangeable intercept
#' (`year_term = "iid"`), so that the neighbourhood-by-year interaction is a deviation from the
#' citywide level of its year: without it the yearly level leaks into the interaction through the
#' neighbourhoods with the most data. It is left out of every prediction
#' (`year_in_prediction = FALSE`): the prediction rows of this fit, inla_ma_epred(),
#' predict_ma_inla_surface(), and therefore the predictor handed to the count model. The
#' neighbourhood-by-year interaction, which sums to zero across neighbourhoods within a year and
#' so carries no citywide level, stays in predictions. The defaults are the model of the article;
#' `year_term = "rw1"` gives the year effect a first-order random-walk prior instead, and
#' `year_in_prediction = TRUE` puts it into the predictions.
#'
#' There is no effort offset and no effort covariate: reporting effort enters this model only
#' through where the pseudoabsences are placed (see make_mosquito_alert_data_from_zenodo_bcn() in
#' R/data_prep_functions.R). Any statement about a correction for effort rests on that placement.
#'
#' @param D_mod_df_M10_sts_hourly_predictive Model rows, one per presence or pseudoabsence:
#'   presence, year, grid_ID (hexagon), BARRI (neighbourhood), code_2018 (land-cover class),
#'   st_hr_total_pp (the citywide smart-trap signal), dist_nearest_private_green.
#' @param car_grid,W_barri The hexagons and the adjacency matrix of the neighbourhoods.
#' @param prepared_prediction_points Prediction points, summarised by hexagon for the prediction
#'   rows of the fit (see make_ma_hex_lookup()).
#' @param forecast_to Extend the year grid (the type IV structure and the year effect's nodes) to
#'   this year, so the model can predict a season it has not seen. Defaults to the last observed
#'   year, that is, no forecast.
#' @param year_term The prior of the citywide year effect: "iid" (the default, an exchangeable
#'   intercept for each year) or "rw1" (a first-order random walk across years).
#' @param year_in_prediction Whether predictions include the citywide year effect (FALSE by
#'   default; stored in `meta` and read by the prediction functions).
#' @param config Keep the INLA configuration needed by inla.posterior.sample().
#' @param lc_constr Constrain the land-cover random intercepts to sum to zero.
#'   With an intercept, an unconstrained BYM2 level and an unconstrained
#'   land-cover term, the overall level is shared between three places and
#'   "class X is credibly positive" has no fixed baseline. TRUE makes each class
#'   a deviation from the average class; FALSE leaves the term unconstrained.
#' @return A list: `fit` (the inla object); `meta` (node order, year grid, standardising constants
#'   and the settings that the prediction functions read); `hex` (the hexagon table of
#'   make_ma_hex_lookup()); `citywide_pred` (for each hexagon and year, the posterior mean and 95%
#'   interval of the presence probability with the smart-trap signal at its training mean).
make_ma_model_inla <- function(D_mod_df_M10_sts_hourly_predictive, car_grid, W_barri,
                               prepared_prediction_points, forecast_to = NULL,
                               config = TRUE, lc_constr = TRUE,
                               year_term = c("iid", "rw1"), year_in_prediction = FALSE) {
  year_term <- match.arg(year_term); year_in_prediction <- isTRUE(year_in_prediction)
  graphs <- make_ma_inla_graphs(car_grid, W_barri)
  all_ids <- graphs$all_ids; barri_ids <- graphs$barri_ids; S <- length(barri_ids)

  # Model rows: those whose hexagon and neighbourhood are in the graphs and that have a land-cover
  # class and a value of the smart-trap signal. The two covariates are standardised with the mean
  # and standard deviation of these rows; the constants go into `meta` for the prediction functions.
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
  # The year grid runs from the first observed year to `forecast_to`, by default the last observed
  # year. A later `forecast_to` extends the temporal structures (the type IV interaction and the
  # year effect's nodes) to years without observations.
  if (is.null(forecast_to)) forecast_to <- max(ylab)
  ylab9 <- ylab[1]:forecast_to
  Tn <- length(ylab9)
  # Observed years are indexed by their position in the year grid, not by their rank among the
  # years present. For contiguous years the two agree. The split-half control with alternate
  # years is the case where they differ: 2019, 2021, 2023 and 2025 lie on a grid of seven years
  # (2019 to 2025), and a rank would put them on four consecutive steps of the random walk over
  # years, compressing them in time, so that the control would not be comparable with the
  # early/late split it calibrates.
  d0$yr <- match(as.integer(as.character(d0$year)), ylab9)
  if (anyNA(d0$yr)) stop("make_ma_model_inla(): observed years fall outside the year grid")

  # Prediction rows: every hexagon in every year of the grid, with a missing response and the
  # smart-trap signal at its training mean (st_z = 0).
  hex <- make_ma_hex_lookup(prepared_prediction_points, graphs, dgr_mu, dgr_sd)
  pred <- tidyr::crossing(hi = seq_len(nrow(hex)), yr = seq_len(Tn)) |>
    dplyr::mutate(node = hex$node[hi], barri = hex$barri[hi], code_2018 = hex$code_2018[hi],
                  dgr_z = hex$dgr_z[hi], st_z = 0, y = NA_integer_)

  # Indices of the random effects: node1 (hexagon, for the BYM2 field), yr1 (year) and kidx, the
  # position of (year, neighbourhood) in the Kronecker ordering of make_ma_typeIV().
  mk <- function(df) data.frame(y = df$y, st_z = df$st_z, dgr_z = df$dgr_z,
                                code_2018 = df$code_2018, node1 = df$node, yr1 = df$yr,
                                kidx = (df$yr - 1) * S + df$barri)
  dall <- rbind(cbind(mk(d0), set = "obs"), cbind(mk(pred), set = "pred"))
  dall$code_2018 <- factor(dall$code_2018)
  pred_idx <- which(dall$set == "pred")
  # A prediction row with no year index gets no citywide year effect (INLA drops a term whose index
  # is NA), so the fitted surface is the one that the other prediction functions give. The year
  # effect's nodes are declared through `values`, so a year without observations still has one.
  if (!year_in_prediction) dall$yr1[pred_idx] <- NA_integer_
  yr_values <- seq_len(Tn)

  # Priors. The standard deviation of every random effect has a penalised-complexity prior
  # (`pc.prec` with `param = c(1, 0.01)`): P(sd > 1) = 0.01. The BYM2 mixing parameter phi (the
  # share of the field's variance that is spatially structured) has a penalised-complexity prior
  # with P(phi < 0.5) = 0.5. `scale.model = TRUE`, like inla.scale.model() in make_ma_typeIV(),
  # scales a structure matrix so that the geometric mean of its marginal variances is one; the
  # prior on a standard deviation then means the same thing for every term. No prior is set for
  # the intercept and the two slopes, which keep INLA's defaults (flat for the intercept, Gaussian
  # with mean zero and precision 0.001 for a slope).
  kh <- make_ma_typeIV(graphs$Wb, S, Tn)
  R_int <- kh$R_int; A_kh <- kh$A_kh; e_kh <- kh$e_kh; Wg <- graphs$Wg
  pc_bym  <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = list(prior = "pc", param = c(0.5, 0.5)))
  pc_prec <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))

  # The land-cover intercepts are constrained to sum to zero (`lc_constr`). The year effect and
  # the type IV interaction are constrained already, but BYM2's overall level is not. With an
  # intercept in the model, an unconstrained land-cover term would leave the overall level shared
  # between three places: a land-cover intercept would absorb an arbitrary part of it and the
  # statement "class X is credibly positive" would have no fixed baseline. Under the constraint
  # each class is a deviation from the average class, which is how the article reads the
  # land-cover intercepts.
  #
  # The two formulas differ only in the prior of the citywide year effect (`yr1`): a first-order
  # random walk across years, or exchangeable (iid) intercepts.
  form <- if (identical(year_term, "rw1")) {
    y ~ st_z + dgr_z +
      f(code_2018, model = "iid", hyper = pc_prec, constr = lc_constr) +
      f(node1, model = "bym2", graph = Wg, scale.model = TRUE, hyper = pc_bym) +
      f(yr1, model = "rw1", values = yr_values, scale.model = TRUE, constr = TRUE, hyper = pc_prec) +
      f(kidx, model = "generic0", Cmatrix = R_int, rankdef = nrow(A_kh),
        constr = FALSE, extraconstr = list(A = A_kh, e = e_kh), hyper = pc_prec)
  } else {
    y ~ st_z + dgr_z +
      f(code_2018, model = "iid", hyper = pc_prec, constr = lc_constr) +
      f(node1, model = "bym2", graph = Wg, scale.model = TRUE, hyper = pc_bym) +
      f(yr1, model = "iid", values = yr_values, constr = TRUE, hyper = pc_prec) +
      f(kidx, model = "generic0", Cmatrix = R_int, rankdef = nrow(A_kh),
        constr = FALSE, extraconstr = list(A = A_kh, e = e_kh), hyper = pc_prec)
  }

  # Bernoulli likelihood (binomial with one trial per row), logit link. `link = 1` makes INLA
  # return the fitted values of the prediction rows, whose response is missing, on the
  # probability scale. The 5% and 95% quantiles are stored for compute_ma_inla_static_cred().
  fit <- INLA::inla(form, family = "binomial", data = dall, quantiles = c(0.025, 0.05, 0.5, 0.95, 0.975),
                    control.compute = list(waic = TRUE, dic = FALSE, config = config),
                    control.predictor = list(compute = TRUE, link = 1),
                    control.inla = list(strategy = "adaptive"))

  # The predicted surface: posterior mean and 95% interval of each prediction row.
  pf <- fit$summary.fitted.values[pred_idx, c("mean", "0.025quant", "0.975quant")]
  citywide_pred <- cbind(pred[, c("hi", "yr", "node", "barri")],
                         grid_ID = hex$grid_ID[pred$hi], year = ylab9[pred$yr],
                         p = pf$mean, p_lo = pf[["0.025quant"]], p_hi = pf[["0.975quant"]])

  list(fit = fit,
       meta = list(all_ids = all_ids, barri_ids = barri_ids, ylab = ylab9, S = S, Tn = Tn,
                   st_mu = st_mu, st_sd = st_sd, dgr_mu = dgr_mu, dgr_sd = dgr_sd,
                   code_levels = levels(dall$code_2018), forecast_to = forecast_to,
                   year_term = year_term, year_in_prediction = year_in_prediction,
                   waic = fit$waic$waic),
       hex = hex, citywide_pred = citywide_pred)
}

#' Predict the presence probability of the Mosquito Alert model at arbitrary points (for example
#' the 20 m lattice), from posterior means.
#'
#' Reconstructs the linear predictor from the posterior means of the fitted terms (the points do
#' not have to be added to the fit as rows with a missing response, so it scales to millions of
#' points):
#'   eta = intercept + b_dgr*dgr_z + BYM2[grid cell] + TypeIV[neighbourhood, year]
#'         + land-cover intercept
#' The citywide year effect is added only when the fit's `meta` says so or `include_year = TRUE`
#' (see .ma_year_in_prediction()). By default the smart-trap signal is held at its training mean
#' (st_z = 0), so its term drops out and the surface is the spatial and neighbourhood-by-year
#' field plus the habitat terms (distance to private green space, land cover). Pass
#' `st_hr_total_pp` for each point to include the signal. Returns `points` with the added columns
#' `eta`, `eta_sd` (an approximate posterior standard deviation of eta) and `p`.
predict_ma_inla_surface <- function(ma_model_inla, points, year, st_hr_total_pp = NULL, include_year = NULL) {
  fit <- ma_model_inla$fit; meta <- ma_model_inla$meta
  inc_year <- .ma_year_in_prediction(meta, include_year)
  S <- meta$S; N <- length(meta$all_ids)
  yridx <- match(year, meta$ylab)
  if (is.na(yridx)) stop("year ", year, " not in model years ", paste(range(meta$ylab), collapse = "-"))

  node <- match(as.character(points$grid_ID), meta$all_ids)
  barri <- match(as.character(points$BARRI), meta$barri_ids)
  dgr_z <- (points$dist_nearest_private_green - meta$dgr_mu) / meta$dgr_sd

  b0    <- fit$summary.fixed["(Intercept)", "mean"]
  b_dgr <- fit$summary.fixed["dgr_z", "mean"]
  bym2  <- fit$summary.random$node1$mean[1:N]
  rw1   <- fit$summary.random$yr1$mean
  kidx  <- fit$summary.random$kidx$mean
  code_lookup <- stats::setNames(fit$summary.random$code_2018$mean, fit$summary.random$code_2018$ID)

  sp  <- ifelse(is.na(node), 0, bym2[node])
  it  <- ifelse(is.na(barri), 0, kidx[(yridx - 1) * S + barri])
  cd  <- code_lookup[as.character(points$code_2018)]; cd[is.na(cd)] <- 0
  eta <- b0 + b_dgr * dgr_z + (if (inc_year) rw1[yridx] else 0) + sp + it + as.numeric(cd)

  if (!is.null(st_hr_total_pp)) {
    b_st <- fit$summary.fixed["st_z", "mean"]
    # The model has no interaction between the signal and the distance: the coefficient is read
    # only from a fit that has one and is 0 otherwise.
    b_ix <- if ("st_z:dgr_z" %in% rownames(fit$summary.fixed)) fit$summary.fixed["st_z:dgr_z", "mean"] else 0
    st_z <- (st_hr_total_pp - meta$st_mu) / meta$st_sd
    eta <- eta + b_st * st_z + b_ix * st_z * dgr_z
  }
  points$eta <- eta

  # An approximate posterior standard deviation of eta: the marginal standard deviations of the
  # intercept, the grid-cell effect, the interaction and the land-cover intercept (and of the year
  # effect when it is included), combined as if the components were independent. The uncertainty
  # of the slopes is not included. Exact propagation uses joint draws, as inla_ma_epred() does.
  bym2_sd <- fit$summary.random$node1$sd[1:N]
  rw1_sd  <- fit$summary.random$yr1$sd
  kidx_sd <- fit$summary.random$kidx$sd
  code_sd_lookup <- stats::setNames(fit$summary.random$code_2018$sd, fit$summary.random$code_2018$ID)
  sp_sd <- ifelse(is.na(node), 0, bym2_sd[node])
  it_sd <- ifelse(is.na(barri), 0, kidx_sd[(yridx - 1) * S + barri])
  cd_sd <- code_sd_lookup[as.character(points$code_2018)]; cd_sd[is.na(cd_sd)] <- 0
  b0_sd <- fit$summary.fixed["(Intercept)", "sd"]
  points$eta_sd <- sqrt(sp_sd^2 + (if (inc_year) rw1_sd[yridx]^2 else 0) + it_sd^2 + as.numeric(cd_sd)^2 + b0_sd^2)

  points$p <- stats::plogis(eta)
  points
}

#' Do predictions from this presence fit include its citywide year effect?
#'
#' By default they do not (`meta$year_in_prediction = FALSE`): the effect absorbs the year's
#' reports per unit of estimated effort and is kept out of every prediction. A fit object whose
#' `meta` lacks the field is treated as one whose predictions include the year effect (TRUE), so
#' that an object stored without the setting gives the predictions it was made for.
#' `include_year` overrides either way, for comparisons.
.ma_year_in_prediction <- function(meta, include_year = NULL) {
  if (!is.null(include_year)) return(isTRUE(include_year))
  if (is.null(meta$year_in_prediction)) TRUE else isTRUE(meta$year_in_prediction)
}

#' Is `model` a Mosquito Alert model as make_ma_model_inla() returns it (as opposed to a brmsfit)?
#' The prediction functions use it to choose between inla_ma_epred() and brms::posterior_epred().
is_inla_ma_model <- function(model) {
  !inherits(model, "brmsfit") && is.list(model) &&
    !is.null(model$fit) && !is.null(model$meta) &&
    !is.null(model$meta$all_ids) && !is.null(model$meta$barri_ids)
}

#' Draws of the presence probability from the fixed effects alone.
#'
#' Like inla_ma_epred() but without the spatial field, the interaction and the random
#' intercepts: eta = b0 + b_st*st_z + b_dgr*dgr_z (plus b_ix*st_z*dgr_z for a fit that has that
#' interaction; the model has none). This is the population-average prediction, what
#' brms::posterior_epred(re_formula = NA) gives for a brms model. It is used for the daily
#' series of presence probability, in which variation over time comes only from the smart-trap
#' signal, at a representative location (one at the mean distance to private green space). The
#' draws are joint draws of the fixed effects (inla.posterior.sample()), so their covariance is
#' preserved.
#'
#' @param model Fitted Mosquito Alert model (`$fit` needs config = TRUE, unless the model carries
#'   its own draws in `$fixed_samples` or `.samples` is given).
#' @param newdata data.frame with st_hr_total_pp and dist_nearest_private_green.
#' @param ndraws Number of posterior draws.
#' @param .samples Optional list of draws from inla_sample_seeded() to reuse.
#' @param seed Seed of the draws (see inla_sample_seeded()).
#' @param st_scale_draws Optional multiplicative factor on the smart-trap signal, one per draw.
#' @return `ndraws x npoints` matrix of P(presence) (matches posterior_epred()).
inla_ma_fixed_epred <- function(model, newdata, ndraws = 1000, .samples = NULL, seed = 1L,
                                st_scale_draws = NULL) {
  meta <- model$meta
  nd <- as.data.frame(newdata)
  has_st <- !is.null(nd$st_hr_total_pp)
  st_z  <- if (has_st) (nd$st_hr_total_pp - meta$st_mu) / meta$st_sd else rep(0, nrow(nd))
  dgr_z <- (nd$dist_nearest_private_green - meta$dgr_mu) / meta$dgr_sd

  # The draws: those supplied; otherwise those that the model carries (an as-issued model from
  # fit_chain_as_of() keeps the draws of its fixed effects and not the fit); otherwise new ones.
  samp <- if (!is.null(.samples)) .samples
          else if (!is.null(model$fixed_samples)) model$fixed_samples
          else inla_sample_seeded(model$fit, ndraws, seed = seed, verbose = FALSE)
  rn <- rownames(samp[[1]]$latent)
  L  <- vapply(samp, function(s) s$latent[, 1], numeric(length(rn)))
  pick <- function(tag) { i <- which(rn == tag); if (length(i) != 1L) stop("latent row not found: ", tag); L[i, ] }
  b0   <- pick("(Intercept):1")
  b_dg <- pick("dgr_z:1")
  b_st <- if (has_st) pick("st_z:1") else rep(0, ncol(L))
  b_ix <- if (has_st && any(rn == "st_z:dgr_z:1")) pick("st_z:dgr_z:1") else rep(0, ncol(L))

  # eta[draw, point]; outer(vec_draw, vec_point) -> ndraws x npoints
  ones <- rep(1, nrow(nd))
  eta <- outer(b0, ones) + outer(b_st, st_z) + outer(b_dg, dgr_z) + outer(b_ix, st_z * dgr_z)
  if (!is.null(st_scale_draws) && has_st) {
    # One multiplicative factor per draw on the smart-trap signal (st_level_scale_draws(): the
    # uncertainty of the year level of an as-issued smart-trap model that has one). The signal of
    # draw d is k_d * signal, so its z-score moves by (k_d - 1) * signal / st_sd and the predictor
    # by b_st[d] (plus the interaction's coefficient times dgr_z, for a fit that has one) times that.
    k <- rep_len(as.numeric(st_scale_draws), length(b_st))
    dz <- outer(k - 1, nd$st_hr_total_pp / meta$st_sd)
    eta <- eta + (b_st + outer(b_ix, dgr_z)) * dz
  }
  stats::plogis(eta)
}

#' Posterior draws of the presence probability at each point: the counterpart, for the INLA fit,
#' of brms::posterior_epred().
#'
#' Returns an `ndraws x npoints` matrix of P(presence) draws, oriented as the output of
#' brms::posterior_epred(), so that chunkified_predictions() and make_bg_year_preds_one_year()
#' can use it and the aggregation within posterior draws (summarise_draws_by_group()) applies to
#' it unchanged.
#'
#' Draws come from inla.posterior.sample(); the linear predictor is reconstructed for each point
#' from the sampled latent field,
#'   eta = intercept + b_st*st_z + b_dgr*dgr_z
#'         + BYM2[grid cell] + TypeIV[neighbourhood, year] + land-cover intercept
#' (plus b_ix*st_z*dgr_z for a fit that has that interaction; the model has none), so the joint
#' posterior correlation across points, which decides how much uncertainty is left when points
#' are aggregated, is preserved. The citywide year effect is a nuisance term and is not added,
#' unless the fit's `meta` says otherwise or `include_year = TRUE` is passed (see
#' .ma_year_in_prediction()).
#'
#' `newdata` must carry grid_ID, BARRI, code_2018, year, dist_nearest_private_green and,
#' optionally, st_hr_total_pp (without it the smart-trap signal is at its training mean). A point
#' whose grid cell, neighbourhood, year or land-cover class is not in the model gets zero for that
#' term. Pass `.samples` (a list of draws from inla_sample_seeded()) to reuse one set of latent
#' draws across many calls, for example across the dates of a time series. `allow_new_levels`
#' and `re_formula` are accepted so that the call matches posterior_epred(); they are not used.
inla_ma_epred <- function(model, newdata, ndraws = 250, .samples = NULL,
                          allow_new_levels = TRUE, re_formula = NULL, seed = 1L, include_year = NULL) {
  fit <- model$fit; meta <- model$meta
  inc_year <- .ma_year_in_prediction(meta, include_year)
  S <- meta$S; Tn <- meta$Tn; N <- length(meta$all_ids)
  nd <- as.data.frame(newdata)
  np <- nrow(nd)

  node  <- match(as.character(nd$grid_ID), meta$all_ids)
  barri <- match(as.character(nd$BARRI),   meta$barri_ids)
  yr    <- match(as.integer(as.character(nd$year)), meta$ylab)
  dgr_z <- (nd$dist_nearest_private_green - meta$dgr_mu) / meta$dgr_sd
  has_st <- !is.null(nd$st_hr_total_pp)
  st_z  <- if (has_st) (nd$st_hr_total_pp - meta$st_mu) / meta$st_sd else rep(0, np)

  ## draws of the latent field (taken once; reused through .samples for a time series)
  samples <- if (is.null(.samples)) {
    inla_sample_seeded(fit, ndraws, seed = seed, verbose = FALSE)
  } else .samples
  nd_draws <- length(samples)
  rn   <- rownames(samples[[1]]$latent)
  Lmat <- vapply(samples, function(s) s$latent[, 1], numeric(length(rn)))  # length(rn) x nd_draws

  pick <- function(tag) {
    i <- which(rn == tag)
    if (length(i) != 1L) stop("latent row not found: ", tag)
    Lmat[i, , drop = TRUE]
  }
  head_rows <- function(prefix, k) {
    i <- grep(paste0("^", prefix, ":"), rn)
    Lmat[i[seq_len(k)], , drop = FALSE]
  }

  b0   <- pick("(Intercept):1")
  b_dg <- pick("dgr_z:1")
  b_st <- if (has_st) pick("st_z:1") else rep(0, nd_draws)
  b_ix <- if (has_st && any(rn == "st_z:dgr_z:1")) pick("st_z:dgr_z:1") else rep(0, nd_draws)

  bym2 <- head_rows("node1", N)            # the first N rows of a BYM2 term are the total spatial effect
  rw1  <- if (inc_year) head_rows("yr1", Tn) else NULL   # Tn rows; only when the year effect enters the prediction
  kidx <- head_rows("kidx", S * Tn)        # S*Tn rows

  code_pos  <- grep("^code_2018:", rn)
  code_mat  <- Lmat[code_pos, , drop = FALSE]
  code_ids  <- as.character(fit$summary.random$code_2018$ID)
  code_idx  <- match(as.character(nd$code_2018), code_ids)

  zero <- matrix(0, np, nd_draws)
  add_idx <- function(src, idx) {            # gather rows of src by idx (NA -> 0)
    out <- zero; ok <- !is.na(idx)
    out[ok, ] <- src[idx[ok], , drop = FALSE]; out
  }
  bym2_c <- add_idx(bym2, node)
  rw1_c  <- if (inc_year) add_idx(rw1, yr) else zero
  k_idx  <- ifelse(is.na(barri) | is.na(yr), NA_integer_, (yr - 1L) * S + barri)
  k_c    <- add_idx(kidx, k_idx)
  code_c <- add_idx(code_mat, code_idx)

  eta <- matrix(b0, np, nd_draws, byrow = TRUE) +
    outer(st_z, b_st) + outer(dgr_z, b_dg) + outer(st_z * dgr_z, b_ix) +
    bym2_c + rw1_c + k_c + code_c

  t(stats::plogis(eta))                      # ndraws x npoints (matches posterior_epred)
}

#' Refit the Mosquito Alert model on a subset of years (the split-half stability check).
#'
#' Fits the same specification to the observations of `years` only, so that two disjoint sets of
#' years give two independently estimated spatial fields. Agreement between them is evidence of
#' stability (nothing in the model makes fits to disjoint years concur), unlike the overlap of
#' each year's credible cells under the model fit on all data, which is close to a tautology
#' because the BYM2 term is constant over time by construction. `config = FALSE`: only the
#' marginals of these fits are used.
make_ma_model_inla_years <- function(D_mod_df, car_grid, W_barri,
                                     prepared_prediction_points, years) {
  # rows outside `years` (for example the incomplete 2026 season) are left out
  d <- D_mod_df[as.integer(as.character(D_mod_df$year)) %in% years, ]
  if (!nrow(d)) stop("no observations in years ", paste(range(years), collapse = "-"))
  make_ma_model_inla(d, car_grid, W_barri, prepared_prediction_points,
                     forecast_to = max(years), config = FALSE)
}

#' The grid-cell spatial effect, which is constant over time, with a flag for the cells where it
#' is credibly positive.
#'
#' The BYM2 term is the only component of the model at the resolution of the grid cells and it is
#' constant over time, so "locally elevated beyond what land cover predicts" is a statement about
#' this term alone. It is read from the INLA marginals: rows 1 to N of summary.random$node1 are
#' the total effect (structured plus unstructured), and rows N+1 to 2N, the structured component
#' alone, are not used. Nothing is sampled, so the result carries no Monte Carlo error.
#' `static_cred` is TRUE where the lower `prob` quantile is above zero: with the default 0.05,
#' where the 90% credible interval lies entirely above zero, the criterion that
#' compute_ma_inla_high_polys() applies within each year.
compute_ma_inla_static_cred <- function(ma_model_inla, prob = 0.05) {
  fit <- ma_model_inla$fit; meta <- ma_model_inla$meta
  N <- length(meta$all_ids)
  sr <- fit$summary.random$node1[seq_len(N), , drop = FALSE]
  qlo <- paste0(format(prob), "quant"); qhi <- paste0(format(1 - prob), "quant")
  if (!all(c(qlo, qhi, "0.5quant") %in% names(sr)))
    stop("summary.random$node1 lacks quantile columns ", qlo, "/", qhi,
         "; the fit must be run with quantiles including ", prob)
  data.table::data.table(grid_ID = as.character(meta$all_ids),
                         static_mean = sr$mean, static_med = sr[["0.5quant"]],
                         static_sd = sr$sd, static_lo = sr[[qlo]], static_hi = sr[[qhi]],
                         static_cred = sr[[qlo]] > 0)
}

#' Grid cells with a high combined spatial effect, year by year (the "high polygons").
#'
#' For each grid cell and year the combined effect is BYM2[grid cell] + TypeIV[neighbourhood,
#' year]: the spatial field that is constant over time plus the neighbourhood-by-year deviation.
#' Within each year a cell is flagged when it is among the `top_n_per_year` cells with the
#' highest posterior median of the combined effect and the 5% quantile of that effect is above
#' zero (its 90% credible interval lies entirely above zero). `n_high` counts the years in which
#' a cell is flagged, and the cells flagged in at least `min_years` years are returned. Draws
#' come from inla.posterior.sample(), seeded so that the result repeats.
#'
#' Returns a data.table: grid_ID, n_high and med_or (the exponential of the median, over years,
#' of the yearly median combined effect: an odds ratio), with the table by cell and year in
#' attribute "by_year".

compute_ma_inla_high_polys <- function(ma_model_inla, ndraws = 500,
                                       years = NULL, top_n_per_year = 10,
                                       min_years = 1, seed = 1) {
  fit <- ma_model_inla$fit; meta <- ma_model_inla$meta
  S <- meta$S; Tn <- meta$Tn; N <- length(meta$all_ids)
  cp <- data.table::as.data.table(ma_model_inla$citywide_pred)
  gmap <- unique(cp[, c("node", "barri", "grid_ID"), with = FALSE])
  if (is.null(years)) years <- meta$ylab[meta$ylab <= max(meta$ylab)]
  yi <- match(years, meta$ylab)

  # INLA's sampler does not use R's random number generator (with its default, seed = 0, it
  # picks a seed itself), so with set.seed() alone the draws, and the ranks and credibility by
  # year computed from them, would differ between calls. The seed is therefore also passed to
  # INLA, which then samples serially and warns about it. See inla_sample_seeded().
  if (!is.null(seed)) set.seed(seed)
  samp <- suppressWarnings(INLA::inla.posterior.sample(
    ndraws, fit, seed = if (is.null(seed)) 0L else as.integer(seed), verbose = FALSE))
  rn <- rownames(samp[[1]]$latent)
  L <- vapply(samp, function(s) s$latent[, 1], numeric(length(rn)))
  hr <- function(p, k) { i <- grep(paste0("^", p, ":"), rn); L[i[seq_len(k)], , drop = FALSE] }
  bym2 <- hr("node1", N)
  kidx <- hr("kidx", S * Tn)

  by_year <- data.table::rbindlist(lapply(seq_len(nrow(gmap)), function(i) {
    nd <- gmap$node[i]; ba <- gmap$barri[i]
    data.table::rbindlist(lapply(seq_along(years), function(j) {
      comb <- bym2[nd, ] + kidx[(yi[j] - 1) * S + ba, ]
      data.table::data.table(grid_ID = gmap$grid_ID[i], year = years[j],
                             med = stats::median(comb),
                             lo = stats::quantile(comb, 0.05),  # lower bound of the 90% credible interval
                             sd = stats::sd(comb))
    }))
  }))
  # Within each year, flag the grid cells that are among the `top_n_per_year` with the highest
  # median combined effect and whose 90% credible interval lies entirely above zero; then count
  # the years in which each cell meets both conditions.
  by_year[, high := (rank(-med, ties.method = "first") <= top_n_per_year) & (lo > 0), by = "year"]
  agg <- by_year[, list(n_high = sum(high), med_or = exp(stats::median(med))), by = "grid_ID"]
  out <- agg[agg$n_high >= min_years]
  data.table::setorder(out, -n_high, -med_or)
  attr(out, "by_year") <- by_year
  out
}

