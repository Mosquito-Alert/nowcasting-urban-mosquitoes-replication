# model_functions.R
#
# The models fitted with brms and CmdStan (through cmdstanr): the BG trap (count) model, with the
# table that compares it with its alternative specifications, and an alternative specification
# of the Mosquito Alert model. The smart-trap model and the Mosquito Alert model of the article
# are fitted with INLA: see R/inla_st_functions.R and R/inla_ma_functions.R.

# smart trap models ####
# The smart-trap model is in R/inla_st_functions.R.

# mosquito alert models ####

#' Fit the alternative Mosquito Alert model with a random intercept for each grid cell in each
#' year (brms)
#'
#' A Bernoulli model of presences and pseudoabsences in which the pattern at the scale of the
#' grid cells is free to change from year to year: unstructured random intercepts for each grid
#' cell and for each grid cell in each year, a land-cover random intercept, an intrinsic
#' conditional autoregressive (ICAR) term over neighbourhoods, the distance to the nearest
#' private green space, and the citywide smart-trap signal entered with measurement error
#' (`me()`): `st_hr_total_pp` is treated as a noisy measurement, with standard deviation
#' `st_hr_total_pp_sd`, of a latent covariate. This is not the model of the article's results,
#' which is the INLA model of R/inla_ma_functions.R; it is the specification that the article's
#' supplementary text sets against it (target MA_MODEL_GRID_RI, plotted by grid_ri_boxplots).
#'
#' @param D_mod_df_M10_sts_hourly_predictive Output from
#'   `make_D_mod_df_M10_with_sts_hourly_predictive()`. Must include `st_hr_total_pp` and `st_hr_total_pp_sd`.
#' @param W_barri Adjacency matrix of the neighbourhoods, for the ICAR term.
#' @param nchains,threads_per_chain,iter Number of chains, threads per chain and iterations per
#'   chain.
#'
#' @return brmsfit object.
#'
#' @export
make_M10_poly_sts_hourly_total_pp_no_interaction_me <- function(D_mod_df_M10_sts_hourly_predictive, W_barri, nchains, threads_per_chain, iter) {
  stopifnot(!is.null(D_mod_df_M10_sts_hourly_predictive))
  stopifnot("st_hr_total_pp" %in% names(D_mod_df_M10_sts_hourly_predictive))
  stopifnot("st_hr_total_pp_sd" %in% names(D_mod_df_M10_sts_hourly_predictive))

  # The two covariates are centred and scaled, so that the intercept refers to a typical
  # observation. This improves the geometry for Hamiltonian Monte Carlo and typically tightens
  # the posterior of the intercept. The standard deviation of the signal's measurement error is
  # put on the same scale.
  df <- D_mod_df_M10_sts_hourly_predictive

  st_mu <- mean(df$st_hr_total_pp, na.rm = TRUE)
  st_sd <- stats::sd(df$st_hr_total_pp, na.rm = TRUE)
  if (!is.finite(st_sd) || st_sd <= 0) st_sd <- 1

  dist_mu <- mean(df$dist_nearest_private_green, na.rm = TRUE)
  dist_sd <- stats::sd(df$dist_nearest_private_green, na.rm = TRUE)
  if (!is.finite(dist_sd) || dist_sd <= 0) dist_sd <- 1

  df <- df %>%
    dplyr::mutate(
      st_hr_total_pp_z = (.data$st_hr_total_pp - st_mu) / st_sd,
      st_hr_total_pp_sd_z = .data$st_hr_total_pp_sd / st_sd,
      dist_nearest_private_green_z = (.data$dist_nearest_private_green - dist_mu) / dist_sd,
      effort_offset_raw = qlogis(pmin(pmax(.data$asdm_sampling_effort, 1e-6), 1 - 1e-6))
    )

  # effort_offset (the logit of the estimated sampling effort, centred) is computed here and its
  # centring constant is stored with the fit, but it is not a term of the formula below: in this
  # model too, sampling effort enters only through the placement of the pseudoabsences.
  off_mu <- mean(df$effort_offset_raw, na.rm = TRUE)
  if (!is.finite(off_mu)) off_mu <- 0
  df <- df %>%
    dplyr::mutate(effort_offset = .data$effort_offset_raw - off_mu)

  # Priors. Intercept: Gaussian with standard deviation 2.5, centred on the logit of the observed
  # prevalence (the share of presences among the rows). Slopes: Cauchy with scale 2.5. Standard
  # deviations of the random intercepts and of the ICAR term: exponential with rate 0.2.
  p0 <- mean(df$presence, na.rm = TRUE)
  p0 <- min(max(p0, 1e-3), 1 - 1e-3)
  intercept_loc <- stats::qlogis(p0)

  priors <- c(
    set_prior("cauchy(0,2.5)", class = "b"),
    set_prior(sprintf("normal(%f, 2.5)", intercept_loc), class = "Intercept"),
    set_prior("exponential(0.2)", class = "sd"),
    set_prior("exponential(0.2)", class = "sdcar")
  )

  fit <- brm(
    presence ~ me(st_hr_total_pp_z, st_hr_total_pp_sd_z) +
      dist_nearest_private_green_z +
      (1 | grid_ID) + (1 | grid_ID:year) + (1 | code_2018) +
      car(W, gr = BARRI, type = "icar"),
    data = df,
    data2 = list(W = W_barri),
    prior = priors,
    family = bernoulli(link = "logit"),
    iter = iter,
    chains = nchains,
    cores = nchains,
    backend = "cmdstanr",
    threads = threading(threads_per_chain),
    control = list(adapt_delta = 0.97, max_treedepth = 12),
    save_pars = save_pars(all = TRUE),
    silent = 0
  )

  # The constants with which prepare_newdata_for_ma_model() puts new data on the scale of the fit.
  attr(fit, "ma_preprocess") <- list(
    fixed_asdm_se = stats::median(df$asdm_sampling_effort, na.rm = TRUE),
    off_mu = off_mu,
    st_mu = st_mu,
    st_sd = st_sd,
    dist_mu = dist_mu,
    dist_sd = dist_sd
  )

  fit
}


# BG Trap Main Model ####

#' Fit the BG trap (count) model, or one of the specifications it is compared with
#'
#' The final model is the one that the target
#' bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr fits (`use_me = TRUE`,
#' `effort_term = "quad_raw"`, `include_ma7 = FALSE`, `shape_eta = FALSE`, `zi_signal = TRUE`):
#' a zero-inflated negative binomial for the number of females in a collection, with
#'   count part (log link)   eta, the Mosquito Alert model's linear predictor at the trap,
#'                           averaged over the deployment and standardised, entered with
#'                           measurement error (`me()`, with eta's posterior standard deviation),
#'                           which carries the Mosquito Alert model's uncertainty into this
#'                           model; a quadratic in standardised trapping effort (days); and a
#'                           random intercept for each trap in each year;
#'   shape                   a constant (the overdispersion of the negative binomial);
#'   zero part (logit link)  an intercept and the standardised log of the citywide smart-trap
#'                           signal averaged over the deployment (see
#'                           R/bg_zero_inflation_functions.R).
#' The trap-year intercepts hold the level of each trap in each year; predictions are made
#' without them (`re_formula = NA` in bg_epred_latent_eta()). The other values of the arguments
#' switch parts of the model on and off for the comparison of specifications
#' (make_bg_eta_model_comparison()).
#'
#' @param bg_model_data One row per collection (make_bg_model_data()): females, trap_year,
#'   trapping_effort (days) and, as the options require, mean_ma_mean_eta with
#'   mean_ma_mean_eta_sd, MA_total_7d, st_hr_total_pp and st_hr_total_pp_deploy.
#' @param nchains,threads_per_chain,iter Number of chains, threads per chain and iterations per
#'   chain.
#' @param use_me Enter eta with measurement error (`me()`). FALSE enters it as a plain covariate
#'   (the "plug-in" form).
#' @param effort_term "offset" (a fixed offset, log(trapping_effort)) or "quad_raw" (linear and
#'   quadratic terms in standardised trapping effort).
#' @param include_eta Whether eta is in the count part.
#' @param include_ma7 Whether the off-season flag is in the count part (no Mosquito Alert report
#'   received citywide in the preceding seven days).
#' @param shape_eta Whether the shape is regressed on eta (only with `include_eta`).
#' @param include_st Whether the citywide smart-trap signal is a covariate of the count part.
#' @param zi_signal Whether the model is zero-inflated, with a zero probability that follows the
#'   log of the citywide smart-trap signal.
#' @return A brmsfit, with attributes that record the options and the standardising constants
#'   (`bg_ma_model_scalers`).
make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr = function(bg_model_data, nchains, threads_per_chain, iter, use_me = TRUE, effort_term = "offset", include_eta = TRUE, include_ma7 = TRUE, shape_eta = TRUE, include_st = FALSE, zi_signal = FALSE){
  # zi_signal (TRUE in the final model): a zero-inflated negative binomial whose zero probability
  # follows the log of the citywide smart-trap signal averaged over the deployment
  # (st_hr_total_pp_deploy; R/bg_zero_inflation_functions.R gives the reason and says what the
  # term leaves unchanged).
  zi_signal <- isTRUE(zi_signal)
  # include_st: add the citywide smart-trap signal (st_hr_total_pp, standardised) as a plain
  # covariate of the count part. Used by the comparison model that has the signal in place of
  # eta, which asks how much of eta's gain in ELPD is the citywide signal that eta is built on.
  include_st <- isTRUE(include_st)

  effort_term <- match.arg(effort_term, c("offset", "quad_raw"))
  include_eta <- isTRUE(include_eta)
  include_ma7 <- isTRUE(include_ma7)
  # shape_eta: whether the negative-binomial shape (dispersion) is regressed on eta too. When
  # FALSE the shape is a constant even if eta is in the mean. That is the final model: a shape
  # that depends on eta does not improve the fit (see make_bg_eta_model_comparison()), and a
  # constant overdispersion is the more parsimonious description.
  shape_eta <- isTRUE(shape_eta) && include_eta
  # me() applies only to the eta term. It is switched off when eta is left out, so that the
  # comparison models are the same specification with one part removed.
  use_me <- isTRUE(use_me) && include_eta
  this_data <- bg_model_data

  # Only real collections enter the fit: the zero-catch rows that the data preparation adds for
  # winter dates (`pseudo`) are left out.
  if ("pseudo" %in% names(this_data)) {
    this_data <- this_data %>% dplyr::filter(!.data$pseudo)
  }

  if (!"trapping_effort" %in% names(this_data)) {
    stop("make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(): bg_model_data must contain trapping_effort")
  }
  this_data$trapping_effort <- pmax(as.numeric(this_data$trapping_effort), 1e-3)

  req <- c("females", "trap_year")
  if (include_eta) req <- c(req, "mean_ma_mean_eta")
  if (include_ma7) req <- c(req, "MA_total_7d")
  if (include_st) req <- c(req, "st_hr_total_pp")
  miss <- setdiff(req, names(this_data))
  if (length(miss) > 0) {
    stop("make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(): missing required columns: ", paste(miss, collapse = ", "))
  }

  eta_mu <- NA_real_; eta_sd <- NA_real_
  if (include_eta) {
    eta <- as.numeric(this_data$mean_ma_mean_eta)
    if (!any(is.finite(eta))) {
      stop("make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(): mean_ma_mean_eta has no finite values")
    }

    eta_mu <- mean(eta, na.rm = TRUE)
    eta_sd <- stats::sd(eta, na.rm = TRUE)
    if (!is.finite(eta_mu)) eta_mu <- 0
    if (!is.finite(eta_sd) || eta_sd <= 0) eta_sd <- 1

    if ("mean_ma_mean_eta_sd" %in% names(this_data)) {
      eta_obs_sd <- as.numeric(this_data$mean_ma_mean_eta_sd)
    } else {
      eta_obs_sd <- rep(NA_real_, nrow(this_data))
    }
    fill_eta_sd <- suppressWarnings(stats::median(eta_obs_sd[is.finite(eta_obs_sd) & eta_obs_sd > 0], na.rm = TRUE))
    if (!is.finite(fill_eta_sd) || fill_eta_sd <= 0) fill_eta_sd <- 0.1
    eta_obs_sd <- dplyr::if_else(!is.finite(eta_obs_sd) | eta_obs_sd <= 0, fill_eta_sd, eta_obs_sd)

    this_data <- this_data %>%
      dplyr::mutate(
        mean_ma_eta_z = (.data$mean_ma_mean_eta - eta_mu) / eta_sd,
        mean_ma_eta_sd_z = pmax(eta_obs_sd / eta_sd, 1e-4)
      )
  }

  if (include_ma7) {
    # Manipulation-resistant citizen-science signal: a binary "zero MA reports in
    # the past 7 days" flag (the off-season on/off) in place of the raw 7-day report
    # count. A few motivated or fake reporters can inflate the raw count, whereas
    # the binary flag keeps the bulk of its predictive value and cannot be moved
    # that way (a flood of reports cannot flip a week that already has reports).
    this_data$MA_total_7d_zero <- as.numeric(dplyr::coalesce(this_data$MA_total_7d, 0) == 0)
  }

  # Effort: either a fixed log-offset, or an estimated quadratic in
  # raw effort-days (positive linear + negative quadratic -> catch rises then
  # saturates/declines as long deployments lose sample, e.g. ant predation).
  # The quadratic form fits markedly better by LOO (~10 ELPD over the offset).
  te_mu <- NA_real_; te_sd <- NA_real_
  if (effort_term == "quad_raw") {
    te <- pmax(as.numeric(this_data$trapping_effort), 1e-3)
    te_mu <- mean(te, na.rm = TRUE); te_sd <- stats::sd(te, na.rm = TRUE)
    if (!is.finite(te_mu)) te_mu <- 0
    if (!is.finite(te_sd) || te_sd <= 0) te_sd <- 1
    this_data$trapping_effort_z  <- (te - te_mu) / te_sd
    this_data$trapping_effort_z2 <- this_data$trapping_effort_z^2
  }

  st_mu <- NA_real_; st_sd <- NA_real_
  if (include_st) {
    stv <- as.numeric(this_data$st_hr_total_pp)
    st_mu <- mean(stv, na.rm = TRUE); st_sd <- stats::sd(stv, na.rm = TRUE)
    if (!is.finite(st_mu)) st_mu <- 0
    if (!is.finite(st_sd) || st_sd <= 0) st_sd <- 1
    this_data$st_z <- (stv - st_mu) / st_sd
    this_data <- this_data[is.finite(this_data$st_z), , drop = FALSE]
  }

  st_log_mu <- NA_real_; st_log_sd <- NA_real_
  if (zi_signal) {
    sig_col <- intersect(c("st_hr_total_pp_deploy", "st_hr_total_pp"), names(this_data))[1]
    if (is.na(sig_col)) stop("make_bg_ma_model_..._cmdstanr(): zi_signal = TRUE needs st_hr_total_pp_deploy (or st_hr_total_pp) in bg_model_data")
    if (sig_col != "st_hr_total_pp_deploy") message("BG model: st_hr_total_pp_deploy not found; the zero part uses the END-DATE signal")
    st_log <- log(pmax(as.numeric(this_data[[sig_col]]), 1e-3))
    st_log_mu <- mean(st_log, na.rm = TRUE); st_log_sd <- stats::sd(st_log, na.rm = TRUE)
    if (!is.finite(st_log_sd) || st_log_sd <= 0) st_log_sd <- 1
    this_data$st_log_z <- (st_log - st_log_mu) / st_log_sd
    n_drop <- sum(!is.finite(this_data$st_log_z))
    if (n_drop) { warning(sprintf("BG model: %d collection(s) dropped for a missing citywide signal", n_drop), call. = FALSE)
      this_data <- this_data[is.finite(this_data$st_log_z), , drop = FALSE] }
  }

  these_priors <- c(
    prior(student_t(3, 0, 2.5), class = Intercept),
    prior(normal(log(2), 0.5), class = Intercept, dpar = "shape"),
    prior(exponential(2), class = sd)
  )
  if (zi_signal) these_priors <- c(these_priors, prior(normal(0, 1.5), class = b, dpar = "zi"))
  # Population-level slope prior only when at least one fixed covariate is in mu.
  if (include_eta || include_ma7 || include_st || effort_term == "quad_raw") {
    these_priors <- c(these_priors, prior(normal(0, 0.7), class = b))
  }
  # Shape is regressed on the local MA probability (eta) only when shape_eta is
  # on, so it needs a slope prior only then.
  if (shape_eta) {
    these_priors <- c(these_priors, prior(normal(0, 0.5), class = b, dpar = "shape"))
  }
  if (use_me) {
    these_priors <- c(
      these_priors,
      prior(normal(0, 0.7), class = meanme),
      prior(normal(0, 0.7), class = sdme)
    )
  }

  eta_term <- if (use_me) "me(mean_ma_eta_z, mean_ma_eta_sd_z)" else "mean_ma_eta_z"
  mu_terms <- character(0)
  if (include_eta) mu_terms <- c(mu_terms, eta_term)
  mu_terms <- c(mu_terms, "(1 | trap_year)")
  if (include_ma7) mu_terms <- c(mu_terms, "MA_total_7d_zero")
  if (include_st) mu_terms <- c(mu_terms, "st_z")
  effort_str <- if (effort_term == "quad_raw") "trapping_effort_z + trapping_effort_z2" else "offset(log(trapping_effort))"
  mu_terms <- c(mu_terms, effort_str)

  # Dispersion (shape): a constant intercept in the final model (shape_eta off).
  # With shape_eta on it is driven by the same uncertainty-propagating local MA
  # probability (eta) as the mean; this form is the nested comparator that tests
  # whether a dispersion-on-eta term improves the fit.
  shape_rhs <- if (shape_eta) eta_term else "1"
  bform <- bf(
    stats::as.formula(paste0("females ~ ", paste(mu_terms, collapse = " + "))),
    stats::as.formula(paste0("shape ~ ", shape_rhs))
  )
  if (zi_signal) bform <- bform + brms::lf(zi ~ st_log_z)
  if (use_me) {
    bform <- bform + brms::set_mecor(FALSE)
  }

  fit <- brm(
    bform,
    data = this_data,
    family = if (zi_signal) zero_inflated_negbinomial() else negbinomial(),
    prior = these_priors,
    iter = iter,
    chains = nchains,
    cores = nchains,
    backend = "cmdstanr",
    threads = threading(threads_per_chain),
    control = list(adapt_delta = 0.97),
    silent = 0,
    save_pars = save_pars(all = TRUE, latent = use_me)
  )

  attr(fit, "bg_ma_model_use_me") <- use_me
  attr(fit, "bg_ma_model_effort_term") <- effort_term
  attr(fit, "bg_ma_model_include_eta") <- include_eta
  attr(fit, "bg_ma_model_include_ma7") <- include_ma7
  # Scalers used by prepare_newdata_for_bg_model() to z-score new data. The
  # off-season term is the binary MA_total_7d_zero flag and needs no scaler.
  attr(fit, "bg_ma_model_scalers") <- list(
    mean_ma_eta = list(mean = eta_mu, sd = eta_sd),
    trapping_effort = list(mean = te_mu, sd = te_sd),
    st = list(mean = st_mu, sd = st_sd),
    st_log = list(mean = st_log_mu, sd = st_log_sd)
  )
  attr(fit, "bg_ma_model_include_st") <- include_st
  attr(fit, "bg_ma_model_zi_signal") <- zi_signal

  fit
}


#' Assemble the eta/quad BG model-comparison table
#'
#' Builds a tidy LOO comparison of the final BG count model and its comparators,
#' all sharing the eta (local MA probability, i.e. the MA model's full point-day
#' prediction, not a spatial-only quantity) + quadratic-effort specification on
#' the same data. The rows decompose eta's contribution and support two choices
#' of specification: that dispersion-on-eta (shape~eta) adds nothing over a
#' constant NB shape, and that eta, which can be forecast, beats an off-season
#' flag built from the raw Mosquito Alert reports.
#'
#' @param loo_full,loo_nomamod,loo_etaonly,loo_noma `loo` objects for the four
#'   models (full = me(eta) + effort, constant shape [the final model]; etaonly =
#'   full but with shape~me(eta); nomamod = offseason flag instead of eta; noma =
#'   effort only).
#' @param r2_full,r2_nomamod,r2_etaonly,r2_noma `bayes_R2()` matrices/objects.
#' @param loo_plugin,loo_stonly,loo_nozi Optional `loo` objects of three further models: plugin = the
#'   local MA probability as a plain covariate (no measurement-error term); stonly = the citywide
#'   smart-trap signal in place of the MA probability; nozi = the plug-in model without zero inflation.
#' @param r2_plugin,r2_stonly,r2_nozi Their `bayes_R2()` results.
#' @param zi TRUE when every model but `nozi` is zero-inflated, with the zero probability following
#'   the log citywide smart-trap signal (the article's models); it sets the terms and labels of the table.
#' @return A data.frame ordered best-to-worst by ELPD with columns
#'   model, terms, elpd_loo, se_elpd_loo, elpd_diff, se_diff, bayes_R2.
make_bg_eta_model_comparison = function(loo_full, loo_nomamod, loo_etaonly, loo_noma,
                                        r2_full, r2_nomamod, r2_etaonly, r2_noma,
                                        loo_plugin = NULL, loo_stonly = NULL,
                                        r2_plugin = NULL, r2_stonly = NULL,
                                        loo_nozi = NULL, r2_nozi = NULL, zi = FALSE){
  # zi = TRUE: every rung but `nozi` is a zero-inflated negative binomial whose zero
  # probability follows the log citywide smart-trap signal, and only `full` carries the
  # measurement-error term (the shape ~ eta rung is in plug-in form). Labels follow.
  loos <- list(
    full     = loo_full,
    etaonly  = loo_etaonly,
    nomamod  = loo_nomamod,
    noma     = loo_noma
  )
  if (!is.null(loo_nozi)) loos$nozi <- loo_nozi
  # Two further rungs. plugin: the same eta covariate without the
  # measurement-error term (within a trap-year the eta draws correlate 0.997, so
  # me() fits an independent latent per row and chases each count). stonly: the
  # citywide ST signal in place of eta, to show how much of the "MA gain" is the
  # signal eta is built on.
  if (!is.null(loo_plugin)) loos$plugin <- loo_plugin
  if (!is.null(loo_stonly)) loos$stonly <- loo_stonly
  terms <- c(
    full    = "me(eta) + quad effort; shape~1",
    etaonly = "me(eta) + quad effort; shape~me(eta)",
    nomamod = "MA_total_7d_zero + quad effort; shape~1",
    noma    = "quad effort only; shape~1",
    plugin  = "eta as plain covariate (no me) + quad effort; shape~1",
    stonly  = "citywide ST signal + quad effort; shape~1"
  )
  labels <- c(
    full    = "Final (local MA probability, constant shape)",
    etaonly = "+ dispersion on MA probability (shape ~ eta)",
    nomamod = "Offseason flag instead of MA probability",
    noma    = "No MA signal (effort only)",
    plugin  = "Plug-in local MA probability (no measurement-error term)",
    stonly  = "Citywide smart-trap signal instead of MA probability"
  )
  if (isTRUE(zi)) {
    zt <- "; zi ~ log citywide signal"
    terms <- c(
      full    = paste0("me(eta) + quad effort; shape~1", zt),
      plugin  = paste0("eta as plain covariate (no me) + quad effort; shape~1", zt),
      etaonly = paste0("eta as plain covariate + quad effort; shape~eta", zt),
      stonly  = paste0("citywide ST signal + quad effort; shape~1", zt),
      nomamod = paste0("MA_total_7d_zero + quad effort; shape~1", zt),
      noma    = paste0("quad effort only; shape~1", zt),
      nozi    = "eta as plain covariate + quad effort; shape~1; no zero inflation"
    )
    labels <- c(
      full    = "Final (zero-inflated; local MA probability with measurement error)",
      plugin  = "Plug-in local MA probability (no measurement-error term)",
      etaonly = "Plug-in + dispersion on MA probability (shape ~ eta)",
      stonly  = "Citywide smart-trap signal instead of MA probability",
      nomamod = "Offseason flag instead of MA probability",
      noma    = "No MA signal in the count part (effort only)",
      nozi    = "Plug-in without zero inflation (negative binomial)"
    )
  }
  r2s <- list(full = r2_full, nomamod = r2_nomamod, etaonly = r2_etaonly, noma = r2_noma,
              plugin = r2_plugin, stonly = r2_stonly, nozi = r2_nozi)
  r2_mean <- function(x) {
    if (is.null(x)) return(NA_real_)
    v <- if (is.matrix(x)) x[, "Estimate"] else x
    suppressWarnings(mean(as.numeric(v), na.rm = TRUE))
  }

  cmp <- loo::loo_compare(loos)            # rownames = model keys, best first
  keys <- rownames(cmp)
  elpd_loo <- vapply(keys, function(k) loos[[k]]$estimates["elpd_loo", "Estimate"], numeric(1))
  se_elpd  <- vapply(keys, function(k) loos[[k]]$estimates["elpd_loo", "SE"], numeric(1))

  out <- data.frame(
    model       = unname(labels[keys]),
    terms       = unname(terms[keys]),
    elpd_loo    = unname(elpd_loo),
    se_elpd_loo = unname(se_elpd),
    elpd_diff   = unname(cmp[, "elpd_diff"]),
    se_diff     = unname(cmp[, "se_diff"]),
    bayes_R2    = vapply(keys, function(k) r2_mean(r2s[[k]]), numeric(1)),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

