# ============================================================================
# The count model's zero-inflation part.
# ----------------------------------------------------------------------------
# With all collections in the data, zero catches included, a plain negative-binomial
# count model predicts the December-March catch 23 times too high at the training
# rows and produces 46% zero catches where 94% are observed: one slope maps the
# presence model's predictor (place + time) to counts, and the seasonal swing of
# that predictor is too small for the seasonal swing of catches. Among the
# main candidates compared (scripts/bg_offseason_candidates.R),
# a zero-inflated negative binomial whose zero probability follows the log of the
# citywide smart-trap signal is ahead by 140 ELPD (SE 19) and reproduces the zero share in
# every season (0.84 / 0.57 / 0.23 against 0.94 / 0.58 / 0.22 observed).
#
# The zero part depends on the date only, never on the local predictor, so
#   E[count] = (1 - zi(date)) * mu(eta, effort)
# and the exact propagation of the presence model's draws on every count path
# (bg_epred_latent_eta(): E = E_ref * exp(b * delta)) holds unchanged.
#
# Training rows use the mean of the daily signal over the deployment (the window
# the eta covariate is averaged over); prediction rows use the day's signal. The
# fit carries the daily signal it was trained against (set_bg_st_signal()), so a
# prediction frame needs only a `date`; frames for dates outside that record (a
# forecast) must bring the signal themselves in `st_hr_total_pp`.
# ============================================================================

#' Mean of the daily citywide smart-trap signal over each deployment.
#' The window is the one make_ma_bg_preds_sds() averages eta over: end - floor(effort) .. end, inclusive.
#' @param end_date Collection (end) dates.
#' @param effort Trapping effort in days.
#' @param daily data.frame(date, st_hr_total_pp) (or the pipeline's daily citywide prediction table).
#' @return numeric vector; NA where no day of the window has a signal.
bg_deployment_mean_signal <- function(end_date, effort, daily) {
  d <- .bg_daily_signal_table(daily)
  end_date <- as.Date(end_date); eff <- suppressWarnings(floor(as.numeric(effort))); eff[!is.finite(eff) | eff < 0] <- 0
  grid <- data.table::data.table(date = seq(min(d$date), max(d$date), by = "day"))
  grid[, s := d$st_hr_total_pp[match(date, d$date)]]
  ok <- is.finite(grid$s); cs <- c(0, cumsum(ifelse(ok, grid$s, 0))); cn <- c(0, cumsum(ok))
  lo <- pmax(as.integer(end_date - eff - min(grid$date)) + 1L, 1L); hi <- pmin(as.integer(end_date - min(grid$date)) + 1L, nrow(grid))
  out <- rep(NA_real_, length(end_date)); v <- is.finite(lo) & is.finite(hi) & hi >= lo & hi >= 1L
  n <- cn[hi[v] + 1L] - cn[lo[v]]; tot <- cs[hi[v] + 1L] - cs[lo[v]]
  out[v] <- ifelse(n > 0, tot / n, NA_real_)
  out
}

# daily table -> data.table(date, st_hr_total_pp), whichever of the pipeline's column names it carries
.bg_daily_signal_table <- function(daily) {
  d <- data.table::as.data.table(daily)
  if (!"st_hr_total_pp" %in% names(d)) {
    col <- intersect(c("st_daily_total", "st_daily_total_pp"), names(d))[1]
    if (is.na(col)) stop("bg daily signal: no st_hr_total_pp / st_daily_total column")
    d[, st_hr_total_pp := get(col)]
  }
  d <- d[, .(date = as.Date(date), st_hr_total_pp = as.numeric(st_hr_total_pp))]
  d <- d[is.finite(st_hr_total_pp)]; data.table::setkey(d, date); unique(d, by = "date")
}

#' Does this count fit have the signal-driven zero-inflation part?
bg_model_has_zi_signal <- function(bg_ma_model) isTRUE(attr(bg_ma_model, "bg_ma_model_zi_signal", exact = TRUE))

#' Attach the daily citywide signal a count fit predicts against (the alias target BG_MODEL_MAIN
#' does this next to the clamp), so that prediction frames need only a `date`.
set_bg_st_signal <- function(bg_ma_model, daily) {
  if (!bg_model_has_zi_signal(bg_ma_model) || is.null(daily)) return(bg_ma_model)
  attr(bg_ma_model, "bg_st_daily") <- as.data.frame(.bg_daily_signal_table(daily))
  bg_ma_model
}

#' The standardised log signal for a prediction frame (called by prepare_newdata_for_bg_model()).
#' Order of precedence: an `st_log_z` column already there; a signal column the frame brings
#' (`st_hr_total_pp_deploy`, then `st_hr_total_pp`); the fit's own daily record, by `date`.
#' Nothing is filled in silently: a row without a signal is an error.
bg_newdata_st_log_z <- function(bg_ma_model, newdata) {
  nd <- newdata
  if ("st_log_z" %in% names(nd) && all(is.finite(nd$st_log_z))) return(nd$st_log_z)
  sc <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)$st_log
  if (is.null(sc)) stop("bg zero inflation: the fit carries no st_log scaler")
  sig <- rep(NA_real_, nrow(nd))
  for (col in intersect(c("st_hr_total_pp_deploy", "st_hr_total_pp"), names(nd))) {
    v <- as.numeric(nd[[col]]); use <- !is.finite(sig) & is.finite(v); sig[use] <- v[use] }
  if (anyNA(sig) && "date" %in% names(nd)) {
    lk <- attr(bg_ma_model, "bg_st_daily", exact = TRUE)
    if (!is.null(lk)) { m <- match(as.Date(nd$date), as.Date(lk$date)); use <- !is.finite(sig) & !is.na(m); sig[use] <- lk$st_hr_total_pp[m[use]] }
  }
  if (anyNA(sig)) stop(sprintf(paste0(
    "bg zero inflation: %d of %d prediction rows have no citywide smart-trap signal. Supply `st_hr_total_pp` (a forecast ",
    "must bring its own signal) or a `date` inside the record attached by set_bg_st_signal()%s."), sum(is.na(sig)), length(sig),
    if ("date" %in% names(nd)) sprintf(" (dates %s to %s)", format(min(as.Date(nd$date)[is.na(sig)])), format(max(as.Date(nd$date)[is.na(sig)]))) else ""))
  (log(pmax(sig, 1e-3)) - sc$mean) / sc$sd
}

#' Reference value of the standardised log signal for conditional effects ("mean": the training
#' mean, z = 0) and for the clamp's cap ("max": the training maximum, where zero inflation is
#' smallest, so that the cap is an upper bound of every predicted count).
bg_ref_st_log_z <- function(bg_ma_model, which = c("mean", "max")) {
  which <- match.arg(which)
  if (which == "mean") return(0)
  z <- bg_ma_model$data$st_log_z; max(z[is.finite(z)])
}
