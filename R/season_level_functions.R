# ============================================================================
# Year levels of the BG catches, for the article's two retrospective series.
#
# No year-specific level enters a prediction: the smart-trap signal has no year level, the presence
# model's year effect is left out, and the count model's trap-year intercepts are set to zero (a typical
# trap-year). The predicted seasons therefore differ in size only through the weather.
#
# The two retrospective series of the article (the citywide series
# and the neighbourhood series) show each year's level as the BG catches support it. The level is the year
# effect of the count model refitted with a year effect and a trap effect beside its trap-year intercepts
# (make_bg_year_effect_model(); target BG_MODEL_YEAR_EFFECTS). The main count model has trap-year
# intercepts only, in which a year's level is mixed with the levels of the traps that happened to run in it
# (36 of the 61 traps ran in one year only, all 19 of 2018; 2024 and 2025 have 5 and 8 traps, mostly
# high-catch sites); the refit separates the two and pools the years.
#
# Every prediction is that of the main model: adding the two terms does not move its other parameters
# (scripts/hindsight_series_numbers.R prints the comparison of the two fits). The
# nowcast, the forecasts, the maps, the risk zones and the season dates carry no year level.
#
# A year without BG collections (2019, 2026) is a typical year (level 0, the nowcast's level) with the
# uncertainty of a new year's effect: its level is unknown, not estimated.
#
# The series are stored as daily summaries (mean, 5% and 95% quantiles), not draws, so the level is applied to
# the summaries: the mean is multiplied by exp(level), and the half-width of the 90% band on the log scale
# is combined in quadrature with that of the level (independence assumed).
# ============================================================================

#' The count model refitted with a year effect and a trap effect beside its trap-year intercepts.
#'
#' `update()` of the main fit: same data, family, priors and sampler settings; the formula gains
#' `(1 | year) + (1 | trap)`, with `year` and `trap` read off the trap-year labels (the trap name followed by the
#' four-digit year). Used only for the year levels of the retrospective series; no prediction is made with it.
#' @param bg_model The main count model (brms), grouping factor `trap_year`.
#' @param iter,chains,seed Sampler settings (for the article's model: 4 chains of 4,000 iterations).
#' @return A brmsfit.
make_bg_year_effect_model <- function(bg_model, iter = 4000L, chains = 4L, seed = 1L) {
  d <- as.data.frame(bg_model$data); ty <- as.character(d$trap_year)
  yr <- suppressWarnings(as.integer(substr(ty, nchar(ty) - 3L, nchar(ty))))
  if (anyNA(yr)) stop("make_bg_year_effect_model(): a trap-year label does not end in a four-digit year")
  d$year <- factor(yr); d$trap <- substr(ty, 1L, nchar(ty) - 4L)
  stats::update(bg_model, formula. = ~ . + (1 | year) + (1 | trap), newdata = d, iter = iter, chains = chains,
                cores = chains, seed = seed, refresh = 0)
}

#' Year levels from posterior draws of a year effect.
#' @param year_draws Matrix [draw, year] of the year effects, column names the years with data.
#' @param sd_draws Vector, one per draw: the standard deviation of the year effect.
#' @param years Years for which a level is returned (default: the years with data). A year without data gets
#'   level 0 (a typical year) and the spread of a new year's effect, N(0, sd) with `sd` drawn from `sd_draws`.
#' @param seed Seed of the draws for the years without data.
#' @return data.table(year, measured, level, level_sd, factor = exp(level), factor_lo, factor_hi): posterior
#'   mean and sd on the log scale and the 90% interval of the factor.
year_levels_from_year_effect_draws <- function(year_draws, sd_draws, years = NULL, seed = 1L) {
  obs <- suppressWarnings(as.integer(colnames(year_draws)))
  if (anyNA(obs) || !length(obs)) stop("year_levels_from_year_effect_draws(): year_draws needs the years as column names")
  stopifnot(length(sd_draws) == nrow(year_draws))
  years <- if (is.null(years)) obs else sort(unique(as.integer(years)))
  set.seed(seed)
  out <- data.table::rbindlist(lapply(years, function(y) {
    m <- match(y, obs)
    s <- if (!is.na(m)) year_draws[, m] else stats::rnorm(length(sd_draws)) * sd_draws
    data.table::data.table(year = y, measured = !is.na(m), level = if (!is.na(m)) mean(s) else 0, level_sd = stats::sd(s),
                           factor_lo = exp(stats::quantile(s, 0.05, names = FALSE)), factor_hi = exp(stats::quantile(s, 0.95, names = FALSE)))
  }))
  out[, factor := exp(level)]
  data.table::setcolorder(out, c("year", "measured", "level", "level_sd", "factor", "factor_lo", "factor_hi"))
  out[]
}

#' The year levels of the BG catches (target `bg_year_levels`), from the refitted count model.
#' @param year_model make_bg_year_effect_model() output.
#' @inheritParams year_levels_from_year_effect_draws
#' @return year_levels_from_year_effect_draws() output with `n_traps` and `n_recurring` (traps that also ran in
#'   another year) for each year.
make_bg_year_levels <- function(year_model, years = 2018:2026, seed = 1L) {
  dm <- unclass(posterior::as_draws_matrix(year_model, variable = c("^r_year\\[.*,Intercept\\]$", "^sd_year__Intercept$"), regex = TRUE))
  yc <- grep("^r_year\\[", colnames(dm)); yd <- dm[, yc, drop = FALSE]
  colnames(yd) <- sub("^r_year\\[(.*),Intercept\\]$", "\\1", colnames(yd))
  out <- year_levels_from_year_effect_draws(yd, as.numeric(dm[, "sd_year__Intercept"]), years = years, seed = seed)
  k <- unique(data.table::data.table(trap = as.character(year_model$data$trap), year = as.integer(as.character(year_model$data$year))))
  rec <- k[, .N, by = trap][N > 1L, trap]
  n <- k[, list(n_traps = .N, n_recurring = sum(trap %in% rec)), by = year]
  out <- merge(out, n, by = "year", all.x = TRUE)
  out[is.na(n_traps), `:=`(n_traps = 0L, n_recurring = 0L)]
  data.table::setcolorder(out, c("year", "n_traps", "n_recurring", "measured", "level", "level_sd", "factor", "factor_lo", "factor_hi"))
  out[]
}

#' Apply the year levels to a stored daily series of expected counts (summaries, not draws).
#'
#' The mean is multiplied by exp(level). The 90% band keeps its centre on the log scale, moved by the level,
#' and its half-width is combined in quadrature with that of the level (qnorm(0.95) * level_sd). The
#' unadjusted columns are kept with the suffix `_base`.
#' @param series data.table with `date`, `bg_count_mean`, `bg_count_ci90ll`, `bg_count_ci90ul` (and any other
#'   column, left as it is; `bg_count_sd` is scaled by exp(level) and does not hold the level's uncertainty).
#' @param levels make_bg_year_levels() output; every year of `series` must have a row.
#' @return `series` in the same row order, with the adjusted columns, `year_level`, `year_level_sd` and
#'   `year_level_measured`.
apply_bg_year_levels <- function(series, levels) {
  d <- data.table::copy(data.table::as.data.table(series)); lv <- data.table::as.data.table(levels)
  yr <- as.integer(format(as.Date(d$date), "%Y")); m <- match(yr, lv$year)
  if (anyNA(m)) stop("apply_bg_year_levels(): no level for year(s) ", paste(sort(unique(yr[is.na(m)])), collapse = ", "))
  L <- lv$level[m]; S <- lv$level_sd[m]; z <- stats::qnorm(0.95)
  mean0 <- d$bg_count_mean; lo0 <- d$bg_count_ci90ll; hi0 <- d$bg_count_ci90ul
  ok <- is.finite(lo0) & is.finite(hi0) & lo0 > 0 & hi0 > 0
  ctr <- ifelse(ok, (log(lo0) + log(hi0)) / 2, log(mean0)); half <- ifelse(ok, (log(hi0) - log(lo0)) / 2, 0)
  half1 <- sqrt(half^2 + (z * S)^2)
  d[, `:=`(bg_count_mean_base = mean0, bg_count_ci90ll_base = lo0, bg_count_ci90ul_base = hi0)]
  d[, `:=`(bg_count_mean = mean0 * exp(L), bg_count_ci90ll = exp(ctr + L - half1), bg_count_ci90ul = exp(ctr + L + half1),
           year_level = L, year_level_sd = S, year_level_measured = lv$measured[m])]
  if ("bg_count_sd" %in% names(d)) d[, bg_count_sd := bg_count_sd * exp(L)]
  d[]
}
