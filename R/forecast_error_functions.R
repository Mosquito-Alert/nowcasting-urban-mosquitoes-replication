# ============================================================================
# Forecast errors of the backtest, beside what the record of earlier seasons would have said
#
# Every number comes from the backtest, the forecasts of past seasons (forecast_vs_best_estimate; the whole
# chain refit at each cutoff, R/season_count_functions.R). For each cutoff the forecast is scored on four quantities against
# the best estimate (all models fit on all data, observed weather, the same representative points):
#   - the season's magnitude: mean expected catch over the days the forecast covers, as a ratio to the best estimate;
#   - the start, peak and end of the season (season_boundaries_count(), scored as issued).
# "The days the forecast covers" are the 180 days of the seasonal weather forecast (to 30 November at the latest):
# the stored trajectories continue to 30 November on a climatology of the smart-trap signal, which is not a
# forecast and is neither scored nor counted in the magnitude (horizon_days = NULL scores the whole trajectory).
# Three series: the forecast under the SEAS5 ensemble-mean weather ("operational"), the same refit chains under
# the weather that occurred ("perfect": what remains is not the weather forecast's doing), and the benchmark of
# earlier seasons ("calendar"): the median over the seasons before the forecast year (from 2018, taken from
# their best estimates) of the same quantity, i.e. the median date of the event, or the median level over the
# same dates. A forecast that does not beat that benchmark adds nothing to what the past record already says.
# ============================================================================

#' Day of a common (non-leap) year, so that dates of different years can be compared and their median taken.
.doy365 <- function(d) {
  d <- as.Date(d); y <- as.integer(format(d, "%Y")); j <- as.integer(format(d, "%j"))
  leap <- (y %% 4L == 0L & y %% 100L != 0L) | y %% 400L == 0L
  j - as.integer(leap & format(d, "%m") > "02")
}

#' Timing and magnitude errors of the backtest's forecasts, with the benchmark of earlier seasons.
#' @param fvbe the backtest object (list with `reference`, `forecasts`, `meta`).
#' @param amp_frac,smooth_days,gap_days the season rule, passed to season_boundaries_count(): the threshold as a
#'   fraction of the way from the year's floor to its peak, the length in days of the centred moving average, and
#'   the longest gap in days that is merged into a run above the threshold.
#' @param until last day of the magnitude window, "mm-dd" (the end of the stored trajectories).
#' @param horizon_days days covered by the weather forecast behind each cutoff (see season_boundaries_count()).
#' @param years forecast years to score (NULL: every year with forecasts).
#' @return list(timing, timing_by_cutoff, magnitude, magnitude_by_cutoff, observed, settings). `timing`: one row
#'   per scored (year, cutoff_month, event, series) with err_days (forecast minus observed; + = late);
#'   `magnitude`: one row per (year, cutoff_month, series) with ratio (forecast over best estimate; the season in
#'   progress is left out); the *_by_cutoff tables give n, the mean absolute error and bias in days, or the
#'   geometric-mean fold error (exp of the mean absolute log ratio) and geometric-mean ratio. series is
#'   "operational", "perfect" or "calendar".
backtest_forecast_errors <- function(fvbe, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, until = "11-30",
                                     horizon_days = 180L, years = NULL) {
  b_op <- season_boundaries_count(fvbe, amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days, line = "operational", horizon_days = horizon_days)
  has_perfect <- "line" %in% names(fvbe$forecasts) && any(fvbe$forecasts$line == "perfect")
  b_pf <- if (has_perfect) season_boundaries_count(fvbe, amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days, line = "perfect", horizon_days = horizon_days) else NULL
  if (!is.null(years)) { b_op$forecasts <- b_op$forecasts[b_op$forecasts$year %in% years]; if (!is.null(b_pf)) b_pf$forecasts <- b_pf$forecasts[b_pf$forecasts$year %in% years] }
  obs <- data.table::copy(b_op$observed)
  ## ---- timing ----
  long <- function(b, tag) { f <- data.table::as.data.table(b$forecasts)
    data.table::rbindlist(lapply(c("start", "peak", "end"), function(ev) {
      k <- f[[paste0(ev, "_scored")]] %in% TRUE
      data.table::data.table(year = f$year[k], cutoff_month = f$cutoff_month[k], event = ev, observed = f[[paste0("obs_", ev)]][k],
                             forecast = f[[paste0("fc_", ev)]][k], err_days = as.numeric(f[[paste0(ev, "_err_days")]][k]), series = tag) })) }
  timing <- long(b_op, "operational"); if (!is.null(b_pf)) timing <- rbind(timing, long(b_pf, "perfect"))
  od <- data.frame(year = obs$year, start = .doy365(obs$obs_start), peak = .doy365(obs$obs_peak), end = .doy365(obs$obs_end))
  cal <- timing[series == "operational"]
  cal$benchmark_doy <- vapply(seq_len(nrow(cal)), function(i) { x <- od[[cal$event[i]]][od$year < cal$year[i]]; x <- x[!is.na(x)]
    if (length(x)) stats::median(x) else NA_real_ }, numeric(1))
  cal$n_prior <- vapply(seq_len(nrow(cal)), function(i) sum(!is.na(od[[cal$event[i]]][od$year < cal$year[i]])), integer(1))
  cal[, `:=`(err_days = benchmark_doy - .doy365(observed), forecast = as.Date(NA), series = "calendar")]
  timing[, `:=`(benchmark_doy = NA_real_, n_prior = NA_integer_)]
  timing <- rbind(timing, cal[, names(timing), with = FALSE])
  data.table::setorder(timing, event, series, year, cutoff_month)
  timing_by <- timing[, list(n = sum(!is.na(err_days)), n_missing = sum(is.na(err_days)), mae = mean(abs(err_days), na.rm = TRUE),
                             bias = mean(err_days, na.rm = TRUE)), by = list(event, series, cutoff_month)][order(event, cutoff_month, series)]
  ## ---- magnitude ----
  ref <- data.table::as.data.table(fvbe$reference)[, list(date = as.Date(date), v = bg_val, year = as.integer(year))]
  fc <- data.table::as.data.table(fvbe$forecasts); if (!"line" %in% names(fc)) fc[, line := "operational"]
  fc <- fc[, list(date = as.Date(date), v = bg_val, year = as.integer(year), cutoff_month = as.integer(cutoff_month), line)]
  ref[, mmdd := format(date, "%m-%d")]
  last_day <- ref[, list(last = max(date)), by = year]
  complete <- last_day$year[last_day$last >= as.Date(sprintf("%d-%s", last_day$year, until))]
  if (!is.null(years)) fc <- fc[fc$year %in% years]
  mag <- data.table::rbindlist(lapply(split(fc[fc$year %in% complete], by = c("year", "cutoff_month", "line")), function(g) {
    yy <- g$year[1]; cm <- g$cutoff_month[1]
    from <- as.Date(sprintf("%d-%02d-01", yy, cm)); to <- min(max(g$date), as.Date(sprintf("%d-%s", yy, until)))
    if (!is.null(horizon_days)) to <- min(to, from + as.integer(horizon_days) - 1L)
    gw <- g[g$date >= from & g$date <= to]; rw <- ref[ref$year == yy & ref$date >= from & ref$date <= to]
    if (!nrow(gw) || !nrow(rw) || mean(rw$v) <= 0) return(NULL)
    w <- format(c(from, to), "%m-%d")
    pr <- ref[ref$year < yy & ref$year %in% complete & ref$mmdd >= w[1] & ref$mmdd <= w[2], list(m = mean(v)), by = year]
    data.table::data.table(year = yy, cutoff_month = cm, series = g$line[1], from = from, to = to, forecast_mean = mean(gw$v),
                           observed_mean = mean(rw$v), ratio = mean(gw$v) / mean(rw$v),
                           benchmark_mean = if (nrow(pr)) stats::median(pr$m) else NA_real_, n_prior = nrow(pr))
  }))
  if (nrow(mag)) {
    clim <- mag[series == "operational" & is.finite(benchmark_mean)]
    clim[, `:=`(series = "calendar", forecast_mean = benchmark_mean, ratio = benchmark_mean / observed_mean)]
    mag <- rbind(mag, clim); data.table::setorder(mag, series, year, cutoff_month)
  }
  mag_by <- if (nrow(mag)) mag[is.finite(ratio) & ratio > 0, list(n = .N, fold_error = exp(mean(abs(log(ratio)))), gm_ratio = exp(mean(log(ratio))),
                                  min_ratio = min(ratio), max_ratio = max(ratio)), by = list(series, cutoff_month)][order(cutoff_month, series)] else NULL
  list(timing = timing, timing_by_cutoff = timing_by, magnitude = mag, magnitude_by_cutoff = mag_by, observed = obs,
       settings = list(amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days, until = until, horizon_days = horizon_days,
                       years = sort(unique(timing$year)),
                       built = fvbe$meta$built, n_members = fvbe$meta$n_members, n_rep_points = fvbe$meta$n_rep_points))
}

#' Supplementary figure: the backtest's forecast errors by cutoff, for the season's magnitude (A) and for its start,
#' peak and end (B-D), each beside the same refits under the weather that occurred and the benchmark of earlier
#' seasons. Points are seasons; lines join the geometric-mean ratio (A) or the mean signed error (B-D) where at
#' least `min_n` seasons are scored.
#' @param err backtest_forecast_errors() output.
#' @param path_to_article_plots folder the figure is written to (the file name is pasted onto it).
#' @param file name of the PNG file.
#' @param min_n least number of seasons scored at a cutoff for the line to pass through it.
#' @return Path to the saved PNG.
make_forecast_error_fig <- function(err, path_to_article_plots, file = "forecast_errors_by_cutoff.png", min_n = 3L) {
  lab <- c(operational = "Forecast (seasonal forecast weather)", perfect = "Same models, weather that occurred",
           calendar = "Benchmark: median of the earlier seasons")
  cols <- stats::setNames(c("#B8562F", "#3B6E9A", "grey35"), lab); off <- c(operational = -0.22, perfect = 0, calendar = 0.22)
  prep <- function(d) { d <- data.table::copy(d); d[, x := cutoff_month + off[series]]; d[, Series := factor(lab[series], levels = lab)]; d }
  cuts <- sort(unique(err$timing$cutoff_month)); if (!is.null(err$magnitude) && nrow(err$magnitude)) cuts <- sort(unique(c(cuts, err$magnitude$cutoff_month)))
  th <- ggplot2::theme_bw(base_size = 12) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "none")
  xs <- ggplot2::scale_x_continuous(breaks = cuts, labels = paste("1", month.abb[cuts]), limits = range(cuts) + c(-0.6, 0.6))
  sc <- ggplot2::scale_colour_manual(values = cols, name = NULL, drop = FALSE)
  base <- function(d, db, yv, yb, zero) ggplot2::ggplot(d, ggplot2::aes(x, .data[[yv]], colour = Series)) +
    ggplot2::geom_hline(yintercept = zero, linetype = 2, colour = "grey50") +
    ggplot2::geom_point(alpha = 0.4, size = 1.9) +
    ggplot2::geom_line(data = db, ggplot2::aes(x, .data[[yb]]), linewidth = 0.9) + ggplot2::geom_point(data = db, ggplot2::aes(x, .data[[yb]]), size = 2.6) +
    ggplot2::facet_wrap(~ panel) + sc + xs + th
  ## A: magnitude
  m <- prep(err$magnitude[is.finite(ratio) & ratio > 0]); mb <- prep(err$magnitude_by_cutoff[n >= min_n])
  ptitle <- "Magnitude over the days forecast"; m[, panel := ptitle]; mb[, panel := ptitle]
  brk <- 2^(-6:6); brk <- brk[brk >= min(m$ratio) / 1.6 & brk <= max(m$ratio) * 1.6]
  fold <- function(v) vapply(v, function(z) if (is.na(z)) NA_character_ else if (z >= 1) as.character(round(z)) else paste0("1/", round(1 / z)), character(1))
  pa <- base(m, mb, "ratio", "gm_ratio", 1) + ggplot2::scale_y_log10(breaks = brk, labels = fold) +
    ggplot2::labs(x = NULL, y = "Forecast / best estimate (log scale)")
  ## B-D: timing, on one scale of days
  ev <- c(start = "Season start", peak = "Season peak", end = "Season end")
  t <- prep(err$timing[!is.na(err_days)]); tb <- prep(err$timing_by_cutoff[n >= min_n])
  ylim <- range(c(t$err_days, tb$bias, 0)); ylim <- ylim + c(-1, 1) * 0.04 * diff(ylim)
  tp <- function(e, xlab) { d <- t[event == e]; db <- tb[event == e]; d[, panel := ev[[e]]]; db[, panel := ev[[e]]]
    base(d, db, "err_days", "bias", 0) + ggplot2::coord_cartesian(ylim = ylim) + ggplot2::labs(x = xlab, y = "Forecast - best estimate (days)  [+ = late]") }
  xl <- "Forecast issue date"
  pb <- tp("start", NULL); pc <- tp("peak", xl); pd <- tp("end", xl)
  # one legend for the four panels, read off the grob (the component's name differs between ggplot2 versions)
  g <- ggplot2::ggplotGrob(pa + ggplot2::theme(legend.position = "bottom") + ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1)))
  k <- grep("guide-box", g$layout$name); k <- k[!vapply(g$grobs[k], function(z) inherits(z, "zeroGrob"), logical(1))]
  grid4 <- cowplot::plot_grid(pa, pb, pc, pd, nrow = 2, labels = c("A", "B", "C", "D"), align = "hv", axis = "tblr")
  pg <- if (length(k)) cowplot::plot_grid(grid4, g$grobs[[k[1]]], ncol = 1, rel_heights = c(1, 0.07)) else grid4
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, pg, width = 9.6, height = 8, dpi = 200, bg = "white")
  this_path
}

#' Markdown note + CSVs of the backtest's forecast errors (the values the article quotes).
#' @return Path of the markdown file.
write_forecast_error_notes <- function(err, dir = "notes", stem = "forecast_errors") {
  tab <- function(x) c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
                       apply(x, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
  cut_lab <- function(m) paste("1", month.abb[m]); f1 <- function(v) formatC(v, format = "f", digits = 1); f2 <- function(v) formatC(v, format = "f", digits = 2)
  wide <- function(d, value) { w <- data.table::dcast(d, cutoff_month ~ series, value.var = value)
    for (nm in setdiff(c("operational", "perfect", "calendar"), names(w))) w[[nm]] <- NA_character_
    w[, list(cutoff = cut_lab(cutoff_month), `forecast (SEAS5)` = operational, `same models, observed weather` = perfect, `earlier seasons (median)` = calendar)] }
  tb <- data.table::copy(err$timing_by_cutoff)[n > 0]; tb[, cell := sprintf("%s (%s%s), n %d", f1(mae), ifelse(bias >= 0, "+", ""), f1(bias), n)]
  hz <- if (is.null(err$settings$horizon_days)) "the whole stored trajectory" else sprintf("the %d days covered by the weather forecast", as.integer(err$settings$horizon_days))
  md <- c("# Forecast errors of the backtest, beside the benchmark of earlier seasons", "",
          sprintf("Generated %s. Backtest built %s (metadata: %s ensemble members, %s representative points). Forecast years %s. Season rule: threshold fraction %.2f, %d-day smooth, gaps <= %d d merged; forecasts scored as issued, only for events they precede and only within %s. Magnitude: mean expected catch from the issue date over the same days (to %s at the latest). Benchmark: the median over the seasons before the forecast year (from the first year of the best estimate) of the same quantity.",
                  format(Sys.time(), "%Y-%m-%d %H:%M"), err$settings$built, err$settings$n_members, err$settings$n_rep_points, paste(range(err$settings$years), collapse = "-"), err$settings$amp_frac, err$settings$smooth_days, err$settings$gap_days, hz, err$settings$until), "")
  for (ev in c("start", "peak", "end")) md <- c(md, sprintf("## Season %s: mean absolute error in days (mean signed error; + = late)", ev), "", tab(wide(tb[event == ev], "cell")), "")
  if (!is.null(err$magnitude_by_cutoff)) { mb <- data.table::copy(err$magnitude_by_cutoff)
    mb[, cell := sprintf("x%s (ratio %s; %s to %s), n %d", f2(fold_error), f2(gm_ratio), f2(min_ratio), f2(max_ratio), n)]
    md <- c(md, "## Magnitude over the days forecast, forecast over best estimate: geometric-mean fold error (geometric-mean ratio; range)", "", tab(wide(mb, "cell")), "") }
  yr <- data.table::dcast(err$magnitude[series != "calendar"], year + series ~ cutoff_month, value.var = "ratio")
  md <- c(md, "## Magnitude ratio by year and cutoff", "", tab(yr[, lapply(.SD, function(v) if (is.numeric(v) && !is.integer(v)) f2(v) else as.character(v))]), "")
  ty <- data.table::dcast(err$timing[series != "calendar"], event + year + series ~ cutoff_month, value.var = "err_days")
  md <- c(md, "## Timing error by year and cutoff (days)", "", tab(ty[, lapply(.SD, as.character)]), "")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(err$timing, file.path(dir, paste0(stem, "_timing.csv"))); data.table::fwrite(err$timing_by_cutoff, file.path(dir, paste0(stem, "_timing_by_cutoff.csv")))
  data.table::fwrite(err$magnitude, file.path(dir, paste0(stem, "_magnitude.csv"))); data.table::fwrite(err$magnitude_by_cutoff, file.path(dir, paste0(stem, "_magnitude_by_cutoff.csv")))
  out <- file.path(dir, paste0(stem, ".md")); writeLines(md, out); out
}
