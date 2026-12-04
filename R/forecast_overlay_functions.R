# ============================================================================
# Forecast-vs-best-estimate overlays.
# ----------------------------------------------------------------------------
# Two figures of the article built on the same idea: compare what the system would have
# forecast at a given point in the season against the retrospective best estimate
# (the model fit on all data and driven by observed ERA5 weather).
#
#   make_forecast_vs_best_estimate_fig()  -- the forecasts of past seasons, one panel per year: the
#     models refit through each issue date and pushed forward on SEAS5 forecast
#     weather, against the best estimate.
#   make_seasonal_outlook_2026_multi_init_fig() -- the season in progress: observed to date,
#     the current outlook with its two nested uncertainty bands, and earlier outlooks.
#
# Neither function refits a model. The forecasts of past seasons are read from a
# file (data/seasonal/forecast_vs_best_estimate.Rds) written by
# scripts/run_forecast_vs_best_estimate.R, outside the pipeline, as the evaluation by
# lead time is. data/ is not part of the repository, so that file must be
# built before these targets can run.
# ============================================================================

#' Forecasts of past seasons, issued at several points in the season, against the
#' retrospective best estimate, one panel per year.
#'
#' @param fvbe List read from data/seasonal/forecast_vs_best_estimate.Rds, with `$reference` and `$forecasts` data.tables.
#' @param path_to_article_plots Output directory.
#' @param years Years to draw (default 2022--2025: the four seasons for which
#'   the inter-annual term is informed by at least four earlier years, so the panels
#'   can share a y axis without the much larger forecasts of the early record
#'   compressing it).
#' @param value "bg" for expected BG-trap count, "ma" for presence probability.
#' @param cutoffs Issue months to draw (each forecast is issued on the 1st of the month).
#' @param file Output filename.
#' @param horizon_days Days covered by the seasonal weather forecast behind each trajectory (180). When given,
#'   the part of each trajectory beyond it, which runs on a climatology of the smart-trap signal and is not a
#'   forecast, is drawn dotted; NULL (default) draws every trajectory as one solid line.
#' @param free_y One y axis per panel (the early-record forecasts otherwise compress the later panels).
#' @param show_tail With `horizon_days`: draw the part of each trajectory beyond the weather forecast (dotted)?
#'   FALSE ends each trajectory on the last day the weather forecast covers, so that only what is scored is shown.
#' @return Path to the saved PNG.
make_forecast_vs_best_estimate_fig <- function(fvbe, path_to_article_plots,
                                               years = 2022:2025,
                                               value = c("bg", "ma"),
                                               cutoffs = c(2L, 4L, 6L, 8L),
                                               file = NULL, horizon_days = NULL, free_y = FALSE, show_tail = TRUE) {
  value <- match.arg(value)
  yv <- if (value == "bg") "bg_val" else "ma_val"
  ylab <- if (value == "bg") {
    "Citywide expected BG-trap count  (black = best estimate)"
  } else {
    "Citywide MA presence probability  (black = best estimate)"
  }
  if (is.null(file)) file <- paste0("forecast_vs_best_estimate_", value, ".png")

  ref <- data.table::as.data.table(fvbe$reference)
  fc  <- data.table::as.data.table(fvbe$forecasts)
  ref[, date := as.Date(date)]; fc[, date := as.Date(date)]
  # Daily series (meta$step == "day") are smoothed with a centred 7-day
  # rolling mean, the convention used for the article's other daily series;
  # weekly series are left as they are.
  step_days <- ref[, as.numeric(stats::median(diff(sort(unique(date))))), by = year][, stats::median(V1)]
  daily <- identical(fvbe$meta$step, "day") || (is.null(fvbe$meta$step) && is.finite(step_days) && step_days <= 1)
  # Without the continuation, a trajectory ends on the last day the weather forecast covers, and it is cut there
  # before smoothing, so that its last days are not averaged with days that are not drawn.
  if (!is.null(horizon_days) && !isTRUE(show_tail))
    fc <- fc[date <= as.Date(sprintf("%d-%02d-01", year, as.integer(cutoff_month))) + as.integer(horizon_days) - 1L]
  if (daily) {
    data.table::setorder(ref, year, date)
    ref[, (yv) := data.table::frollmean(get(yv), 7, align = "center", na.rm = TRUE), by = year]
    data.table::setorder(fc, year, cutoff_month, line, date)
    fc[, (yv) := data.table::frollmean(get(yv), 7, align = "center", na.rm = TRUE), by = .(year, cutoff_month, line)]
  }

  # operational = the forecast as it could have been issued (models refit through the issue date, forecast weather)
  op <- fc[line == "operational" & cutoff_month %in% cutoffs & year %in% years]
  lev <- paste0("1 ", month.abb[sort(cutoffs)])
  op[, Cutoff := factor(paste0("1 ", month.abb[cutoff_month]), levels = lev)]
  # drop the deep off-season, which is a flat floor in every panel
  rp <- ref[year %in% years & data.table::month(date) %in% 3:11]

  # the days the weather forecast covers (solid) and the climatological continuation beyond them (dotted,
  # starting at the last forecast day so the two join)
  if (!is.null(horizon_days)) {
    op[, last_fc := as.Date(sprintf("%d-%02d-01", year, cutoff_month)) + as.integer(horizon_days) - 1L]
    tail_part <- if (isTRUE(show_tail)) op[date >= last_fc] else op[0]; op <- op[date <= last_fc]
  } else tail_part <- op[0]
  lt <- c("Seasonal weather forecast (180 days)", "Beyond it: climatology of the smart-trap signal")
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(data = op,
      ggplot2::aes(date, .data[[yv]], colour = Cutoff, group = cutoff_month),
      linewidth = 0.75) +
    (if (nrow(tail_part)) ggplot2::geom_line(data = tail_part,
      ggplot2::aes(date, .data[[yv]], colour = Cutoff, group = cutoff_month, linetype = lt[2]), linewidth = 0.55, alpha = 0.8, show.legend = TRUE) else NULL) +
    (if (nrow(tail_part)) ggplot2::scale_linetype_manual(name = NULL, values = stats::setNames(c("solid", "11"), lt), limits = lt) else NULL) +
    ggplot2::geom_line(data = rp, ggplot2::aes(date, .data[[yv]]),
      colour = "black", linewidth = 1.15) +
    ggplot2::scale_colour_viridis_d(name = "Forecast issued", drop = FALSE, end = 0.92) +
    # free x so each panel spans its own year; shared y keeps seasons comparable
    ggplot2::facet_wrap(~year, scales = if (isTRUE(free_y)) "free" else "free_x", ncol = 2) +
    ggplot2::scale_x_date(date_labels = "%b") +
    ggplot2::labs(x = NULL, y = ylab) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   legend.key.height = ggplot2::unit(0.9, "lines"))
  # with the horizon given the legends go under the panels (two of them when the continuation is drawn)
  if (!is.null(horizon_days)) p <- p + ggplot2::theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = ggplot2::unit(0, "pt"),
                                               legend.margin = ggplot2::margin(1, 0, 1, 0), legend.key.width = ggplot2::unit(2, "lines")) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, nrow = 1, override.aes = list(linetype = "solid", alpha = 1, linewidth = 0.75)),
                    linetype = if (nrow(tail_part)) ggplot2::guide_legend(order = 2, nrow = 1, override.aes = list(colour = "grey25", alpha = 1, linewidth = 0.6)) else "none")

  this_path <- file.path(path_to_article_plots, file)
  nrow_panels <- ceiling(length(unique(rp$year)) / 2)
  ggplot2::ggsave(this_path, p, width = 8.6, height = if (!is.null(horizon_days)) 2.75 * nrow_panels + (if (nrow(tail_part)) 0.9 else 0.6) else 5.6, dpi = 200, bg = "white")
  this_path
}

#' The outlook for the season in progress, with several earlier forecasts, each labelled.
#'
#' One panel: the curve observed to date, the current forecast with its two nested
#' uncertainty bands, and the median of each earlier forecast with its own legend entry
#' and colour.
#'
#' Legend order is observed first, then forecasts newest to oldest, all labelled
#' "<day> <Month> forecast" (e.g. "2 August forecast", "2 July forecast",
#' "2 May forecast"). The more recent an earlier forecast, the darker its shade,
#' so recency can be read without the legend.
#'
#' @param seasonal_ma_outlook make_seasonal_ma_outlook() output for the current forecast.
#' @param extra_year make_seasonal_overlay_extra_year() output for the same year (the observed curve and
#'   the earlier forecasts).
#' @param path_to_article_plots Output directory.
#' @param year Calendar year to plot.
#' @param file Output filename.
#' @param earlier_inits Initialisation months of the earlier forecasts, in any order; drawn and
#'   labelled newest first.
#' @param init_day Day of month the initialisations fall on (for the labels).
#' @return Path to the saved PNG.
#' @param obs_label Legend label of the observed curve ("Observed" when the season is complete).
make_seasonal_outlook_2026_multi_init_fig <- function(seasonal_ma_outlook, extra_year,
                                                      path_to_article_plots, year = 2026L,
                                                      earlier_inits = c(5L, 7L),
                                                      init_day = 2L,
                                                      obs_label = "Observed to date",
                                                      file = "seasonal_outlook_2026_multi_init.png") {
  o   <- data.table::as.data.table(seasonal_ma_outlook)
  obs <- data.table::as.data.table(extra_year$obs_curves)[, .(date = as.Date(date), prob)]
  fcv <- data.table::as.data.table(extra_year$fc_curves)[, date := as.Date(date)]

  wx <- o[, .(wlo = stats::quantile(per_member.ma_prob, 0.05),
              whi = stats::quantile(per_member.ma_prob, 0.95)),
          by = .(date = per_member.date)]
  tot <- unique(o[, .(date = combined.date, med = combined.med,
                      lo = combined.lo, hi = combined.hi)])
  data.table::setorder(wx, date); data.table::setorder(tot, date)
  issued <- min(tot$date)

  # earlier forecasts, newest first, each with its own label
  inits <- sort(unique(as.integer(earlier_inits)), decreasing = TRUE)
  fcv_e <- fcv[init_month %in% inits]
  fcv_e[, lab := sprintf("%d %s forecast", init_day, month.name[init_month])]
  e_labs <- sprintf("%d %s forecast", init_day, month.name[inits])

  fill_lab <- c("Total (weather + model)", "Weather forecast only")
  cur_lab  <- gsub("  ", " ", sprintf("%s forecast", format(issued, "%e %B")))
  col_lab  <- c(obs_label, cur_lab, e_labs)
  # darkest = most recent earlier forecast
  e_cols   <- c("#e6550d", "#fdae6b", "#a63603", "#fdd0a2")[seq_along(e_labs)]

  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = tot,
      ggplot2::aes(date, ymin = lo, ymax = hi, fill = fill_lab[1]), alpha = 0.30) +
    ggplot2::geom_ribbon(data = wx,
      ggplot2::aes(date, ymin = wlo, ymax = whi, fill = fill_lab[2]), alpha = 0.45) +
    ggplot2::geom_line(data = fcv_e,
      ggplot2::aes(date, fc_med, group = init_month, colour = lab),
      linewidth = 0.6, alpha = 0.85) +
    ggplot2::geom_line(data = tot, ggplot2::aes(date, med, colour = col_lab[2]),
      linewidth = 0.95) +
    ggplot2::geom_line(data = obs, ggplot2::aes(date, prob, colour = col_lab[1]),
      linewidth = 1.15) +
    ggplot2::geom_vline(xintercept = issued, linetype = 2, colour = "grey40") +
    ggplot2::scale_fill_manual(name = NULL,
      values = stats::setNames(c("#9ecae1", "#3182bd"), fill_lab)) +
    ggplot2::scale_colour_manual(name = NULL,
      values = stats::setNames(c("black", "#08519c", e_cols), col_lab),
      breaks = col_lab) +
    ggplot2::scale_x_date(date_labels = "%b",
      limits = as.Date(c(paste0(year, "-01-01"), paste0(year, "-12-31")))) +
    ggplot2::labs(x = NULL, y = expression("Citywide " * italic("Ae. albopictus") * " presence probability")) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                   legend.spacing.y = ggplot2::unit(0, "pt"),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))

  this_path <- file.path(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 9, height = 5.2, dpi = 200, bg = "white")
  this_path
}

