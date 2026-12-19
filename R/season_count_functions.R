#' Season boundaries on the full-model-chain expected-catch curve of the backtest.
#'
#' The backtest (`forecast_vs_best_estimate`, built by scripts/run_forecast_vs_best_estimate.R) holds, for
#' every year, the best estimate of the citywide expected BG-trap catch per 24 h at a representative set of
#' points (all three models fit on all data, driven by observed weather: `reference`) and, for each cutoff
#' (1 Feb, 1 Apr, 1 Jun, 1 Aug), the same quantity from the whole chain refit on the data available at the
#' cutoff and driven by the SEAS5 ensemble-mean weather (`forecasts`, line "operational"; line "perfect" is
#' the same refit under observed weather). The article's season rule (`season_start_end_curve()`: 28-day
#' centred mean, threshold floor + amp_frac * (peak - floor), longest run, gaps <= gap_days merged) is applied
#' to the best-estimate curve of each year. Each cutoff's forecast is scored on what was knowable on the cutoff
#' date (`threshold = "as_issued"`): the chain's own year, its hindcast before the
#' cutoff (the best estimate rescaled to the chain's level, measured on the "perfect" line over the fortnight
#' after the cutoff) followed by its forecast, with that curve's own floor and peak setting the threshold. The
#' alternative, `threshold = "observed"`, applies the observed year's threshold to the forecast curve; it lets a level error of the as-issued chain become a timing error, and
#' uses the real year's range, which is not known on the issue date. A cutoff is scored for an event only if
#' it was issued before the event and its horizon reaches it. The season in progress (a year whose reference stops before 30 November) is read, by
#' default, off the curve observed to date, with its own floor and peak so far (`current_year = "observed"`,
#' the article's convention): its start counts as observed when the
#' crossing lies at least half a smoothing window before the last observed day, and it has an end only if the
#' run above the threshold finished that long before it. `current_year = "composite"` completes the year with
#' the latest cutoff's forecast instead, giving a projected end.
#'
#' @param fvbe the backtest object (list with `reference`, `forecasts`, `meta`).
#' @param amp_frac,smooth_days,gap_days the season rule, passed to season_start_end_curve(): the threshold as a
#'   fraction of the way from the year's floor to its peak, the length in days of the centred moving average, and
#'   the longest gap in days that is merged into a run above the threshold.
#' @param threshold the curve whose floor and peak set a forecast's threshold: "as_issued" (default) or
#'   "observed", as described above.
#' @param line which forecast line to score: "operational" (SEAS5 weather) or "perfect" (observed weather).
#' @param current_year how the season in progress is read: "observed" (default) or "composite".
#' The peak of a season is the day of the maximum of the same smoothed curve: `obs_peak` for
#' the complete years, `fc_peak` for each forecast's own year, scored like the boundaries (only when the cutoff
#' precedes it). The season in progress has no peak yet.
#' @param horizon_days length of the weather forecast behind each cutoff's forecast, in days. The stored
#'   trajectories run to 30 November, but only their first 180 days are driven by the seasonal weather forecast:
#'   beyond that the smart-trap signal is its day-of-year climatology as known on the issue date
#'   (scripts/run_forecast_vs_best_estimate.R), with a level step where the two meet. NULL (default)
#'   scores every event up to the trajectory's last day;
#'   180 scores an event only if it falls inside the weather forecast, so the season's end from the February and
#'   April cutoffs, which lies in the climatological continuation, is not scored. The forecast year's threshold is
#'   set from the whole trajectory either way.
#' @return list(observed, forecasts, by_cutoff, current, settings).
season_boundaries_count <- function(fvbe, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L,
                                    line = "operational", threshold = c("as_issued", "observed"),
                                    current_year = c("observed", "composite"), horizon_days = NULL) {
  threshold <- match.arg(threshold); current_year <- match.arg(current_year)
  ref <- data.table::as.data.table(fvbe$reference)[, list(date = as.Date(date), prob = bg_val, year = as.integer(year))]
  fc_all <- data.table::as.data.table(fvbe$forecasts)
  if (!"line" %in% names(fc_all)) fc_all[, line := "operational"]
  fc_all <- fc_all[, list(date = as.Date(date), prob = bg_val, year = as.integer(year), cutoff_month = as.integer(cutoff_month), line)]
  wanted_line <- line
  fc <- fc_all[fc_all$line == wanted_line][, line := NULL]
  # the as-issued chain under observed weather, where stored, gives the chain's level relative to the best estimate
  perfect <- fc_all[fc_all$line == "perfect"][, line := NULL]
  data.table::setorder(ref, date); data.table::setorder(fc, year, cutoff_month, date)
  years <- sort(unique(ref$year))
  complete <- vapply(years, function(y) max(ref[year == y, date]) >= as.Date(sprintf("%d-11-30", y)), logical(1))
  rule <- function(d, thr = NULL) season_start_end_curve(d, amp_frac = amp_frac, smooth_days = smooth_days,
                                                         gap_days = gap_days, abs_threshold = thr)
  ## observed season of each complete year
  # the day of the smoothed maximum; `dts` are the curve's dates in increasing order (the rule's `smoothed` follows them)
  peak_day <- function(dts, s) if (is.null(s$smoothed) || !length(s$smoothed) || all(is.na(s$smoothed))) as.Date(NA) else sort(as.Date(dts))[which.max(s$smoothed)]
  observed <- data.table::rbindlist(lapply(years[complete], function(y) {
    dy <- ref[year == y, list(date, prob)]; dts <- dy$date; s <- rule(dy)
    data.table::data.table(year = y, obs_start = s$start, obs_end = s$end, floor = s$floor, peak = s$peak,
                           threshold = s$threshold_used, length_days = s$length_days, obs_peak = peak_day(dts, s))
  }))
  ## the season in progress: the curve observed to date (default), or that curve completed with the latest
  ## cutoff's forecast ("composite")
  current <- NULL
  for (y in years[!complete]) {
    o <- ref[year == y]; last_obs <- max(o$date)
    f <- fc[year == y & cutoff_month == max(cutoff_month)]
    composite <- current_year == "composite" && nrow(f) > 0
    comp <- if (composite) rbind(o[, list(date, prob)], f[date > last_obs, list(date, prob)])[order(date)] else o[, list(date, prob)]
    s <- rule(comp)
    start_observed <- !is.na(s$start) && s$start <= last_obs - smooth_days / 2
    # under the composite the end is a projection; on the observed curve a run that reaches the last observed
    # day (or the half window before it, where the smoothing is truncated) has no end yet
    end_cur <- if (composite) s$end else if (!is.na(s$end) && s$end <= last_obs - smooth_days / 2) s$end else as.Date(NA)
    current <- rbind(current, data.table::data.table(
      year = y, last_observed = last_obs, start = s$start, start_observed = start_observed,
      projected_end = end_cur, projecting_cutoff = if (composite) max(fc[year == y, cutoff_month]) else NA_integer_,
      floor = s$floor, peak = s$peak, threshold = s$threshold_used))
    # the start, when observed, is scored like a complete year's; the end is not
    if (start_observed) observed <- rbind(observed, data.table::data.table(
      year = y, obs_start = s$start, obs_end = as.Date(NA), floor = s$floor, peak = s$peak,
      threshold = s$threshold_used, length_days = NA_integer_, obs_peak = as.Date(NA)))
  }
  data.table::setorder(observed, year)
  ## forecasts: each cutoff against its year's threshold
  forecasts <- data.table::rbindlist(lapply(split(fc, by = c("year", "cutoff_month")), function(g) {
    y <- g$year[1]; o <- observed[year == y]
    if (!nrow(o)) return(NULL)
    cut_date <- as.Date(sprintf("%d-%02d-01", y, g$cutoff_month[1])); hz <- max(g$date)
    if (!is.null(horizon_days)) hz <- min(hz, cut_date + as.integer(horizon_days) - 1L)   # the last day the weather forecast covers
    s <- if (threshold == "as_issued") {
      # The chain's own year: its hindcast before the cutoff followed by its forecast. The hindcast is not stored,
      # so the best estimate before the cutoff is rescaled to the chain's level, measured where the two overlap
      # under the same observed weather (the "perfect" line over the 14 days after the cutoff); the composite then
      # carries no level step at the cutoff and its own floor and peak set the threshold.
      pw <- perfect[year == y & cutoff_month == g$cutoff_month[1] & date < cut_date + 14]
      if (!nrow(pw)) pw <- g[date < cut_date + 14]   # no observed-weather line stored (the season in progress): the forecast's first fortnight
      rw <- ref[year == y & date >= cut_date & date < cut_date + 14]
      r <- if (nrow(pw) && nrow(rw) && sum(rw$prob) > 0) sum(pw$prob) / sum(rw$prob) else 1
      comp <- rbind(ref[year == y & date < cut_date, list(date, prob = prob * r)], g[, list(date, prob)])[order(date)]
      dts <- comp$date; ss <- rule(comp); ss$peak_date <- peak_day(dts, ss)
      if (!is.finite(ss$peak) || ss$peak <= ss$floor * 1.05) ss$start <- ss$end <- ss$peak_date <- as.Date(NA)   # a flat year is no season
      ss$level_ratio <- r; ss
    } else { gg <- g[, list(date, prob)]; dts <- gg$date; ss <- rule(gg, thr = o$threshold); ss$peak_date <- peak_day(dts, ss); ss$level_ratio <- NA_real_; ss }
    start_scored <- !is.na(o$obs_start) && cut_date < o$obs_start && o$obs_start <= hz
    end_scored   <- !is.na(o$obs_end)   && cut_date < o$obs_end   && o$obs_end   <= hz
    peak_scored  <- !is.na(o$obs_peak)  && cut_date < o$obs_peak  && o$obs_peak  <= hz
    data.table::data.table(year = y, cutoff_month = g$cutoff_month[1], cutoff_date = cut_date, horizon_end = hz,
      obs_start = o$obs_start, obs_end = o$obs_end, fc_start = s$start, fc_end = s$end, fc_threshold = s$threshold_used, level_ratio = s$level_ratio,
      start_scored = start_scored, end_scored = end_scored,
      start_err_days = if (start_scored) as.integer(s$start - o$obs_start) else NA_integer_,
      end_err_days   = if (end_scored)   as.integer(s$end - o$obs_end)     else NA_integer_,
      obs_peak = o$obs_peak, fc_peak = s$peak_date, peak_scored = peak_scored,
      peak_err_days  = if (peak_scored)  as.integer(s$peak_date - o$obs_peak) else NA_integer_)
  }))
  data.table::setorder(forecasts, year, cutoff_month)
  by_cutoff <- merge(
    forecasts[start_scored == TRUE, list(n_start = .N, start_missing = sum(is.na(start_err_days)),
      start_mae = mean(abs(start_err_days), na.rm = TRUE), start_bias = mean(start_err_days, na.rm = TRUE)), by = cutoff_month],
    forecasts[end_scored == TRUE, list(n_end = .N, end_missing = sum(is.na(end_err_days)),
      end_mae = mean(abs(end_err_days), na.rm = TRUE), end_bias = mean(end_err_days, na.rm = TRUE)), by = cutoff_month],
    by = "cutoff_month", all = TRUE)[order(cutoff_month)]
  by_cutoff <- merge(by_cutoff,
    forecasts[peak_scored == TRUE, list(n_peak = .N, peak_missing = sum(is.na(peak_err_days)),
      peak_mae = mean(abs(peak_err_days), na.rm = TRUE), peak_bias = mean(peak_err_days, na.rm = TRUE)), by = cutoff_month],
    by = "cutoff_month", all = TRUE)[order(cutoff_month)]
  list(observed = observed, forecasts = forecasts, by_cutoff = by_cutoff, current = current,
       settings = list(amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days, line = line, threshold = threshold, current_year = current_year, horizon_days = horizon_days,
                       built = fvbe$meta$built, n_members = fvbe$meta$n_members, n_rep_points = fvbe$meta$n_rep_points))
}

#' Daily detection series and detection-rule seasons for the three sources.
#'
#' A source "detects" on a day when: a smart trap recorded >= 1 female (any device); a BG deployment covering
#' the day ended with >= 1 female (positives are spread over their deployment days, and the share of the day's
#' deployments that were positive is kept); a validated Mosquito Alert presence was reported. Each source's own
#' season under a detection rule: smart traps, 7 detection days in 14; BG traps, 7 of 14 days on which at least
#' half of the running deployments were positive; Mosquito Alert, `ma_k` presence days in 14 (reports are sparse,
#' and 2 in 14 lands within five weeks of the smart traps in every year). Start = the first detection day
#' from which the next 14 days hold enough detection days, end = the last detection day up to which they do. The season in progress gets no end.
#' @return list(daily = data.table(date, source, active, detect, share), seasons = data.table(year, source, start, end),
#'   combined = data.table(year, start, end): earliest start and latest end among the sources).
detection_seasons <- function(sts_hourly, bg_raw_combined, mosquito_alert_data, years = 2018:2026, last_date = NULL,
                              ma_k = 2L, w = 14L, k = 7L) {
  h <- data.table::as.data.table(sts_hourly)[, list(date = as.Date(date_local), aedes_female)]
  st <- h[, list(detect = sum(aedes_female) > 0), by = date][, `:=`(active = TRUE, share = as.numeric(detect), source = "Smart traps")]
  bg <- data.table::as.data.table(bg_raw_combined)[, list(trap_name, date = as.Date(date), trapping_effort, females)]
  bg <- bg[!is.na(trapping_effort) & trapping_effort > 0]
  bgd <- bg[, list(date = as.Date(as.numeric(seq(date - pmax(floor(trapping_effort) - 1, 0), date, by = "day")), origin = "1970-01-01"), pos = females > 0),
            by = list(trap_name, date0 = date)]
  bgday <- bgd[, list(detect = any(pos), share = mean(pos)), by = date][, `:=`(active = TRUE, source = "BG traps")]
  ma <- data.table::as.data.table(mosquito_alert_data)[presence %in% TRUE, list(n = .N), by = list(date = as.Date(date))]
  ma[, `:=`(detect = TRUE, active = TRUE, share = 1, source = "Mosquito Alert")]; ma[, n := NULL]
  daily <- rbind(st, bgday, ma)[, list(date, source, active, detect, share)]
  if (is.null(last_date)) last_date <- max(daily$date)
  daily <- daily[as.integer(format(date, "%Y")) %in% years & date <= last_date]
  last_year <- as.integer(format(last_date, "%Y"))
  fl <- function(dates, ok) { ok[is.na(ok)] <- FALSE; if (!any(ok)) return(as.Date(NA)); dates[which(ok)[1]] }
  le <- function(dates, ok) { ok[is.na(ok)] <- FALSE; if (!any(ok)) return(as.Date(NA)); dates[tail(which(ok), 1)] }
  # start: the first qualifying day whose next w days hold >= kk qualifying days; end: the last qualifying day whose
  # previous w days do (anchored on qualifying days, so a season never starts or ends on a day without a detection)
  kin <- function(dates, day_ok, kk = k) { day_ok[is.na(day_ok)] <- FALSE
    list(start = fl(dates, day_ok & data.table::frollsum(day_ok, w, align = "left") >= kk),
         end = le(dates, day_ok & data.table::frollsum(day_ok, w, align = "right") >= kk)) }
  full_year <- function(y, d) { cy <- data.table::data.table(date = as.Date(as.numeric(seq(as.Date(sprintf("%d-01-01", y)), min(as.Date(sprintf("%d-12-31", y)), last_date), by = "day")), origin = "1970-01-01"))
    merge(cy, d, by = "date", all.x = TRUE) }
  seasons <- data.table::rbindlist(lapply(years, function(y) { out <- list()
    s <- full_year(y, st); if (any(s$active %in% TRUE)) { r <- kin(s$date, s$detect %in% TRUE); out$st <- data.table::data.table(source = "Smart traps", start = r$start, end = r$end) }
    b <- full_year(y, bgday); if (any(b$active %in% TRUE)) { b[is.na(share), share := 0]; r <- kin(b$date, b$share >= 0.5); out$bg <- data.table::data.table(source = "BG traps", start = r$start, end = r$end) }
    m <- full_year(y, ma); r <- kin(m$date, m$detect %in% TRUE, kk = ma_k); out$ma <- data.table::data.table(source = "Mosquito Alert", start = r$start, end = r$end)
    data.table::rbindlist(out)[, year := y] }))
  seasons[year == last_year, end := as.Date(NA)]
  combined <- seasons[, list(start = if (all(is.na(start))) as.Date(NA) else min(start, na.rm = TRUE),
                             end = if (all(is.na(end))) as.Date(NA) else max(end, na.rm = TRUE)), by = year]
  list(daily = daily, seasons = seasons, combined = combined, settings = list(ma_k = ma_k, w = w, k = k, last_date = last_date))
}

#' Supplementary figure: empirical detections of Ae. albopictus by source against the modelled citywide expected
#' catch (the citywide daily series of the 20 m lattice with its 90% interval, the article's season
#' curve), one panel per year, with each source's
#' detection-rule season (dots), the earliest/latest of them (red) and the article's season (black dashed).
#' @param citywide_series predictions_ma_bg_citywide_ts (date, bg_count_mean, bg_count_ci90ll, bg_count_ci90ul).
#' @param boundaries season_boundaries_series() output (its `observed` table gives the dashed lines).
#' @param sts_hourly,bg_raw_combined,mosquito_alert_data The records of the three sources, passed to
#'   detection_seasons(): hourly smart-trap catches, BG collections and Mosquito Alert reports.
#' @param path_to_article_plots Output directory (the file name is pasted onto it).
#' @param file Output filename.
#' @param ma_k Presence days in 14 that make a Mosquito Alert detection season (detection_seasons()).
make_detections_vs_predictions_fig <- function(citywide_series, boundaries, sts_hourly, bg_raw_combined, mosquito_alert_data,
                                               path_to_article_plots, file = "detections_vs_predictions.png", ma_k = 2L) {
  doy <- function(d) as.Date(paste0("2001-", format(as.Date(d), "%m-%d")))
  cs <- data.table::as.data.table(citywide_series)
  ref <- cs[, list(date = as.Date(date), count = bg_count_mean, lo = bg_count_ci90ll, hi = bg_count_ci90ul)]
  # the retrospective series (apply_bg_year_levels()): the curve is dashed in the years whose level no BG catch measures
  ref[, known := if ("year_level_measured" %in% names(cs)) cs$year_level_measured else TRUE]
  ref[, year := as.integer(format(date, "%Y"))]; data.table::setorder(ref, date)
  roll7 <- function(x) { r <- data.table::frollmean(x, 7, align = "center"); r[is.na(r)] <- x[is.na(r)]; r }
  ref[, `:=`(mean7 = roll7(count), lo7 = roll7(lo), hi7 = roll7(hi))]
  ref[, doy := doy(date)]; last_date <- max(ref$date); last_year <- max(ref$year); years <- sort(unique(ref$year))
  ds <- detection_seasons(sts_hourly, bg_raw_combined, mosquito_alert_data, years = years, last_date = last_date, ma_k = ma_k)
  ymx <- ref[, list(ymax = max(hi7, na.rm = TRUE)), by = year]; ymx[, slot := ymax * 0.09]
  slots <- ymx[, list(source = c("Smart traps", "BG traps", "Mosquito Alert"), y0 = -slot * c(1.1, 2.3, 3.5), slot = slot), by = year]
  daily <- ds$daily[, year := as.integer(format(date, "%Y"))]
  rug <- rbind(daily[active %in% TRUE & source != "Mosquito Alert", list(year, date, source, kind = "active", w = 1)],
               daily[detect %in% TRUE, list(year, date, source, kind = "detection", w = share)])
  rug <- merge(rug, slots, by = c("year", "source")); rug[, doy := doy(date)]; rug[, y1 := y0 + slot * 0.95]
  dots <- merge(data.table::melt(ds$seasons, id.vars = c("year", "source"), value.name = "date")[!is.na(date)], slots, by = c("year", "source"))
  dots[, doy := doy(date)]; dots[, y := y0 + slot * 0.475]
  model <- data.table::as.data.table(boundaries$observed)[, list(year, start = obs_start, end = obs_end)]
  lines <- rbind(data.table::melt(ds$combined, id.vars = "year", value.name = "date")[, rule := "Detections: earliest start and latest end among the three sources"],
                 data.table::melt(model, id.vars = "year", value.name = "date")[, rule := "Model: the season of Materials and Methods, on this curve"])[!is.na(date)]
  lines <- merge(lines, ymx, by = "year"); lines[, doy := doy(date)]
  lv <- c("Detections: earliest start and latest end among the three sources", "Model: the season of Materials and Methods, on this curve"); lines[, rule := factor(rule, levels = lv)]
  cols <- c("Mosquito Alert" = "#E0A800", "BG traps" = "#7B3294", "Smart traps" = "#2C7BB6"); rc <- stats::setNames(c("#D62728", "black"), lv)
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = rug[kind == "active"], ggplot2::aes(x = doy, xend = doy, y = y0, yend = y1), colour = "grey82", linewidth = 0.35) +
    ggplot2::geom_segment(data = rug[kind == "detection"], ggplot2::aes(x = doy, xend = doy, y = y0, yend = y1, colour = source, alpha = w), linewidth = 0.35) +
    ggplot2::geom_ribbon(data = ref, ggplot2::aes(x = doy, ymin = lo7, ymax = hi7), fill = "grey72", alpha = 0.55) +
    ggplot2::geom_line(data = ref[known == TRUE], ggplot2::aes(x = doy, y = mean7), colour = "black", linewidth = 0.5) +
    ggplot2::geom_line(data = ref[known == FALSE], ggplot2::aes(x = doy, y = mean7), colour = "black", linewidth = 0.5, linetype = "22") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_segment(data = lines, ggplot2::aes(x = doy, xend = doy, y = 0, yend = ymax * 1.04, colour = rule, linetype = rule), linewidth = 0.55) +
    ggplot2::geom_point(data = dots, ggplot2::aes(x = doy, y = y, fill = source), shape = 21, colour = "black", size = 2.5, stroke = 0.4) +
    ggplot2::geom_text(data = slots, ggplot2::aes(x = as.Date("2001-01-01"), y = y0 + slot * 0.45, label = source), hjust = 0, vjust = 0.5, size = 2.4, colour = "grey30", nudge_x = 1) +
    ggplot2::facet_grid(year ~ ., scales = "free_y") +
    ggplot2::scale_colour_manual(values = c(cols, rc), breaks = lv, name = NULL) + ggplot2::scale_linetype_manual(values = c("solid", "22"), breaks = lv, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") + ggplot2::scale_alpha_identity() +
    ggplot2::scale_x_date(date_labels = "%b", date_breaks = "1 month", expand = c(0.005, 0)) +
    ggplot2::scale_y_continuous(breaks = function(l) pretty(c(0, l[2]), n = 4), minor_breaks = NULL) +
    ggplot2::labs(x = NULL, y = "Expected female Ae. albopictus per 24-h BG-trap deployment (citywide mean over the 20 m lattice, 7-day rolling mean; band: 90% interval)") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0),
                   legend.position = "bottom", legend.text = ggplot2::element_text(size = 8)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1), linetype = ggplot2::guide_legend(nrow = 1))
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 11, height = 13.5, dpi = 160, bg = "white")
  this_path
}

# ---- The season on the citywide expected-catch series (the article's season curve) ---------------

#' Season boundaries on the citywide daily expected-catch series (predictions_ma_bg_citywide_ts: the 20 m lattice
#' averaged by day, with its 90% interval), the curve of the article's citywide figure. The rule is
#' season_start_end_curve(), as for season_boundaries_count(); the season in progress is read off the curve observed
#' to date (its own floor and peak so far): its start counts as observed when the crossing lies half a smoothing
#' window before the last observed day, and it has an end only if the run above the threshold finished that long
#' before it. The in-progress year joins `observed` once its start is observed (end NA), as in the backtest version.
#' @param series data.frame with `date` and the value column (`bg_count_mean`).
#' @param amp_frac,smooth_days,gap_days the season rule, passed to season_start_end_curve(): the threshold as a
#'   fraction of the way from the year's floor to its peak, the length in days of the centred moving average, and
#'   the longest gap in days that is merged into a run above the threshold.
#' @param value name of the column of `series` that holds the curve.
#' @return list(observed, current, settings): `observed` (year, obs_start, obs_end, floor, peak, threshold,
#'   length_days), `current` (year, last_observed, start, start_observed, projected_end, projecting_cutoff = NA,
#'   floor, peak, threshold) or NULL when every year is complete.
season_boundaries_series <- function(series, amp_frac = 0.10, smooth_days = 28L, gap_days = 14L, value = "bg_count_mean") {
  d <- data.table::as.data.table(series)[, list(date = as.Date(date), prob = get(value))][order(date)]
  d[, year := as.integer(format(date, "%Y"))]
  years <- sort(unique(d$year))
  complete <- vapply(years, function(y) max(d[year == y, date]) >= as.Date(sprintf("%d-11-30", y)), logical(1))
  rule <- function(x) season_start_end_curve(x, amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days)
  observed <- data.table::rbindlist(lapply(years[complete], function(y) {
    s <- rule(d[year == y, list(date, prob)])
    data.table::data.table(year = y, obs_start = s$start, obs_end = s$end, floor = s$floor, peak = s$peak,
                           threshold = s$threshold_used, length_days = s$length_days)
  }))
  current <- NULL
  for (y in years[!complete]) {
    o <- d[year == y, list(date, prob)]; last_obs <- max(o$date); s <- rule(o)
    start_observed <- !is.na(s$start) && s$start <= last_obs - smooth_days / 2
    end_obs <- if (!is.na(s$end) && s$end <= last_obs - smooth_days / 2) s$end else as.Date(NA)
    current <- rbind(current, data.table::data.table(
      year = y, last_observed = last_obs, start = s$start, start_observed = start_observed, projected_end = end_obs,
      projecting_cutoff = NA_integer_, floor = s$floor, peak = s$peak, threshold = s$threshold_used))
    if (start_observed) observed <- rbind(observed, data.table::data.table(
      year = y, obs_start = s$start, obs_end = end_obs, floor = s$floor, peak = s$peak, threshold = s$threshold_used,
      length_days = if (is.na(end_obs)) NA_integer_ else as.integer(end_obs - s$start)))
  }
  data.table::setorder(observed, year)
  list(observed = observed, current = current,
       settings = list(amp_frac = amp_frac, smooth_days = smooth_days, gap_days = gap_days, value = value, source = "citywide series"))
}

#' Sensitivity of the series-based season dates to the threshold fraction (the in-progress year included once its
#' start is observed).
#' @return data.table(year, amp_frac, floor, peak, threshold, start, end, length_days)
season_threshold_sensitivity_series <- function(series, fractions = c(0.10, 0.15, 0.20, 0.25, 0.33), smooth_days = 28L,
                                                gap_days = 14L, value = "bg_count_mean") {
  data.table::rbindlist(lapply(fractions, function(a) {
    b <- season_boundaries_series(series, amp_frac = a, smooth_days = smooth_days, gap_days = gap_days, value = value)
    b$observed[, list(year, amp_frac = a, floor, peak, threshold, start = obs_start, end = obs_end, length_days)]
  }))
}

#' Markdown note + CSVs for the series-based season (the values the article quotes).
#' @return Path of the markdown file.
write_seasonal_boundary_series_notes <- function(bnd, sens = NULL, dir = "notes", stem = "seasonal_boundary_citywide") {
  fmt <- function(d) ifelse(is.na(d), "-", format(as.Date(d), "%d %b %Y"))
  tab <- function(x) c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
                       apply(x, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
  ot <- bnd$observed[, list(year, start = fmt(obs_start), end = fmt(obs_end), floor = signif(floor, 3), peak = signif(peak, 3),
                            threshold = signif(threshold, 3), days = length_days)]
  md <- c(sprintf("# Season boundaries on the citywide expected-catch series (threshold fraction %.2f, %d-day smooth, gaps <= %d d merged)",
                  bnd$settings$amp_frac, bnd$settings$smooth_days, bnd$settings$gap_days), "",
          sprintf("Generated %s from the citywide daily series (the 20 m lattice averaged by day, %s).", format(Sys.time(), "%Y-%m-%d %H:%M"), bnd$settings$value), "",
          "## Observed seasons (the season in progress with its observed start and no end yet)", "", tab(ot), "")
  if (!is.null(bnd$current)) md <- c(md, "## Season in progress (the curve observed to date, its own floor and peak so far)", "",
    tab(bnd$current[, list(year, `last observed` = fmt(last_observed), start = fmt(start), `start observed` = start_observed,
                           end = fmt(projected_end), threshold = signif(threshold, 3))]), "")
  if (!is.null(sens)) md <- c(md, "## Threshold sensitivity", "", tab(sens[, list(year, amp_frac, start = fmt(start), end = fmt(end), days = length_days)]), "")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(bnd$observed, file.path(dir, paste0(stem, "_observed.csv")))
  if (!is.null(bnd$current)) data.table::fwrite(bnd$current, file.path(dir, paste0(stem, "_current.csv")))
  if (!is.null(sens)) data.table::fwrite(sens, file.path(dir, paste0(stem, "_sensitivity.csv")))
  out <- file.path(dir, paste0(stem, ".md")); writeLines(md, out); out
}
