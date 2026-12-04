#' Raw cross-source comparison data (Mosquito Alert, BG traps, smart traps), from the pipeline targets.
#'
#' Builds the data of the descriptive comparison of the three data sources
#' ("do they agree?") from the pipeline targets. Weekly-aggregated,
#' sampling-effort-adjusted counts are compared pairwise.
#'
#' Adjustments:
#' - BG: each collection's female count is spread evenly across its trapping-day
#'   window, summed per day, then divided by the number of trap-days
#'   (`bg_count_adj`). Only real (non-pseudo) collections are used.
#' - ST: daily citywide catch summed across reporting traps, divided by the number of
#'   operating trap-days: a device counts one trap-day on every day it sent at least one
#'   test pulse. The devices installed from 2025 (17 of 22) pulse hourly, so a fixed
#'   48 pulses per trap-day as the denominator halves their effort and
#'   doubles their catch per trap. Pulses received are a measure of
#'   connectivity, not of operation: one 2026 device dropped to 4 pulses a day while catching
#'   all day, so a day with any pulse is taken as a full operating day.
#' - MA: daily count of reliable *Ae. albopictus* reports, divided by
#'   `1 + SE_adj`, where the daily sampling-effort `SE_adj = 1 - prod(1 - SE)`
#'   over the day's sampling cells (from `trs_daily`).
#'
#' @param bg_wrangled BG trap data (`bg_wrangled`); needs date, females,
#'   trapping_effort, pseudo.
#' @param sts_hourly Hourly smart-trap data from `make_sts_hourly_from_events()`;
#'   needs date_local, trap_ID, aedes_female, test_pulse. It includes the traps
#'   installed in 2025.
#' @param D_mod_df_M10 Mosquito Alert model data (`D_mod_df_M10`); needs date, presence.
#' @param trs_daily Daily per-cell sampling effort (`trs_daily`); needs date, SE.
#' @return List with `$daily` and `$weekly` effort-adjusted comparison tables.
build_raw_comparison_weekly <- function(bg_wrangled, sts_hourly, D_mod_df_M10, trs_daily) {

  # ---- BG daily (real observations only) --------------------------------
  bg <- tibble::as_tibble(bg_wrangled)
  if ("pseudo" %in% names(bg)) bg <- bg[!(bg$pseudo %in% TRUE), , drop = FALSE]
  bg <- bg %>% dplyr::filter(!is.na(.data$date), !is.na(.data$females),
                             !is.na(.data$trapping_effort), .data$trapping_effort > 0)
  bg$date <- as.Date(bg$date)
  # Spread each collection's catch evenly across its trapping-day window.
  bg_split <- dplyr::bind_rows(lapply(seq_len(nrow(bg)), function(i) {
    eff <- as.integer(bg$trapping_effort[i])
    ds <- seq(bg$date[i] - (eff - 1), bg$date[i], by = "day")
    tibble::tibble(date = ds, bg_count = bg$females[i] / eff, bg_trapping_effort = 1L)
  }))
  bg_daily <- bg_split %>%
    dplyr::group_by(.data$date) %>%
    dplyr::summarise(bg_count = sum(.data$bg_count),
                     bg_trapping_effort = sum(.data$bg_trapping_effort), .groups = "drop") %>%
    dplyr::mutate(bg_count_adj = .data$bg_count / .data$bg_trapping_effort)

  # ---- ST daily (from hourly events; includes full 2025 coverage) ----------
  # Aggregate to trap-day level, keep only trap-days with >=1 test_pulse
  # (i.e. the trap was genuinely online), then sum counts and divide by the
  # number of active trap-days as the effort denominator.
  st_trap_daily <- tibble::as_tibble(sts_hourly) %>%
    dplyr::mutate(date = as.Date(.data$date_local)) %>%
    dplyr::filter(!is.na(.data$date)) %>%
    dplyr::group_by(.data$date, .data$trap_ID) %>%
    dplyr::summarise(
      daily_aedes = sum(.data$aedes_female, na.rm = TRUE),
      daily_test_pulse = sum(.data$test_pulse, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::filter(.data$daily_test_pulse > 0)
  # Effort in operating trap-days: one per device per day with at least one test pulse.
  st_daily <- st_trap_daily %>%
    dplyr::group_by(.data$date) %>%
    dplyr::summarise(
      st_count = sum(.data$daily_aedes, na.rm = TRUE),
      st_trapping_effort = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(st_count_adj = .data$st_count / .data$st_trapping_effort)

  # ---- MA daily (reliable reports) with sampling-effort adjustment -------
  ma_counts <- tibble::as_tibble(D_mod_df_M10) %>%
    dplyr::filter(.data$presence %in% TRUE) %>%
    dplyr::mutate(date = as.Date(.data$date)) %>%
    dplyr::count(.data$date, name = "ma_count")
  se_daily <- tibble::as_tibble(trs_daily) %>%
    dplyr::filter(!is.na(.data$SE)) %>%
    dplyr::mutate(date = as.Date(.data$date)) %>%
    dplyr::group_by(.data$date) %>%
    dplyr::summarise(SE_adj = 1 - prod(1 - .data$SE), .groups = "drop")
  ma_daily <- se_daily %>%
    dplyr::left_join(ma_counts, by = "date") %>%
    dplyr::mutate(ma_count = tidyr::replace_na(.data$ma_count, 0),
                  ma_count_adj = .data$ma_count / (1 + .data$SE_adj))

  # ---- combine + weekly aggregate ---------------------------------------
  # No end-date cap: the series runs as far as each source provides (BG ends
  # 2025; Mosquito Alert, smart traps and sampling effort extend to the latest
  # data). The ASOF/end_date filtering upstream already removes records with
  # dates in the future.
  all_daily <- ma_daily %>%
    dplyr::full_join(bg_daily, by = "date") %>%
    dplyr::full_join(st_daily, by = "date") %>%
    dplyr::arrange(.data$date)

  all_weekly <- all_daily %>%
    dplyr::mutate(week = lubridate::week(.data$date), year = lubridate::year(.data$date)) %>%
    dplyr::group_by(.data$week, .data$year) %>%
    dplyr::summarise(ma_count_adj = sum(.data$ma_count_adj),
                     st_count_adj = sum(.data$st_count_adj),
                     bg_count_adj = sum(.data$bg_count_adj), .groups = "drop")

  list(daily = all_daily, weekly = all_weekly)
}

#' Raw cross-source comparison plots (Mosquito Alert, BG traps, smart traps).
#'
#' @param raw_comparison_data Output of `build_raw_comparison_weekly()`.
#' @param path_to_article_plots Output directory for saved plots.
#' @return Character vector of saved PNG paths (raw_comparisons_ma_bg.png first).
make_raw_comparison_plots <- function(raw_comparison_data, path_to_article_plots) {
  all_daily <- raw_comparison_data$daily
  all_weekly <- raw_comparison_data$weekly

  # ---- color scheme  ----
  source_colors <- c(ST = "#253494", BG = "#980043", MA = "#fecc5c")

  # ---- pairwise scatter helper ------------------------------------------
  scatter <- function(xvar, yvar, xlab, ylab) {
    d <- all_weekly[stats::complete.cases(all_weekly[, c(xvar, yvar)]), , drop = FALSE]
    ggplot2::ggplot(d, ggplot2::aes(x = .data[[xvar]], y = .data[[yvar]])) +
      ggplot2::geom_point(alpha = 0.7, color = "#000000", size = 2) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, color = "#0072B2", fill = "#999999", alpha = 0.2) +
      ggplot2::theme_bw() +
      ggplot2::labs(x = xlab, y = ylab)
  }

  p_ma_bg <- scatter("ma_count_adj", "bg_count_adj", "MA count (weekly, effort-adj.)", "BG count (weekly, effort-adj.)")
  p_bg_st <- scatter("bg_count_adj", "st_count_adj", "BG count (weekly, effort-adj.)", "ST count (weekly, per trap)")
  p_ma_st <- scatter("ma_count_adj", "st_count_adj", "MA count (weekly, effort-adj.)", "ST count (weekly, per trap)")

  paths <- character(0)
  save1 <- function(p, name, w = 5, h = 5) {
    fp <- paste0(path_to_article_plots, name)
    ggplot2::ggsave(filename = fp, plot = p, width = w, height = h)
    fp
  }
  paths <- c(paths, save1(p_ma_bg, "raw_comparisons_ma_bg.png"))
  paths <- c(paths, save1(p_bg_st, "raw_comparisons_bg_st.png"))
  paths <- c(paths, save1(p_ma_st, "raw_comparisons_ma_st.png"))

  combo <- cowplot::plot_grid(p_ma_st, p_bg_st, p_ma_bg, nrow = 1)
  paths <- c(paths, save1(combo, "raw_comparisons.png", w = 12, h = 4.5))

  # ---- daily 7-day rolling-mean time series -----------------------------
  roll7 <- function(x) RcppRoll::roll_mean(x, n = 7, by = 1, align = "right", fill = NA, na.rm = TRUE)
  ts_df <- all_daily %>%
    dplyr::transmute(date = .data$date,
                     MA = roll7(.data$ma_count_adj),
                     BG = roll7(.data$bg_count_adj),
                     ST = roll7(.data$st_count_adj)) %>%
    tidyr::pivot_longer(cols = c("MA", "BG", "ST"), names_to = "source", values_to = "value") %>%
    dplyr::filter(!is.na(.data$value)) %>%
    # Assign a segment ID per source so geom_line does not bridge gaps > 14 days
    # (e.g. the winter break between BG trap seasons).
    dplyr::arrange(.data$source, .data$date) %>%
    dplyr::group_by(.data$source) %>%
    dplyr::mutate(
      line_segment = cumsum(c(0L, diff(as.integer(.data$date))) > 14L)
    ) %>%
    dplyr::ungroup()
  p_ts <- ggplot2::ggplot(ts_df, ggplot2::aes(
      x = .data$date, y = .data$value, color = .data$source,
      group = interaction(.data$source, .data$line_segment))) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_color_manual(values = source_colors) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.title = ggplot2::element_blank(), legend.position = c(.05,.85)) +
    ggplot2::labs(x = "Date", y = "Effort-adjusted count (7-day rolling mean)")
  paths <- c(paths, save1(p_ts, "raw_comparison_time_series_all_daily_rollmean7d.png", w = 9, h = 4))

  paths
}

