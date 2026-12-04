# Three groups of functions:
#  - what each surveillance source covers: the geography, the land cover and the ranges of the
#    covariates (the article's Materials and Methods, "Coverage Added by Mosquito Alert and Smart
#    Traps Relative to BG Traps");
#  - the figures of the fitted effects of the Mosquito Alert model and of the BG trap model;
#  - the checks of the grid-cell effects of the Mosquito Alert model: which cells are locally
#    elevated, and whether that holds when the pseudoabsences are drawn again, when sampling effort
#    is floored, when each participant's reports are collapsed, and when the years are split
#    ("Grid-Cell Intercepts: Credibility, Corroboration, and Robustness").

#' Geographic coverage of every surveillance source across Barcelona.
#'
#' For Mosquito Alert (all rows of its table, that is presences and
#' pseudoabsences, and the presences alone), the BG traps and the smart traps:
#' the number and share of Barcelona's districts, neighbourhoods, census
#' sections and land-cover classes that contain at least one of the source's
#' unique locations. The Mosquito Alert and BG records already carry the
#' geography of the polygons they fall in; the smart-trap locations carry only
#' longitude and latitude, so each trap takes the geography of the nearest point
#' of the 20 m lattice. The denominators come from the 20 m lattice of the whole
#' city, except the land-cover total, which is the number of classes found on
#' the lattice or among the Mosquito Alert rows.
#'
#' @param mosquito_alert_data Mosquito Alert table (presences and pseudoabsences).
#' @param bg_model_data BG modelling table (has `pseudo`, geography, `trap_name_lon_lat`).
#' @param smart_trap_locations Smart-trap locations (lon/lat).
#' @param prediction_points_20m 20 m lattice of the whole city (sf): the denominators,
#'   and the geography of the smart traps.
#' @return tibble, one row per source, with covered counts, totals, and percentages.
make_source_geographic_coverage <- function(mosquito_alert_data, bg_model_data,
                                            smart_trap_locations, prediction_points_20m) {
  pp_sf <- sf::st_as_sf(prediction_points_20m)
  pp    <- data.table::as.data.table(sf::st_drop_geometry(pp_sf))
  mad   <- data.table::as.data.table(mosquito_alert_data)
  bg    <- data.table::as.data.table(bg_model_data)
  if ("pseudo" %in% names(bg)) bg <- bg[!(bg$pseudo %in% TRUE)]     # real collections only: rows flagged `pseudo` are added zeros
  n_u <- function(x) data.table::uniqueN(x[!is.na(x)])

  landcover_universe <- union(
    as.character(pp$code_2018[!is.na(pp$code_2018)]),
    as.character(mad$code_2018[!is.na(mad$code_2018)])
  )
  tot <- list(districts = n_u(pp$DISTRICTE), barris = n_u(pp$BARRI),
              census = n_u(pp$census_section), landcover = length(landcover_universe))

  # Smart-trap geography: that of the nearest point of the 20 m lattice.
  stl <- sf::st_as_sf(as.data.frame(smart_trap_locations), coords = c("lon", "lat"),
                      crs = 4326, remove = FALSE)
  stl <- sf::st_transform(stl, sf::st_crs(pp_sf))
  nn  <- sf::st_nearest_feature(stl, pp_sf)
  st_geo <- pp[nn, .(DISTRICTE, BARRI, census_section, code_2018)]

  one <- function(dt, label, n_loc) {
    tibble::tibble(
      source = label, n_locations = n_loc,
      districts = n_u(dt$DISTRICTE), barris = n_u(dt$BARRI),
      census = n_u(dt$census_section), landcover = n_u(as.character(dt$code_2018))
    ) %>%
      dplyr::mutate(
        districts_total = tot$districts, barris_total = tot$barris,
        census_total = tot$census, landcover_total = tot$landcover,
        pct_districts = 100 * .data$districts / .data$districts_total,
        pct_barris    = 100 * .data$barris / .data$barris_total,
        pct_census    = 100 * .data$census / .data$census_total,
        pct_landcover = 100 * .data$landcover / .data$landcover_total
      )
  }

  ma_all  <- mad
  ma_pres <- mad[mad$presence %in% c(TRUE, 1), ]
  dplyr::bind_rows(
    one(ma_all,  "MA (all reports)",       n_u(paste(ma_all$lon, ma_all$lat))),
    one(ma_pres, "MA (presence reports)",  n_u(paste(ma_pres$lon, ma_pres$lat))),
    one(bg,      "BG traps",               n_u(bg$trap_name_lon_lat)),
    one(st_geo,  "Smart traps",            nrow(st_geo))
  )
}

# Colours of the three sources (smart traps, BG traps, Mosquito Alert) in the coverage figures.
.source_colors <- function() {
  c(ST = "#253494", BG = "#980043", MA = "#fecc5c")
}

# One neutral colour for the curves of all conditional-effect plots. It is not one of the
# source colours, so that a curve reads as a model estimate and not as a data source.
# Changing it here restyles every conditional-effect plot.
.ce_color <- function() "#3B6E9A"

# Summary of a matrix of posterior draws (rows are draws, columns are the values of `x`):
# posterior mean, median and 90% interval at each value.
.summarize_curve_draws <- function(draws, x, variable, label) {
  q <- apply(draws, 2, stats::quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)  # 90% interval
  tibble::tibble(
    variable = variable,
    label = label,
    value = x,
    estimate = colMeans(draws, na.rm = TRUE),
    lower = q[1, ],
    median = q[2, ],
    upper = q[3, ]
  )
}

# One row per day on which a BG trap was running: a collection dated `date` after
# `trapping_effort` days covers the days from date - effort + 1 to date.
.build_bg_active_days <- function(bg_obs) {
  bg_obs %>%
    dplyr::mutate(
      date = lubridate::as_date(.data$date),
      trapping_days = pmax(1L, as.integer(round(.data$trapping_effort))),
      active_date = purrr::map2(.data$date, .data$trapping_days, ~ seq(.x - .y + 1, .x, by = "day"))
    ) %>%
    tidyr::unnest("active_date")
}

#' Daily means of the smart-trap model's weather covariates from the ERA5-Land hourly record, on the
#' local calendar day (Europe/Madrid): temperature in degrees Celsius, relative humidity (Magnus
#' approximation, held between 0 and 100) and wind speed.
#' @param era5_bcn_hourly target `era5_bcn_hourly` (time_utc, t2m, d2m, u10, v10).
#' @return tibble(date, temp_2m_c, rh, windspeed, meanTM14_lag7d = NA). The lagged 14-day mean
#'   temperature is not computed here; the column is kept so that the table has the same columns
#'   as the smart-trap daily weather.
.era5_daily_weather <- function(era5_bcn_hourly) {
  e <- tibble::as_tibble(era5_bcn_hourly)
  e$date <- lubridate::as_date(lubridate::with_tz(lubridate::as_datetime(e$time_utc, tz = "UTC"), "Europe/Madrid"))   # as.Date() would ignore the time zone
  e$temp_2m_c <- K2C(e$t2m)
  e$rh <- pmin(100, pmax(0, rh_magnus(dewpoint_2m_c = K2C(e$d2m), temp_2m_c = e$temp_2m_c)))
  e$windspeed <- windspeed_from_components(e$u10, e$v10)
  e %>%
    dplyr::group_by(.data$date) %>%
    dplyr::summarise(temp_2m_c = mean(.data$temp_2m_c, na.rm = TRUE), rh = mean(.data$rh, na.rm = TRUE),
                     windspeed = mean(.data$windspeed, na.rm = TRUE), meanTM14_lag7d = NA_real_, .groups = "drop")
}

#' Summarise the habitat and the covariate ranges that the BG traps, Mosquito
#' Alert and the smart traps cover.
#'
#' Land cover for Mosquito Alert and the BG traps is read from the `code_2018`
#' that data preparation assigns to each record: the Urban Atlas class of the
#' polygon it falls in, from the 2018 or the 2021 edition according to the date
#' of the observation. This function makes no spatial join; it reads those
#' columns. Mosquito Alert is counted by unique report location (`lon`/`lat`
#' from `mosquito_alert_data`) and the BG traps by unique trap location, so the
#' two are counted in the same way. Land-cover classes are grouped by the first
#' three digits of their code.
#'
#' @param ma_model_data Mosquito Alert modelling table, used only for the
#'   weather at each report (`temp_2m_c`, `rh`, `windspeed`, `meanTM14_lag7d`).
#' @param mosquito_alert_data Mosquito Alert table before modelling, with each
#'   report's `lon`/`lat`, `code_2018` and `dist_nearest_private_green`.
#' @param bg_model_data BG modelling table with `code_2018`,
#'   `trap_name_lon_lat`, and `dist_nearest_private_green`.
#' @param sts_hourly_citywide_data Hourly modelling data of the smart traps
#'   (for the daily weather of the smart-trap days).
#' @param landcover_codes Land-cover code lookup (`Code`, `Name`).
#' @param era5_bcn_hourly Optional hourly ERA5-Land record (target
#'   `era5_bcn_hourly`). When given, the BG trap-days take their weather from it;
#'   otherwise from the smart-trap days.
#' @return Named list: `landcover` (unique locations by land-cover group and
#'   source), `continuous` (quantiles of each continuous covariate by source)
#'   and `continuous_long` (the values behind them).
make_source_coverage_summary <- function(ma_model_data,
                                         mosquito_alert_data,
                                         bg_model_data,
                                         sts_hourly_citywide_data,
                                         landcover_codes,
                                         era5_bcn_hourly = NULL) {
  stopifnot(!is.null(ma_model_data), nrow(ma_model_data) > 0)
  stopifnot(!is.null(mosquito_alert_data), nrow(mosquito_alert_data) > 0)
  stopifnot(!is.null(bg_model_data), nrow(bg_model_data) > 0)
  stopifnot(!is.null(sts_hourly_citywide_data), nrow(sts_hourly_citywide_data) > 0)
  stopifnot(all(c("lon", "lat", "code_2018") %in% names(mosquito_alert_data)))

  # Mosquito Alert presences, one row per report with its own coordinates. `code_2018`
  # is the Urban Atlas class of the polygon the report falls in, assigned in data
  # preparation; it is not looked up from a grid.
  ma_reports <- mosquito_alert_data %>%
    dplyr::filter(.data$presence %in% TRUE) %>%
    dplyr::mutate(
      date = lubridate::as_date(.data$date),
      lon = as.numeric(.data$lon),
      lat = as.numeric(.data$lat),
      # A unique location is a distinct pair of coordinates at full precision:
      # nearby points are not merged.
      loc_id = paste(.data$lon, .data$lat, sep = "_")
    )

  # The weather at each report comes from the Mosquito Alert modelling table, which
  # carries the daily ERA5 covariates for every report over the full period.
  ma_weather <- ma_model_data %>%
    dplyr::filter(.data$presence %in% c(1, TRUE))

  bg_obs <- if ("pseudo" %in% names(bg_model_data)) {
    bg_model_data %>% dplyr::filter(!.data$pseudo)
  } else {
    bg_model_data
  }
  bg_obs <- bg_obs %>%
    dplyr::mutate(date = lubridate::as_date(.data$date))

  st_daily_weather <- sts_hourly_citywide_data %>%
    dplyr::mutate(date = lubridate::as_date(.data$date_local)) %>%
    dplyr::group_by(.data$date) %>%
    dplyr::summarise(
      temp_2m_c = mean(.data$temp_2m_c, na.rm = TRUE),
      rh = mean(.data$rh, na.rm = TRUE),
      windspeed = mean(.data$windspeed, na.rm = TRUE),
      meanTM14_lag7d = mean(.data$meanTM14_lag7d, na.rm = TRUE),
      .groups = "drop"
    )

  # BG trap-days take their weather from the ERA5-Land record when it is supplied. The fallback, the
  # weather of the smart-trap days, leaves every trap-day before the smart-trap network existed (all
  # of 2018) without weather, and those days then drop out of the comparison.
  bg_daily_weather <- if (is.null(era5_bcn_hourly)) st_daily_weather else .era5_daily_weather(era5_bcn_hourly)
  bg_active_days <- .build_bg_active_days(bg_obs) %>%
    dplyr::left_join(bg_daily_weather, by = c("active_date" = "date"))

  landcover_lookup <- landcover_codes %>%
    dplyr::transmute(code_2018 = as.character(.data$Code), landcover = .data$Name) %>%
    dplyr::mutate(code_group = stringr::str_sub(.data$code_2018, 1, 3))

  landcover_group_lookup <- landcover_lookup %>%
    dplyr::group_by(.data$code_group) %>%
    dplyr::summarise(
      landcover_group = dplyr::first(.data$landcover),
      .groups = "drop"
    )

  ma_landcover <- ma_reports %>%
    dplyr::filter(!is.na(.data$code_2018)) %>%
    dplyr::mutate(code_group = stringr::str_sub(as.character(.data$code_2018), 1, 3)) %>%
    dplyr::group_by(.data$code_group) %>%
    dplyr::summarise(n_ma = dplyr::n_distinct(.data$loc_id), .groups = "drop") %>%
    dplyr::mutate(pct_ma = .data$n_ma / sum(.data$n_ma))

  bg_landcover <- bg_obs %>%
    dplyr::filter(!is.na(.data$code_2018)) %>%
    dplyr::mutate(code_group = stringr::str_sub(as.character(.data$code_2018), 1, 3)) %>%
    dplyr::group_by(.data$code_group) %>%
    dplyr::summarise(n_bg = dplyr::n_distinct(.data$trap_name_lon_lat), .groups = "drop") %>%
    dplyr::mutate(pct_bg = .data$n_bg / sum(.data$n_bg))

  landcover_summary <- dplyr::full_join(ma_landcover, bg_landcover, by = "code_group") %>%
    dplyr::left_join(landcover_group_lookup, by = "code_group") %>%
    dplyr::mutate(
      n_ma = dplyr::coalesce(.data$n_ma, 0L),
      n_bg = dplyr::coalesce(.data$n_bg, 0L),
      pct_ma = dplyr::coalesce(.data$pct_ma, 0),
      pct_bg = dplyr::coalesce(.data$pct_bg, 0),
      ma_present = .data$n_ma > 0,
      bg_present = .data$n_bg > 0,
      added_by_ma = .data$ma_present & !.data$bg_present,
      added_by_bg = .data$bg_present & !.data$ma_present
    ) %>%
    dplyr::arrange(dplyr::desc(.data$ma_present), dplyr::desc(.data$n_ma), dplyr::desc(.data$n_bg), .data$code_group)

  ma_spatial <- ma_reports %>%
    dplyr::filter(!is.na(.data$dist_nearest_private_green)) %>%
    dplyr::distinct(.data$loc_id, .keep_all = TRUE) %>%
    dplyr::transmute(source = "MA", dist_nearest_private_green = .data$dist_nearest_private_green)

  bg_spatial <- bg_obs %>%
    dplyr::group_by(.data$trap_name_lon_lat) %>%
    dplyr::summarise(dist_nearest_private_green = dplyr::first(.data$dist_nearest_private_green), .groups = "drop") %>%
    dplyr::mutate(source = "BG")

  continuous_long <- dplyr::bind_rows(
    ma_spatial %>%
      dplyr::transmute(
        source = .data$source,
        dist_nearest_private_green = .data$dist_nearest_private_green,
        temp_2m_c = NA_real_,
        rh = NA_real_,
        windspeed = NA_real_,
        meanTM14_lag7d = NA_real_
      ),
    bg_spatial %>%
      dplyr::transmute(
        source = .data$source,
        dist_nearest_private_green = .data$dist_nearest_private_green,
        temp_2m_c = NA_real_,
        rh = NA_real_,
        windspeed = NA_real_,
        meanTM14_lag7d = NA_real_
      ),
    ma_weather %>%
      dplyr::transmute(
        source = "MA",
        dist_nearest_private_green = NA_real_,
        temp_2m_c = .data$temp_2m_c,
        rh = .data$rh,
        windspeed = .data$windspeed,
        meanTM14_lag7d = .data$meanTM14_lag7d
      ),
    bg_active_days %>%
      dplyr::transmute(
        source = "BG",
        dist_nearest_private_green = NA_real_,
        temp_2m_c = .data$temp_2m_c,
        rh = .data$rh,
        windspeed = .data$windspeed,
        meanTM14_lag7d = .data$meanTM14_lag7d
      ),
    st_daily_weather %>%
      dplyr::transmute(
        source = "ST",
        dist_nearest_private_green = NA_real_,
        temp_2m_c = .data$temp_2m_c,
        rh = .data$rh,
        windspeed = .data$windspeed,
        meanTM14_lag7d = .data$meanTM14_lag7d
      )
  ) %>%
    tidyr::pivot_longer(
      cols = -"source",
      names_to = "variable",
      values_to = "value"
    )

  continuous_summary <- continuous_long %>%
    dplyr::filter(!is.na(.data$value)) %>%
    dplyr::group_by(.data$variable, .data$source) %>%
    dplyr::summarise(
      n = dplyr::n(),
      min = min(.data$value, na.rm = TRUE),
      q05 = as.numeric(stats::quantile(.data$value, 0.05, na.rm = TRUE, names = FALSE)),
      q25 = as.numeric(stats::quantile(.data$value, 0.25, na.rm = TRUE, names = FALSE)),
      median = stats::median(.data$value, na.rm = TRUE),
      q75 = as.numeric(stats::quantile(.data$value, 0.75, na.rm = TRUE, names = FALSE)),
      q95 = as.numeric(stats::quantile(.data$value, 0.95, na.rm = TRUE, names = FALSE)),
      max = max(.data$value, na.rm = TRUE),
      .groups = "drop"
    )

  list(
    landcover = landcover_summary,
    continuous = continuous_summary,
    continuous_long = continuous_long
  )
}

#' Figure of land-cover coverage: the number of unique locations in each
#' land-cover group, for the Mosquito Alert presences and for the BG traps.
#' Writes the PNG to `path_to_article_plots` and returns its path.
make_source_coverage_landcover_plot <- function(source_coverage_summary,
                                                path_to_article_plots,
                                                file_name = "source_coverage_landcover.png") {
  stopifnot(is.list(source_coverage_summary), !is.null(source_coverage_summary$landcover))

  source_colors <- .source_colors()
  landcover_df <- source_coverage_summary$landcover %>%
    dplyr::transmute(
      code_group = .data$code_group,
      landcover = dplyr::if_else(is.na(.data$landcover_group), .data$code_group, paste0(.data$code_group, " - ", .data$landcover_group)),
      `MA presences` = .data$n_ma,
      `MA presences pct` = .data$pct_ma,
      `BG traps` = .data$n_bg,
      `BG traps pct` = .data$pct_bg
    )

  plot_df <- dplyr::bind_rows(
    landcover_df %>%
      dplyr::transmute(code_group = .data$code_group, landcover = .data$landcover, source = "MA presences", n = .data$`MA presences`, pct = .data$`MA presences pct`),
    landcover_df %>%
      dplyr::transmute(code_group = .data$code_group, landcover = .data$landcover, source = "BG traps", n = .data$`BG traps`, pct = .data$`BG traps pct`)
  ) %>%
    dplyr::mutate(
      source = factor(.data$source, levels = c("BG traps", "MA presences"))
    )

  order_df <- plot_df %>%
    dplyr::group_by(.data$landcover) %>%
    dplyr::summarise(total_n = sum(.data$n, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(.data$total_n)
  plot_df$landcover <- factor(plot_df$landcover, levels = order_df$landcover)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$n, y = .data$landcover, fill = .data$source)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.7), width = 0.62) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$n),
      position = ggplot2::position_dodge(width = 0.7),
      hjust = -0.15,
      size = 2.9
    ) +
    ggplot2::scale_fill_manual(values = c(`BG traps` = source_colors[["BG"]], `MA presences` = source_colors[["MA"]])) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Unique locations", y = NULL, fill = NULL) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 10),
      axis.text.y = ggplot2::element_text(size = 12),
      legend.position = "bottom"
    )

  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(plot = p, filename = this_path, width = 9.5, height = 7.5)
  this_path
}

#' Figure of covariate coverage: by source, the density of the distance to
#' private green space (over the unique locations of the Mosquito Alert
#' presences and of the BG traps) and of each weather covariate (over the
#' Mosquito Alert presences, the days on which BG traps ran and the smart-trap
#' days). Writes the PNG to `path_to_article_plots` and returns its path.
make_source_coverage_continuous_plot <- function(source_coverage_summary,
                                                 path_to_article_plots,
                                                 file_name = "source_coverage_continuous.png") {
  stopifnot(is.list(source_coverage_summary), !is.null(source_coverage_summary$continuous_long))

  source_colors <- .source_colors()
  var_labels <- c(
    dist_nearest_private_green = "Distance to private green (m)",
    temp_2m_c = "Temperature (C)",
    rh = "Relative humidity (%)",
    windspeed = "Wind speed (m/s)",
    meanTM14_lag7d = "14-day mean temp, lag 7d (C)"
  )

  plot_df <- source_coverage_summary$continuous_long %>%
    dplyr::filter(!is.na(.data$value)) %>%
    dplyr::mutate(
      source = factor(.data$source, levels = c("BG", "MA", "ST"), labels = c("BG traps", "MA presences", "ST daily support")),
      variable = factor(.data$variable, levels = names(var_labels), labels = unname(var_labels))
    )

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$value, color = .data$source, fill = .data$source)) +
    ggplot2::geom_density(alpha = 0.18, linewidth = 0.85, adjust = 1.1) +
    ggplot2::facet_wrap(~ .data$variable, scales = "free", ncol = 2) +
    ggplot2::scale_color_manual(values = c(
      `BG traps` = source_colors[["BG"]],
      `MA presences` = source_colors[["MA"]],
      `ST daily support` = source_colors[["ST"]]
    )) +
    ggplot2::scale_fill_manual(values = c(
      `BG traps` = source_colors[["BG"]],
      `MA presences` = source_colors[["MA"]],
      `ST daily support` = source_colors[["ST"]]
    )) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = NULL, y = "Density", color = NULL, fill = NULL) +
    ggplot2::theme(legend.position = "bottom")

  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(plot = p, filename = this_path, width = 9.5, height = 7.5)
  this_path
}

#' Rug of observed values for a conditional-effect panel: at most `max_n` ticks
#' (a sample with a fixed seed), so that dense data do not merge into a solid
#' bar, and only the values within the displayed range.
.ce_obs_rug <- function(vals, lo, hi, max_n = 400L, alpha = 0.3) {
  vals <- vals[is.finite(vals) & vals >= lo & vals <= hi]
  if (!length(vals)) return(NULL)
  if (length(vals) > max_n) {
    set.seed(1L)
    vals <- sample(vals, max_n)
  }
  ggplot2::geom_rug(data = data.frame(value = vals), ggplot2::aes(x = .data$value),
                    inherit.aes = FALSE, sides = "b", alpha = alpha,
                    length = ggplot2::unit(0.035, "npc"))
}

# Panels for the figure of the Mosquito Alert model's fixed effects: the conditional effect of the
# smart-trap signal (p_st), that of the distance to private green space (p_dgr), and a heatmap of the
# probability over both (p_heat). Each curve is the inverse logit of the fixed part of the linear
# predictor over the 2nd to 98th percentile of its covariate, with the other covariate at its median
# and every random effect at zero. The 90% band (1.645 standard deviations on the logit scale)
# combines the posterior standard deviations of the coefficients as if they were independent.
.ma_fixed_effects_components <- function(ma_model_inla, ma_model_data) {
  stopifnot(!is.null(ma_model_inla$fit), !is.null(ma_model_inla$meta))
  stopifnot(!is.null(ma_model_data), nrow(ma_model_data) > 0)

  fx <- ma_model_inla$fit$summary.fixed
  b0 <- fx["(Intercept)", "mean"]
  s0 <- fx["(Intercept)", "sd"]
  b_st <- fx["st_z", "mean"]
  s_st <- fx["st_z", "sd"]
  b_dgr <- fx["dgr_z", "mean"]
  s_dgr <- fx["dgr_z", "sd"]
  # The model has no interaction between the two covariates. A fit that has one (`st_z:dgr_z`)
  # is handled; without it the coefficient is 0 and the joint surface is additive on the logit scale.
  b_ix <- if ("st_z:dgr_z" %in% rownames(fx)) fx["st_z:dgr_z", "mean"] else 0
  s_ix <- if ("st_z:dgr_z" %in% rownames(fx)) fx["st_z:dgr_z", "sd"] else 0

  st_range <- stats::quantile(ma_model_data$st_hr_total_pp, probs = c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  dgr_range <- stats::quantile(ma_model_data$dist_nearest_private_green, probs = c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  st_grid <- seq(st_range[[1]], st_range[[2]], length.out = 121)
  dgr_grid <- seq(dgr_range[[1]], dgr_range[[2]], length.out = 121)

  dgr_med <- stats::median(ma_model_data$dist_nearest_private_green, na.rm = TRUE)
  st_med <- stats::median(ma_model_data$st_hr_total_pp, na.rm = TRUE)

  st_z <- (st_grid - ma_model_inla$meta$st_mu) / ma_model_inla$meta$st_sd
  dgr_med_z <- (dgr_med - ma_model_inla$meta$dgr_mu) / ma_model_inla$meta$dgr_sd
  eta_st <- b0 + b_st * st_z + b_dgr * dgr_med_z + b_ix * st_z * dgr_med_z
  sd_st <- sqrt(s0^2 + (st_z * s_st)^2 + (dgr_med_z * s_dgr)^2 + (st_z * dgr_med_z * s_ix)^2)
  df_st <- tibble::tibble(
    variable = "ST temporal signal",
    value = st_grid,
    estimate = stats::plogis(eta_st),
    lower = stats::plogis(eta_st - 1.645 * sd_st),
    upper = stats::plogis(eta_st + 1.645 * sd_st)
  )

  dgr_z <- (dgr_grid - ma_model_inla$meta$dgr_mu) / ma_model_inla$meta$dgr_sd
  st_med_z <- (st_med - ma_model_inla$meta$st_mu) / ma_model_inla$meta$st_sd
  eta_dgr <- b0 + b_st * st_med_z + b_dgr * dgr_z + b_ix * st_med_z * dgr_z
  sd_dgr <- sqrt(s0^2 + (st_med_z * s_st)^2 + (dgr_z * s_dgr)^2 + (st_med_z * dgr_z * s_ix)^2)
  df_dgr <- tibble::tibble(
    variable = "Private-green distance",
    value = dgr_grid,
    estimate = stats::plogis(eta_dgr),
    lower = stats::plogis(eta_dgr - 1.645 * sd_dgr),
    upper = stats::plogis(eta_dgr + 1.645 * sd_dgr)
  )

  heat_df <- tidyr::expand_grid(st_hr_total_pp = st_grid, dist_nearest_private_green = dgr_grid) %>%
    dplyr::mutate(
      st_z = (.data$st_hr_total_pp - ma_model_inla$meta$st_mu) / ma_model_inla$meta$st_sd,
      dgr_z = (.data$dist_nearest_private_green - ma_model_inla$meta$dgr_mu) / ma_model_inla$meta$dgr_sd,
      eta = b0 + b_st * .data$st_z + b_dgr * .data$dgr_z + b_ix * .data$st_z * .data$dgr_z,
      probability = stats::plogis(.data$eta)
    )

  p_st <- ggplot2::ggplot(df_st, ggplot2::aes(x = .data$value, y = .data$estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = .ce_color(), alpha = 0.2) +
    ggplot2::geom_line(color = .ce_color(), linewidth = 0.9) +
    .ce_obs_rug(as.numeric(ma_model_data$st_hr_total_pp), st_range[[1]], st_range[[2]]) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Smart-trap temporal signal", y = "Predicted MA presence probability")

  p_dgr <- ggplot2::ggplot(df_dgr, ggplot2::aes(x = .data$value, y = .data$estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = .ce_color(), alpha = 0.2) +
    ggplot2::geom_line(color = .ce_color(), linewidth = 0.9) +
    .ce_obs_rug(as.numeric(ma_model_data$dist_nearest_private_green), dgr_range[[1]], dgr_range[[2]]) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Distance to private green (m)", y = "Predicted MA presence probability")

  p_heat <- ggplot2::ggplot(heat_df, ggplot2::aes(x = .data$st_hr_total_pp, y = .data$dist_nearest_private_green, fill = .data$probability)) +
    ggplot2::geom_raster() +
    ggplot2::geom_contour(ggplot2::aes(z = .data$probability), colour = "white", alpha = 0.6, linewidth = 0.3, bins = 8) +
    ggplot2::scale_fill_viridis_c(option = "C", name = "P(presence)") +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Smart-trap temporal signal",
      y = "Distance to private green (m)"
    )

  list(p_st = p_st, p_dgr = p_dgr, p_heat = p_heat)
}

#' Figure of the conditional effects of the Mosquito Alert model: the predicted
#' presence probability against the smart-trap signal and against the distance
#' to private green space, side by side. Writes the PNG to
#' `path_to_article_plots` and returns its path.
make_ma_model_main_fixed_effects <- function(ma_model_inla,
                                             ma_model_data,
                                             path_to_article_plots,
                                             file_name = "ma_model_main_fixed_effects.png") {
  cmp <- .ma_fixed_effects_components(ma_model_inla, ma_model_data)
  # The model has no interaction (st_z:dgr_z), so the joint surface of P(presence)
  # is an additive combination of the two curves on the logit scale and adds no
  # information: only the two conditional-effect panels are shown.
  combo <- cowplot::plot_grid(cmp$p_st, cmp$p_dgr, ncol = 2)

  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(plot = combo, filename = this_path, width = 10, height = 4.5)
  this_path
}

#' Figure of the land-cover random intercepts of the Mosquito Alert model:
#' posterior mean and 90% interval of each class. With `show = "credible"` only
#' the classes whose 90% interval excludes zero are drawn; any other value draws
#' all classes. Writes the PNG to `path_to_article_plots` and returns its path.
make_ma_model_main_landcover_RIs <- function(ma_model_inla,
                                             landcover_codes,
                                             path_to_article_plots,
                                             file_name = "ma_model_main_landcover_RIs.png",
                                             show = "credible") {
  stopifnot(!is.null(ma_model_inla$fit$summary.random$code_2018))

  landcover_lookup <- landcover_codes %>%
    dplyr::transmute(code_2018 = as.character(.data$Code), landcover = .data$Name)

  re_df <- ma_model_inla$fit$summary.random$code_2018 %>%
    as.data.frame() %>%
    tibble::as_tibble() %>%
    rename(code_2018 = ID) %>%
    dplyr::left_join(landcover_lookup, by = "code_2018") %>%
    dplyr::mutate(label = dplyr::if_else(is.na(.data$landcover), .data$code_2018, paste0(.data$code_2018, " - ", .data$landcover)))

  if(show == "credible") {
    re_df = re_df |> filter(sign(.data$`0.05quant`) == sign(.data$`0.95quant`))
  }

  p <- ggplot2::ggplot(re_df, ggplot2::aes(x = .data$mean, y = stats::reorder(.data$label, .data$mean))) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$`0.05quant`, xmax = .data$`0.95quant`), height = 0) +
    ggplot2::geom_point(color = "black", size = 1.7) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Estimated landcover random intercept", y = NULL)

  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(plot = p, filename = this_path, width = 10, height = 8.5)
  this_path
}

#' Figure of the conditional effects of the BG trap model: the expected count
#' against the local Mosquito Alert probability (eta) and against trapping
#' effort, population-level, with the other covariates at reference values.
#' Writes the PNG to `path_to_article_plots` and returns its path.
make_bg_model_main_CEs <- function(bg_ma_model,
                                   path_to_article_plots,
                                   file_name = "bg_model_main_CEs_full.png") {
  stopifnot(inherits(bg_ma_model, "brmsfit"))

  model_data <- bg_ma_model$data
  stopifnot(!is.null(model_data), nrow(model_data) > 0)

  scalers <- attr(bg_ma_model, "bg_ma_model_scalers")
  if (is.null(scalers)) {
    stop("make_bg_model_main_CEs(): bg_ma_model is missing scaler metadata")
  }

  base <- model_data[1, , drop = FALSE]
  base$females <- if ("females" %in% names(base)) 0 else NULL
  if ("trap_year" %in% names(base)) base$trap_year <- model_data$trap_year[[1]]
  if ("mean_ma_eta_sd_z" %in% names(base)) {
    fill_sd <- stats::median(model_data$mean_ma_eta_sd_z[is.finite(model_data$mean_ma_eta_sd_z) & model_data$mean_ma_eta_sd_z > 0], na.rm = TRUE)
    if (!is.finite(fill_sd) || fill_sd <= 0) fill_sd <- 0.1
    base$mean_ma_eta_sd_z <- fill_sd
  }

  if ("mean_ma_eta_z" %in% names(base)) base$mean_ma_eta_z <- 0
  if ("MA_total_7d_zero" %in% names(base)) base$MA_total_7d_zero <- 0   # reference = in-season
  if ("st_log_z" %in% names(base)) base$st_log_z <- bg_ref_st_log_z(bg_ma_model, "mean")   # zero-inflation part at the average log signal
  if ("trapping_effort_z" %in% names(base)) base$trapping_effort_z <- 0
  if ("trapping_effort_z2" %in% names(base)) base$trapping_effort_z2 <- 0
  if ("trapping_effort" %in% names(base)) {
    base$trapping_effort <- stats::median(model_data$trapping_effort, na.rm = TRUE)
  }

  eta_z_vals <- as.numeric(model_data$mean_ma_eta_z)
  eta_z_vals <- eta_z_vals[is.finite(eta_z_vals)]
  eta_z_rng <- stats::quantile(eta_z_vals, probs = c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  eta_z_grid <- seq(eta_z_rng[[1]], eta_z_rng[[2]], length.out = 121)
  eta_grid <- eta_z_grid * scalers$mean_ma_eta$sd + scalers$mean_ma_eta$mean
  nd_eta <- base[rep(1, length(eta_grid)), , drop = FALSE]
  if ("mean_ma_mean_eta" %in% names(nd_eta)) nd_eta$mean_ma_mean_eta <- eta_grid
  nd_eta$mean_ma_eta_z <- eta_z_grid
  # A conditional effect is the expected count at a given local Mosquito Alert
  # probability, so the me() covariate is held at that value
  # (bg_epred_latent_eta()). Calling posterior_epred directly makes brms draw a
  # fresh latent eta per row from N(value, mean_ma_eta_sd_z), which (a) turns
  # the curve into a draw from the measurement model rather than the effect
  # itself, (b) inflates the mean by exp(0.5 b^2 s^2), and (c) makes the
  # interval depend on the seed, much wider and poorly reproducible.
  eta_draws <- bg_epred_latent_eta(bg_ma_model, nd_eta, re_formula = NA, prepared = TRUE)
  df_eta <- .summarize_curve_draws(eta_draws, eta_grid, "Local Mosquito Alert probability (eta)", "Expected BG count")

  te_z_vals <- as.numeric(model_data$trapping_effort_z)
  te_z_vals <- te_z_vals[is.finite(te_z_vals)]
  # The full observed range, with a rug of the observed efforts to show the
  # support. Nearly 9 in 10 deployments last a week or less and very few
  # collections exceed three weeks, so the declining segment beyond about four
  # weeks rests on a handful of points. Refitting without the longest
  # deployments leaves the reported quantities essentially unchanged and moves
  # the fitted turning point by about a week (scripts/bg_effort_tail_refit_run11.R).
  # The figure's legend states these caveats.
  te_z_rng <- range(te_z_vals, na.rm = TRUE)
  te_z_grid <- seq(te_z_rng[[1]], te_z_rng[[2]], length.out = 121)
  te_grid <- pmax(1, te_z_grid * scalers$trapping_effort$sd + scalers$trapping_effort$mean)
  nd_te <- base[rep(1, length(te_grid)), , drop = FALSE]
  if ("trapping_effort" %in% names(nd_te)) nd_te$trapping_effort <- te_grid
  if ("trapping_effort_z" %in% names(nd_te)) {
    nd_te$trapping_effort_z <- te_z_grid
  }
  if ("trapping_effort_z2" %in% names(nd_te)) {
    nd_te$trapping_effort_z2 <- nd_te$trapping_effort_z^2
  }
  te_draws <- bg_epred_latent_eta(bg_ma_model, nd_te, re_formula = NA, prepared = TRUE)
  df_te <- .summarize_curve_draws(te_draws, te_grid, "Trapping effort", "Expected BG count")

  # Two panels: the effect of the local Mosquito Alert probability (eta) on the
  # mean (A) and that of trapping effort (B). eta is the Mosquito Alert model's
  # prediction for the point and day (spatial and temporal, through the
  # smart-trap signal) on the logit scale: the full local probability, not a
  # spatial-only suitability. The model has no off-season flag built from raw
  # Mosquito Alert counts (such a flag is open to manipulation and unavailable
  # for forecasts, and eta carries the low-count structure) and no dependence of
  # the dispersion on eta, which is not credible; overdispersion is a constant
  # negative binomial shape.
  ce_panel <- function(df, xlab, rug_vals = NULL) {
    g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$value, y = .data$estimate)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                           fill = .ce_color(), alpha = 0.18) +
      ggplot2::geom_line(color = .ce_color(), linewidth = 0.9) +
      ggplot2::theme_bw() +
      ggplot2::labs(x = xlab, y = df$label[[1]])
    if (!is.null(rug_vals)) {
      r <- .ce_obs_rug(rug_vals, min(df$value), max(df$value))
      if (!is.null(r)) g <- g + r
    }
    g
  }
  te_obs <- if ("trapping_effort" %in% names(model_data)) {
    as.numeric(model_data$trapping_effort)
  } else {
    as.numeric(model_data$trapping_effort_z) * scalers$trapping_effort$sd +
      scalers$trapping_effort$mean
  }
  eta_obs <- as.numeric(model_data$mean_ma_eta_z) * scalers$mean_ma_eta$sd +
    scalers$mean_ma_eta$mean
  combo <- cowplot::plot_grid(
    ce_panel(df_eta, "Local Mosquito Alert probability (η)", rug_vals = eta_obs[is.finite(eta_obs)]),
    ce_panel(df_te, "Trapping effort (days)", rug_vals = te_obs[is.finite(te_obs)]),
    nrow = 1, ncol = 2, labels = "AUTO", label_size = 14)
  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(plot = combo, filename = this_path, width = 10, height = 4.2)
  this_path
}

#' Conditional expected BG count at given local Mosquito Alert presence probabilities.
#'
#' Makes the conditional-effect numbers the article quotes (expected counts at
#' given values of the Mosquito Alert probability) with their conventions
#' explicit: the reference trapping effort is the mean of the training data
#' (trapping_effort_z = 0); predictions are population-level only
#' (`re_formula = NA`, so no trap-year intercept); eta is supplied on the logit
#' scale; and the me() covariate is held at the given value rather than
#' resampled (see bg_epred_latent_eta()).
#'
#' @param bg_ma_model Fitted BG trap model (brmsfit).
#' @param ma_probs Local Mosquito Alert presence probabilities to evaluate.
#' @param probs Lower/upper quantiles for the interval (default 90%).
#' @param file Optional CSV path; when given the file is written and returned.
#' @return data.frame, one row per `ma_probs` value.
make_bg_model_ce_table <- function(bg_ma_model, ma_probs = c(0.25, 0.65),
                                   probs = c(0.05, 0.95), file = NULL) {
  stopifnot(inherits(bg_ma_model, "brmsfit"))
  sc <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)
  if (is.null(sc)) stop("make_bg_model_ce_table(): model is missing scaler metadata")
  md <- bg_ma_model$data
  base <- md[1, , drop = FALSE]
  if ("females" %in% names(base)) base$females <- 0
  base$trapping_effort_z <- 0        # z = 0 is the mean effort of the training data
  base$trapping_effort_z2 <- 0
  if ("trapping_effort" %in% names(base)) base$trapping_effort <- sc$trapping_effort$mean
  if ("MA_total_7d_zero" %in% names(base)) base$MA_total_7d_zero <- 0
  if ("st_log_z" %in% names(base)) base$st_log_z <- bg_ref_st_log_z(bg_ma_model, "mean")

  out <- do.call(rbind, lapply(ma_probs, function(p) {
    eta <- stats::qlogis(p)
    nd <- base
    if ("mean_ma_mean_eta" %in% names(nd)) nd$mean_ma_mean_eta <- eta
    nd$mean_ma_eta_z <- (eta - sc$mean_ma_eta$mean) / sc$mean_ma_eta$sd
    d <- bg_epred_latent_eta(bg_ma_model, nd, re_formula = NA, prepared = TRUE)[, 1]
    q <- stats::quantile(d, probs, names = FALSE)
    data.frame(ma_prob = p, eta_logit = eta,
               effort_ref_days = as.numeric(sc$trapping_effort$mean),
               median = stats::median(d), mean = mean(d),
               lower = q[[1]], upper = q[[2]],
               level = sprintf("%g%%", 100 * (probs[[2]] - probs[[1]])))
  }))
  if (!is.null(file)) { data.table::fwrite(out, file); return(file) }
  out
}

#' Robustness to the concentration of reports in few participants: grid-cell
#' random intercepts of the model fit on all data against those of the refits
#' with reports collapsed by participant.
#'
#' The Mosquito Alert model treats every report as an observation, so a
#' participant who reports many times from one cell contributes many presences
#' there. Each refit collapses presences to at most one per (participant, 400 m
#' cell, period), with period a day, a week or a year, which makes a
#' participant-period the unit of evidence; the figure compares the resulting
#' grid-cell random intercepts with those of the model fit on all data.
#' Collapsing by day barely affects a participant who reports daily; collapsing
#' by week or year does.
#'
#' @param ma_full The Mosquito Alert model fit on all data (`MA_MODEL_MAIN`).
#' @param ma_dedup A single collapsed refit, or a named list of them
#'   (names become panel labels, e.g. list(day = ..., week = ..., year = ...)).
#' @param path_to_article_plots Output directory.
#' @param file_name Output PNG name.
#' @param n_top Number of top cells (by the intercept of the model fit on all
#'   data) to highlight.
#' @param label_fmt Format of the panel label; `%s` takes the period.
#' @return Path to the saved PNG.
make_ma_dedup_ri_comparison <- function(ma_full, ma_dedup, path_to_article_plots,
                                        file_name = "ma_dedup_ri_comparison.png",
                                        n_top = 15L,
                                        label_fmt = "<= 1 report per user-cell-%s") {
  if (!is.null(ma_dedup$fit)) ma_dedup <- list(day = ma_dedup)
  N <- length(ma_full$meta$all_ids)
  ef <- ma_full$fit$summary.random$node1$mean[seq_len(N)]
  topf <- order(ef, decreasing = TRUE)[seq_len(n_top)]
  df <- data.table::rbindlist(lapply(names(ma_dedup), function(u) {
    ed <- ma_dedup[[u]]$fit$summary.random$node1$mean[seq_len(N)]
    r  <- stats::cor(ef, ed); rs <- stats::cor(ef, ed, method = "spearman")
    topd <- order(ed, decreasing = TRUE)[seq_len(n_top)]
    data.table::data.table(
      unit = u, full = ef, dedup = ed, top = seq_len(N) %in% topf,
      lab = sprintf(paste0(label_fmt, "\nr = %.2f, Spearman = %.2f, top-%d retained %d/%d"),
                    u, r, rs, n_top, length(intersect(topf, topd)), n_top))
  }))
  df[, lab := factor(lab, levels = unique(lab))]
  rng <- range(c(df$full, df$dedup), na.rm = TRUE)
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$full, .data$dedup)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$top), alpha = 0.6, size = 1.2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = .ce_color()),
      labels = c("other cells", sprintf("top-%d (full model)", n_top)), name = NULL) +
    ggplot2::facet_wrap(~lab, nrow = 1) +
    ggplot2::coord_equal(xlim = rng, ylim = rng) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(x = "Grid random intercept (full model)",
                  y = "Grid random intercept (reporter-period refit)")
  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(this_path, p, width = 3.6 * length(ma_dedup) + 0.6, height = 4.6, dpi = 150)
  this_path
}

#' Stability of the top cells when reports are collapsed by participant.
#'
#' Ranks every grid cell by its mean predicted presence probability over
#' `years` (from `citywide_pred`) in the model fit on all data and in each
#' collapsed refit, and writes a table with the ranks and the top-decile
#' membership under each. Cells whose membership depends on the collapse are
#' the ones that rest on a few prolific participants.
#'
#' @inheritParams make_ma_dedup_ri_comparison
#' @param out_csv Where to write the table.
#' @param years Years averaged for the ranking.
#' @return `out_csv`.
make_ma_dedup_riskzone_table <- function(ma_full, ma_dedup, out_csv, years = 2018:2025) {
  rk <- function(m, tag) {
    cp <- data.table::as.data.table(m$citywide_pred)[year %in% years]
    x <- cp[, .(p = mean(p)), by = grid_ID]
    x[, grid_ID := as.character(grid_ID)]
    x[, paste0("rank_", tag) := data.table::frank(-p, ties.method = "min")]
    x[, paste0("p_", tag) := round(p, 4)][, p := NULL]
    x
  }
  tab <- rk(ma_full, "full")
  for (u in names(ma_dedup)) tab <- merge(tab, rk(ma_dedup[[u]], u), by = "grid_ID", all = TRUE)
  K <- ceiling(0.10 * nrow(tab))
  for (tag in c("full", names(ma_dedup))) tab[, paste0("top10pct_", tag) := get(paste0("rank_", tag)) <= K]
  tab[, in_all_units := Reduce(`&`, lapply(c("full", names(ma_dedup)), function(t) get(paste0("top10pct_", t))))]
  data.table::setorder(tab, rank_full)
  dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(tab, out_csv)
  out_csv
}

#' Distinct participants per grid cell (counts only), from the extract of
#' reports from Mosquito Alert's internal interface.
#'
#' Uses the same join as scripts/refresh_zone_notes.R: validated
#' \emph{Ae. albopictus} reports (result_taxon_id 112) are assigned to grid
#' cells by point-in-polygon, and only counts of distinct participant
#' identifiers are returned; the identifiers themselves never leave this
#' function. The counts feed the corroboration gate of the reliability
#' standard: a cell's evidence must not rest on a single participant. The
#' extract is not public (see `docs/data-inputs.md`).
#'
#' @param malert_api_path Path to the CSV extract of reports.
#' @param car_grid Grid polygons (sf) with `grid_ID`.
#' @param min_year Reports before this year are dropped from all three counts.
#' @return data.table: grid_ID, api_reports, distinct_users, report_years
#'   (distinct calendar years with validated reports, from `min_year` on).
#'   Both counts feed the corroboration gate: evidence from more than one
#'   participant and more than one season.
make_ma_cell_user_counts <- function(malert_api_path, car_grid, min_year = 2018L) {
  r <- data.table::fread(malert_api_path)
  r <- r[!is.na(r$lon) & !is.na(r$lat), ]
  if ("result_taxon_id" %in% names(r)) r <- r[r$result_taxon_id %in% c(112, "112"), ]
  cg <- car_grid[, "grid_ID"]
  cg$grid_ID <- as.character(cg$grid_ID)
  w <- sf::st_within(sf::st_as_sf(r, coords = c("lon", "lat"), crs = 4326),
                     sf::st_transform(cg, 4326))
  r$grid_ID <- ifelse(lengths(w) > 0,
                      cg$grid_ID[vapply(w, function(i) if (length(i)) i[1] else NA_integer_, 1L)],
                      NA_character_)
  r <- data.table::as.data.table(r)[!is.na(grid_ID)]
  dcol <- intersect(c("created_at_local", "created_at", "creation_date"), names(r))[1]
  if (is.na(dcol))
    stop("make_ma_cell_user_counts: no report date column in ", malert_api_path,
         " -- the corroboration gate needs distinct report YEARS; refusing to ",
         "return a table that would silently fail every cell")
  r[, report_year := as.integer(substr(as.character(get(dcol)), 1, 4))]
  # All three counts are restricted to the modelled period (from min_year on).
  r <- r[is.na(report_year) | report_year >= min_year]
  yr_span <- data.table::uniqueN(r$report_year[!is.na(r$report_year)])
  if (yr_span < 2L)
    stop("make_ma_cell_user_counts: the API extract spans ", yr_span,
         " report year(s) from ", min_year, " on -- a narrow re-pull would make ",
         "every cell fail the >= 2 report-years gate. Refresh the full extract ",
         "(scripts/download_malert_internal.py from the pipeline start date).")
  r[, list(api_reports = .N, distinct_users = data.table::uniqueN(user_uuid),
           report_years = data.table::uniqueN(report_year[!is.na(report_year)])),
    by = grid_ID]
}

#' Robustness of the credibly elevated cells to the sampling-effort denominator.
#'
#' Two things the Mosquito Alert model cannot separate: (i) Monte Carlo noise of
#' the pseudoabsence draw in cells with a thin effort denominator, and (ii)
#' error in the sampling-effort estimate itself, which shifts the centre of a
#' cell's effect (not its width) and cannot be told apart from risk. (i) is
#' probed by refits under different pseudoabsence seeds; (ii) by a refit with
#' effort floored at a citywide quantile (see `effort_floor_quantile` in
#' `make_mosquito_alert_data_from_zenodo_bcn()`). Per cell, this returns the
#' number of years in which the cell is credibly elevated and its median rank
#' under every model, the evidence the model fit on all data saw (presences,
#' pseudoabsences), and two flags: `seed_stable` (the credibility used by the
#' gates, see `gate_term`, still holds under every seed variant) and
#' `effort_robust` (it still holds under the effort floor).
#' In addition, fragility columns are returned for every cell of the map, not
#' only the credible set: `delta_seed` / `delta_floor` (the largest absolute
#' shift of the cell's median combined effect under the re-seed / effort-floor
#' probes) and the flags `fragile_seed` / `fragile_effort` / `fragile`, which
#' mark cells whose estimate moves by more than its own posterior sd in the
#' model fit on all data (`med_sd_full`), that is by more than the model's
#' stated uncertainty.
#' Credibility follows `compute_ma_inla_high_polys()` exactly as
#' scripts/refresh_zone_notes.R uses it, so the flags line up with that
#' script's table of cell context (`notes/hex_context.csv`).
#'
#' @param ma_full The Mosquito Alert model fit on all data (list with `fit`, `meta`, ...).
#' @param ma_variants Named list of variant fits; names starting with "seed"
#'   are treated as re-seed variants, names starting with "effort" as floors,
#'   and names starting with "dedup" as reporter-collapse refits (the gate
#'   uses the year-level collapse: one report per participant-cell-year).
#' @param ma_model_data The model frame of the Mosquito Alert model (presence, grid_ID).
#' @param years Modelled years used for the all-years credibility criterion.
#' @param ndraws Posterior draws for the credibility computation.
#' @param car_grid Optional grid polygons (sf, `grid_ID`); with
#'   `city_perimeter`, adds the boundary-sliver gate.
#' @param city_perimeter Optional municipal-perimeter polygon (sf, same CRS
#'   as `car_grid`). Cells with less than `sliver_min_frac` of their area
#'   inside the perimeter are flagged `sliver` (their estimates rest on a
#'   sliver of within-city data).
#' @param sliver_min_frac Minimum within-city area fraction (default 0.5).
#' @param user_counts Optional per-cell participant counts from
#'   `make_ma_cell_user_counts()`; adds the corroboration gate
#'   (`corroborated` = at least two distinct participants and at least two
#'   distinct report years), which the collapse refits cannot replace: a
#'   single participant reporting across several years survives even the
#'   collapse by year, while the collapse thins genuinely corroborated cells
#'   until they lose power. The collapse result (`dedup_stable`) is kept as a
#'   diagnostic but is not part of `reliable`.
#' @param gate_term Which credibility feeds the gates: "static" (default),
#'   the time-constant BYM2 grid effect credibly > 0, read from the INLA
#'   marginals (exact, no Monte Carlo); or "combined", BYM2 + barri-year
#'   interaction credibly > 0 in every modelled year. The combined rule selects
#'   a subset of the cells of the static rule; the cells it drops fail through
#'   year-to-year width of the intervals, not through a temporal signal in
#'   their medians, and using it would make the stability finding circular.
#' @return data.table, one row per municipal grid cell, ordered by static
#'   rank, including the single reliability standard used in the article:
#'   `reliable` = `locally_elevated` (static effect credibly > 0) and
#'   `seed_stable` and `effort_robust` (still so under both re-seeds and the
#'   effort floor) and `corroborated` (>= 2 participants and >= 2 report
#'   years) and not `sliver`. `cred_all_full` (credible in all years) is kept
#'   as a descriptive column only. The risk map marks `reliable`
#'   (`make_ma_riskmap_fragility_fig()`).
make_ma_effort_robustness <- function(ma_full, ma_variants, ma_model_data,
                                      years = 2018:2025, ndraws = 2000L,
                                      car_grid = NULL, city_perimeter = NULL,
                                      sliver_min_frac = 0.5,
                                      user_counts = NULL,
                                      gate_term = c("static", "combined")) {
  gate_term <- match.arg(gate_term)
  cred_by_cell <- function(m, tag) {
    res <- compute_ma_inla_high_polys(m, ndraws = ndraws, years = years,
                                      top_n_per_year = 100000L, min_years = 1L)
    by <- data.table::as.data.table(attr(res, "by_year"))
    by[, yr_rank := rank(-med, ties.method = "min"), by = year]
    x <- by[, list(n_cred = sum(lo > 0), med_rank = stats::median(yr_rank),
                   med_eff = stats::median(med), med_sd = stats::median(sd)), by = grid_ID]
    x[, grid_ID := as.character(grid_ID)]
    data.table::setnames(x, c("n_cred", "med_rank", "med_eff", "med_sd"),
                         paste0(c("n_cred_", "med_rank_", "med_eff_", "med_sd_"), tag))
    x
  }
  static_by_cell <- function(m, tag) {
    x <- compute_ma_inla_static_cred(m)
    data.table::setnames(x, setdiff(names(x), "grid_ID"),
                         paste0(setdiff(names(x), "grid_ID"), "_", tag))
    x
  }
  tab <- merge(cred_by_cell(ma_full, "full"), static_by_cell(ma_full, "full"),
               by = "grid_ID", all = TRUE)
  for (v in names(ma_variants)) {
    tab <- merge(tab, cred_by_cell(ma_variants[[v]], v), by = "grid_ID", all = TRUE)
    tab <- merge(tab, static_by_cell(ma_variants[[v]], v), by = "grid_ID", all = TRUE)
  }
  # Keep the cells the model predicts for (the municipal analysis cells);
  # nodes outside the city have no data and no prediction.
  tab <- tab[grid_ID %in% as.character(ma_full$citywide_pred$grid_ID)]
  tab[, static_rank_full := data.table::frank(-static_med_full, ties.method = "min")]
  d <- data.table::as.data.table(ma_model_data)
  ev <- d[, list(presences = sum(presence), pseudoabsences = sum(!presence)),
          by = list(grid_ID = as.character(grid_ID))]
  tab <- merge(tab, ev, by = "grid_ID", all.x = TRUE)
  tab[is.na(presences), `:=`(presences = 0L, pseudoabsences = 0L)]

  ny <- length(years)
  seed_tags <- grep("^seed", names(ma_variants), value = TRUE)
  floor_tags <- grep("^effort", names(ma_variants), value = TRUE)
  dedup_tags <- grep("^dedup", names(ma_variants), value = TRUE)
  # Descriptive, not a gate: credibly elevated in every modelled year in the
  # model fit on all data. The article reports it as a corollary of stability
  # (the barri-year interaction never overturns the static elevation).
  tab[, cred_all_full := n_cred_full == ny]
  # Credibility used by the gates, per model: the static BYM2 term (default) or
  # the combined effect credible in all years (gate_term = "combined").
  cred_of <- function(tag) {
    if (gate_term == "static") tab[[paste0("static_cred_", tag)]] %in% TRUE
    else tab[[paste0("n_cred_", tag)]] == ny
  }
  all_of <- function(tags) Reduce(`&`, lapply(tags, cred_of))
  tab[, locally_elevated := cred_of("full")]
  if (length(seed_tags))  tab[, seed_stable := all_of(seed_tags)]
  if (length(floor_tags)) tab[, effort_robust := all_of(floor_tags)]
  if (length(dedup_tags)) tab[, dedup_stable := all_of(dedup_tags)]

  # Boundary-sliver gate: cells mostly outside the municipal perimeter rest
  # on a sliver of within-city reports/effort/land cover.
  if (!is.null(car_grid) && !is.null(city_perimeter)) {
    cg <- car_grid[, "grid_ID"]
    cg$grid_ID <- as.character(cg$grid_ID)
    cg <- cg[cg$grid_ID %in% tab$grid_ID, ]
    a_full <- as.numeric(sf::st_area(cg))
    inter <- suppressWarnings(sf::st_intersection(
      cg, sf::st_union(sf::st_geometry(city_perimeter))))
    a_in <- data.table::data.table(grid_ID = inter$grid_ID,
                                   a_in = as.numeric(sf::st_area(inter)))
    a_in <- a_in[, list(a_in = sum(a_in)), by = grid_ID]
    fr <- merge(data.table::data.table(grid_ID = cg$grid_ID, a_full = a_full),
                a_in, by = "grid_ID", all.x = TRUE)
    fr[is.na(a_in), a_in := 0]
    fr[, city_frac := a_in / a_full]
    tab <- merge(tab, fr[, list(grid_ID, city_frac)], by = "grid_ID", all.x = TRUE)
    tab[, sliver := city_frac < sliver_min_frac]
  }

  # Corroboration gate: the cell's evidence must rest neither on one participant
  # nor on one season. A burst of reports in one cell in a single season loads
  # onto the constant BYM2 term (the barri-year interaction is too coarse to
  # absorb it), so the static gate alone would accept it.
  if (!is.null(user_counts)) {
    uc <- data.table::as.data.table(user_counts)
    uc[, grid_ID := as.character(grid_ID)]
    keep_uc <- intersect(c("grid_ID", "distinct_users", "report_years"), names(uc))
    tab <- merge(tab, uc[, keep_uc, with = FALSE], by = "grid_ID", all.x = TRUE)
    tab[is.na(distinct_users), distinct_users := 0L]
    if ("report_years" %in% names(tab)) {
      tab[is.na(report_years), report_years := 0L]
      tab[, corroborated := distinct_users >= 2L & report_years >= 2L]
    } else tab[, corroborated := distinct_users >= 2L]
  }

  # The single reliability standard (gates whose inputs are not supplied drop out).
  # dedup_stable is not a gate (see @param user_counts).
  gates <- intersect(c("locally_elevated", "seed_stable", "effort_robust",
                       "corroborated"), names(tab))
  tab[, reliable := Reduce(`&`, lapply(gates, function(g) get(g) %in% TRUE))]
  if ("sliver" %in% names(tab)) tab[, reliable := reliable & !(sliver %in% TRUE)]

  # Fragility over the whole map: how far each cell's combined spatial effect
  # moves under a probe, measured against the cell's own posterior sd in the
  # model fit on all data (a self-scaling criterion: the probe moved the
  # estimate by more than the model's stated uncertainty). It is computed for
  # every cell, not only the credible ones.
  amax <- function(tags) {
    if (!length(tags)) return(rep(NA_real_, nrow(tab)))
    do.call(pmax, c(lapply(tags, function(x)
      abs(tab[[paste0("med_eff_", x)]] - tab$med_eff_full)), list(na.rm = TRUE)))
  }
  tab[, delta_seed := amax(seed_tags)]
  tab[, delta_floor := amax(floor_tags)]
  tab[, fragile_seed := delta_seed > med_sd_full]
  tab[, fragile_effort := delta_floor > med_sd_full]
  tab[, fragile := fragile_seed %in% TRUE | fragile_effort %in% TRUE]
  data.table::setorder(tab, static_rank_full)
  tab
}

#' Citywide risk map with the reliably elevated cells marked, beside a panel
#' of posterior uncertainty.
#'
#' Carries the robustness probes of the high-risk cells to the whole risk
#' surface, so that the map itself conveys the different kinds of uncertainty
#' rather than only the credibly elevated set. Two panels over the modelled
#' 400 m grid:
#'
#'   (A) mean predicted presence probability across the modelled years, with
#'       the reliably elevated cells marked (`reliable` from
#'       `make_ma_effort_robustness()`: static grid effect credibly > 0, still
#'       so under the re-seeds and the effort floor, corroborated by >= 2
#'       participants in >= 2 years, not a boundary sliver). With
#'       `mark = "outline"` those cells get a bold outline; with
#'       `mark = "hatch"` every other cell is hatched. The mark is thus
#'       criterion-based, not effect-size-based: non-credibility from modelled
#'       uncertainty (interval spanning zero) and from unmodelled uncertainty
#'       (sensitivity to the effort denominator) are shown the same way, and
#'       the marked cells are the ones an agency can rely on. Open circles mark
#'       cells with no local observations (neither presences nor
#'       pseudoabsences), whose estimates rest entirely on land cover and
#'       spatial smoothing;
#'   (B) the width of the 95% posterior interval of the same probability:
#'       the model's own stated uncertainty, which is distinct from (and can
#'       be small in) cells that are fragile to the effort denominator.
#'
#' @param ma_full The Mosquito Alert model fit on all data (list with `fit`, `meta`, `citywide_pred`).
#' @param ma_effort_robustness Output of `make_ma_effort_robustness()`.
#' @param car_grid Grid polygons (sf) with `grid_ID`.
#' @param path_to_article_plots Output directory.
#' @param years Years averaged for both panels.
#' @param file_name Output PNG name.
#' @param hatch_spacing Spacing of the hatch lines in map units (m).
#' @param mark "outline" (default) or "hatch", as described above.
#' @return Path to the saved PNG.
make_ma_riskmap_fragility_fig <- function(ma_full, ma_effort_robustness, car_grid,
                                          path_to_article_plots,
                                          years = 2018:2025,
                                          file_name = "ma_riskmap_fragility.png",
                                          hatch_spacing = 170,
                                          mark = c("outline", "hatch")) {
  mark <- match.arg(mark)
  rob <- data.table::as.data.table(ma_effort_robustness)
  rob[, grid_ID := as.character(grid_ID)]
  cp <- data.table::as.data.table(ma_full$citywide_pred)[year %in% years]
  agg <- cp[, list(p = mean(p), ci_width = mean(p_hi - p_lo)),
            by = list(grid_ID = as.character(grid_ID))]
  if (!"reliable" %in% names(rob))
    stop("make_ma_riskmap_fragility_fig: robustness table has no `reliable` column")
  agg <- merge(agg, rob[, list(grid_ID, presences, pseudoabsences,
                               reliable = reliable %in% TRUE)],
               by = "grid_ID", all.x = TRUE)
  agg[is.na(reliable), reliable := FALSE]
  agg[, hatched := !reliable]
  agg[, no_data := (presences %in% 0L) & (pseudoabsences %in% 0L) |
        (is.na(presences) & is.na(pseudoabsences))]

  cg <- car_grid[, "grid_ID"]
  cg$grid_ID <- as.character(cg$grid_ID)
  g <- merge(cg, as.data.frame(agg), by = "grid_ID")

  # 45-degree hatch lines clipped to the union of the cells that are not reliably elevated
  hatch_sf <- NULL
  if (mark == "hatch" && any(g$hatched)) {
    u <- sf::st_union(sf::st_geometry(g[g$hatched, ]))
    bb <- sf::st_bbox(u)
    # 45-degree lines y = x + c, with c chosen so that the lines cover the whole bounding box
    ic <- seq(bb[["ymin"]] - bb[["xmax"]], bb[["ymax"]] - bb[["xmin"]],
              by = hatch_spacing)
    lines <- sf::st_sfc(lapply(ic, function(c0)
      sf::st_linestring(rbind(c(bb[["xmin"]], bb[["xmin"]] + c0),
                              c(bb[["xmax"]], bb[["xmax"]] + c0)))),
      crs = sf::st_crs(g))
    hatch <- suppressWarnings(sf::st_intersection(lines, u))
    hatch <- hatch[!sf::st_is_empty(hatch)]
    if (length(hatch)) hatch_sf <- sf::st_sf(geometry = hatch)
  }
  nd <- if (any(g$no_data)) suppressWarnings(sf::st_centroid(g[g$no_data, ])) else NULL

  base_theme <- ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(legend.position = "bottom",
                   plot.title = ggplot2::element_text(size = 10, hjust = 0),
                   legend.key.width = ggplot2::unit(1.0, "cm"),
                   legend.key.height = ggplot2::unit(0.3, "cm"))
  pA <- ggplot2::ggplot(g) +
    ggplot2::geom_sf(ggplot2::aes(fill = p), colour = NA) +
    ggplot2::scale_fill_viridis_c(option = "magma", name = "Mean P(presence)") +
    { if (!is.null(hatch_sf)) ggplot2::geom_sf(data = hatch_sf, colour = "white",
                                               linewidth = 0.22, alpha = 0.55) } +
    # Reliable cells outlined in bold (they are the minority, so the outline is
    # the mark; a white core line over a dark halo stays visible on every fill colour).
    { if (mark == "outline" && any(g$reliable)) ggplot2::geom_sf(data = g[g$reliable, ], fill = NA,
                                                                  colour = "black", linewidth = 0.9) } +
    { if (mark == "outline" && any(g$reliable)) ggplot2::geom_sf(data = g[g$reliable, ], fill = NA,
                                                                  colour = "white", linewidth = 0.45) } +
    { if (!is.null(nd)) ggplot2::geom_sf(data = nd, shape = 1, size = 0.7,
                                         colour = "grey70", stroke = 0.35) } +
    ggplot2::labs(title = if (mark == "outline") "A  Predicted risk (bold outline = reliably elevated; circles = no local data)"
                          else "A  Predicted risk; unhatched = reliably elevated; circles = no local data") +
    base_theme
  pB <- ggplot2::ggplot(g) +
    ggplot2::geom_sf(ggplot2::aes(fill = ci_width), colour = NA) +
    ggplot2::scale_fill_viridis_c(option = "mako", direction = -1,
                                  name = "95% interval width") +
    ggplot2::labs(title = "B  Modeled uncertainty of P(presence)") +
    base_theme
  p <- cowplot::plot_grid(pA, pB, nrow = 1)
  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(this_path, p, width = 10, height = 5.6, dpi = 220, bg = "white")
  this_path
}

#' Split-sample stability of the static spatial field, with a noise-floor control.
#'
#' Compares static BYM2 fields estimated independently from disjoint subsets
#' of years (see `make_ma_model_inla_years()`). The temporal split (first vs
#' second half of the period) asks whether the pattern changed; but four-year
#' fits are noisy (posterior sds of about 1 on the logit scale), so raw
#' agreement understates stability. The interleaved split (odd vs even years)
#' shares no observations either but spans the same period, so its agreement
#' is the noise floor: if the temporal halves agree as well as the interleaved
#' halves, the differences between periods are estimation noise, not change.
#' Restricted to the municipal analysis cells.
#'
#' @param ma_full The Mosquito Alert model fit on all data.
#' @param splits Named list; each element `list(a = fit, b = fit,
#'   labels = c("label a", "label b"))`, e.g. `temporal` and `interleaved`.
#' @return Per-cell data.table (one block per split; columns static_*_full,
#'   static_*_a, static_*_b, split) with attribute "summary": one row per
#'   split, with the Spearman and Pearson correlations of the two fields over all cells, credible-set
#'   sizes and overlap, and the fraction of cells credible in one subset
#'   whose effect is positive in the other (the statistic robust to the
#'   power loss of half-data fits).
make_ma_split_stability <- function(ma_full, splits) {
  tagged <- function(m, tag) {
    x <- compute_ma_inla_static_cred(m)
    data.table::setnames(x, setdiff(names(x), "grid_ID"),
                         paste0(setdiff(names(x), "grid_ID"), "_", tag))
    x
  }
  base <- tagged(ma_full, "full")
  base <- base[grid_ID %in% as.character(ma_full$citywide_pred$grid_ID)]
  jac <- function(a, b) if (!any(a | b)) NA_real_ else sum(a & b) / sum(a | b)
  cells <- list(); summ <- list()
  for (nm in names(splits)) {
    sp <- splits[[nm]]
    lab <- if (!is.null(sp$labels)) sp$labels else c("subset a", "subset b")
    t <- Reduce(function(x, y) merge(x, y, by = "grid_ID"),
                list(base, tagged(sp$a, "a"), tagged(sp$b, "b")))
    ca <- t$static_cred_a %in% TRUE; cb <- t$static_cred_b %in% TRUE
    summ[[nm]] <- data.table::data.table(
      split = nm, label_a = lab[1], label_b = lab[2], n_cells = nrow(t),
      spearman = stats::cor(t$static_med_a, t$static_med_b, method = "spearman"),
      pearson = stats::cor(t$static_med_a, t$static_med_b),
      spearman_a_full = stats::cor(t$static_med_a, t$static_med_full, method = "spearman"),
      spearman_b_full = stats::cor(t$static_med_b, t$static_med_full, method = "spearman"),
      n_cred_full = sum(t$static_cred_full %in% TRUE), n_cred_a = sum(ca), n_cred_b = sum(cb),
      n_cred_both = sum(ca & cb), jaccard = jac(ca, cb),
      cred_a_positive_b = if (any(ca)) mean(t$static_med_b[ca] > 0) else NA_real_,
      cred_b_positive_a = if (any(cb)) mean(t$static_med_a[cb] > 0) else NA_real_)
    t[, split := nm]; t[, label_a := lab[1]]; t[, label_b := lab[2]]
    cells[[nm]] <- t
  }
  out <- data.table::rbindlist(cells); su <- data.table::rbindlist(summ)
  attr(out, "summary") <- su
  for (k in seq_len(nrow(su)))
    message(sprintf("split '%s' (%s vs %s): Spearman %.2f | credible a %d, b %d, both %d (Jaccard %.2f) | credible-in-one -> positive-in-other %.0f%% / %.0f%%",
                    su$split[k], su$label_a[k], su$label_b[k], su$spearman[k], su$n_cred_a[k], su$n_cred_b[k],
                    su$n_cred_both[k], su$jaccard[k], 100 * su$cred_a_positive_b[k], 100 * su$cred_b_positive_a[k]))
  out
}

#' Figure for the split-sample stability check: one panel per split (the
#' temporal split next to its interleaved noise-floor control).
make_ma_split_half_fig <- function(split_stability, path_to_article_plots,
                                   file_name = "ma_split_half_stability.png") {
  tab <- data.table::as.data.table(split_stability); su <- attr(split_stability, "summary")
  tab[, cls := data.table::fifelse(static_cred_a & static_cred_b, "credible in both subsets",
                data.table::fifelse(static_cred_a | static_cred_b, "credible in one subset", "neither"))]
  tab[, cls := factor(cls, levels = c("credible in both subsets", "credible in one subset", "neither"))]
  su[, panel := sprintf("%s split: %s (x) vs %s (y)\nSpearman %.2f; credible in one -> positive in other %.0f%% / %.0f%%",
                        split, label_a, label_b, spearman, 100 * cred_a_positive_b, 100 * cred_b_positive_a)]
  tab <- merge(tab, su[, list(split, panel)], by = "split")
  tab[, panel := factor(panel, levels = su$panel)]
  rng <- range(c(tab$static_med_a, tab$static_med_b))
  p <- ggplot2::ggplot(tab, ggplot2::aes(static_med_a, static_med_b)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey85") +
    ggplot2::geom_point(ggplot2::aes(colour = cls), alpha = 0.7, size = 1.2) +
    ggplot2::scale_colour_manual(values = c("credible in both subsets" = .ce_color(),
                                            "credible in one subset" = "#E69F00",
                                            "neither" = "grey65"), name = NULL) +
    ggplot2::facet_wrap(~panel, nrow = 1) +
    ggplot2::coord_equal(xlim = rng, ylim = rng) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom",
                                         strip.text = ggplot2::element_text(size = 8)) +
    ggplot2::labs(x = "Static grid-cell effect, first subset of years",
                  y = "Static grid-cell effect, second subset of years")
  this_path <- paste0(path_to_article_plots, file_name)
  ggplot2::ggsave(this_path, p, width = 4.2 * nrow(su) + 0.8, height = 5.4, dpi = 150)
  this_path
}

#' Raw-data check of spatial stability: split consistency of cell presence rates.
#'
#' Model-free companion to `make_ma_split_stability()`. For a partition of the
#' modelled years into two blocks, each grid cell's presence rate (validated
#' presences / (presences + effort-weighted pseudoabsences)) is computed in
#' each block, and the consistency of the spatial pattern between blocks is
#' the Spearman correlation of the two rates across cells with at least
#' `min_rows` observations in both blocks. The temporal split (first vs second
#' four years) is compared with every balanced 4/4 partition of the eight
#' years (35 partitions; the interleaved odd/even split is flagged too). If
#' the spatial pattern changed over time, the temporal split should be less
#' consistent than the typical random grouping of years; if the temporal
#' split sits inside the distribution of random groupings, no temporal
#' signal is detectable in the raw data beyond what random groupings produce.
#'
#' @param ma_model_data Model frame with `grid_ID`, `year`, `presence`.
#' @param years The modelled years (eight, for the balanced 4/4 enumeration).
#' @param min_rows Minimum observations per unit in each block.
#' @param unit Spatial unit: 400 m grid cells ("grid_ID", sparse counts) or
#'   neighbourhoods ("BARRI", adequate counts; the scale at which the article
#'   asks whether risk moved between neighbourhoods).
#' @return data.table, one row per partition (block_a years, r_spearman,
#'   r_pearson, n_cells, flags temporal / interleaved), with attribute
#'   "summary": r for the temporal and interleaved splits, the null
#'   distribution over all other partitions (mean, sd, min, max), and the
#'   fraction of partitions at least as inconsistent as the temporal split.
make_ma_raw_split_consistency <- function(ma_model_data, years = 2018:2025, min_rows = 10L,
                                          unit = c("grid_ID", "BARRI")) {
  unit <- match.arg(unit)
  d <- data.table::as.data.table(ma_model_data)
  d <- d[, list(grid_ID = as.character(get(unit)), year = as.integer(as.character(year)),
                presence = as.integer(presence %in% c(TRUE, 1L)))]
  d <- d[year %in% years]
  years <- sort(unique(years)); ny <- length(years); half <- ny %/% 2
  cmb <- utils::combn(years, half)
  # Unordered partitions: keep those with the first year in block A.
  cmb <- cmb[, cmb[1, ] == years[1], drop = FALSE]
  temporal <- years[seq_len(half)]; odd <- years[seq(1, ny, by = 2)]
  rows <- lapply(seq_len(ncol(cmb)), function(k) {
    a <- cmb[, k]; b <- setdiff(years, a)
    ra <- d[year %in% a, list(n_a = .N, rate_a = mean(presence)), by = grid_ID]
    rb <- d[year %in% b, list(n_b = .N, rate_b = mean(presence)), by = grid_ID]
    m <- merge(ra, rb, by = "grid_ID")[n_a >= min_rows & n_b >= min_rows]
    data.table::data.table(
      block_a = paste(a, collapse = ","), block_b = paste(b, collapse = ","),
      n_cells = nrow(m),
      r_spearman = if (nrow(m) > 2) stats::cor(m$rate_a, m$rate_b, method = "spearman") else NA_real_,
      r_pearson  = if (nrow(m) > 2) stats::cor(m$rate_a, m$rate_b) else NA_real_,
      temporal = setequal(a, temporal), interleaved = setequal(a, odd))
  })
  out <- data.table::rbindlist(rows)
  rt <- out[temporal == TRUE, r_spearman]; ri <- out[interleaved == TRUE, r_spearman]
  null <- out[temporal == FALSE, r_spearman]
  summ <- list(unit = unit, min_rows = min_rows, n_partitions = nrow(out),
               n_cells_temporal = out[temporal == TRUE, n_cells],
               r_temporal = rt, r_interleaved = ri,
               null_mean = mean(null), null_sd = stats::sd(null),
               null_min = min(null), null_max = max(null),
               frac_partitions_le_temporal = mean(out$r_spearman <= rt),
               temporal_percentile = 100 * mean(out$r_spearman < rt))
  attr(out, "summary") <- summ
  message(sprintf("raw split consistency (%s, min_rows = %d): temporal r = %.3f (n cells %d) | random 4/4 groupings: mean %.3f, sd %.3f, range %.3f-%.3f | share of groupings <= temporal: %.2f | interleaved r = %.3f",
                  unit, min_rows, rt, summ$n_cells_temporal, summ$null_mean, summ$null_sd, summ$null_min, summ$null_max,
                  summ$frac_partitions_le_temporal, ri))
  out
}
