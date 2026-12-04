# Figures of the fitted models and of some inputs: the effects of the smart-trap model, the
# grid-cell-by-year intercepts of a brms version of the Mosquito Alert model, the analysis flow
# diagram, the map of sampling effort, the retrospective series of the BG trap model, and the
# land-cover maps.


# Plotting functions ####


# Effects of the smart-trap model

#' Weather and seasonal response curves of the smart-trap model (INLA).
#'
#' Reconstructs the fitted response for each predictor of the hourly smart-trap
#' model directly from the fitted summaries, since brms `conditional_effects()`
#' does not apply to an INLA fit. Panels: temperature (rw2 smooth), wind speed
#' (linear), week of year (seasonal smooth), and, when the fit has them, a
#' citywide year effect, daily-mean relative humidity (linear) and 30-day mean
#' relative humidity (linear). The other covariates are held at their training
#' means (z = 0); the curve is on the response scale (expected hourly count at
#' the reference exposure `test_pulse_ref`). Ribbons are 95% intervals of the
#' shape only: each uses the posterior SD of its own component, and the SD of
#' the intercept (the overall catch level) is left out, so that the shapes stay
#' visible under free scales.
#'
#' @param st_model_inla Smart-trap model (list with `$fit` and `$meta`).
#' @return ggplot with one panel per predictor, two to a row, free scales.
#' @keywords internal
.st_inla_weather_effects_gg <- function(st_model_inla) {
  fx <- st_model_inla$fit$summary.fixed
  sc <- st_model_inla$meta$scalers
  eta0 <- fx["(Intercept)", "mean"] + log(max(st_model_inla$meta$test_pulse_ref, 1e-6))

  ts <- st_model_inla$meta$temp_smooth
  t_grid <- seq(min(ts$ID), max(ts$ID), length.out = 121)
  t_mean <- stats::approx(ts$ID, ts$mean, xout = t_grid, rule = 2)$y
  t_sd   <- stats::approx(ts$ID, ts$sd,   xout = t_grid, rule = 2)$y
  df_temp <- tibble::tibble(variable = "Temperature (\u00B0C)", value = t_grid, comp = t_mean, comp_sd = t_sd)

  b_w <- fx["wind_z", "mean"]; s_w <- fx["wind_z", "sd"]
  w_grid <- seq(max(0, sc$wind$mu - 2.5 * sc$wind$sd), sc$wind$mu + 2.5 * sc$wind$sd, length.out = 121)
  z_w <- (w_grid - sc$wind$mu) / sc$wind$sd
  df_w <- tibble::tibble(variable = "Wind speed (m/s)", value = w_grid, comp = b_w * z_w, comp_sd = abs(z_w) * s_w)

  # The temporal term that is not weather: the cyclic seasonal (week-of-year) partial effect.
  # A fit with a citywide year level also gets a "Year" panel; the article's model has none
  # (it has device-by-year nuisance intercepts instead) and the panel is not drawn.
  ws <- st_model_inla$meta$woy_smooth
  df_season <- tibble::tibble(variable = "Week of year (season)", value = ws$ID,
                              comp = ws$mean, comp_sd = ws$sd)
  ys <- st_model_inla$meta$yr_smooth; yl <- st_model_inla$meta$year_levels
  df_year <- if (is.null(ys)) NULL else tibble::tibble(variable = "Year", value = yl[ys$ID],
                                                       comp = ys$mean, comp_sd = ys$sd)

  # Humidity terms (linear), in %: daily-mean RH (same-day suppression of flight,
  # expected negative) and the 30-day mean RH (moisture for breeding, expected positive).
  rh_panel <- function(scl, coef_name, label) {
    if (is.null(scl) || !(coef_name %in% rownames(fx))) return(NULL)
    b <- fx[coef_name, "mean"]; s <- fx[coef_name, "sd"]
    grid <- seq(max(0, scl$mu - 2.5 * scl$sd), min(100, scl$mu + 2.5 * scl$sd), length.out = 121)
    z <- (grid - scl$mu) / scl$sd
    tibble::tibble(variable = label, value = grid, comp = b * z, comp_sd = abs(z) * s)
  }
  df_rhdm <- rh_panel(sc$rh_dm, "rh_dm_z", "Daily-mean RH (%)")
  df_rhmo <- rh_panel(sc$rh_monthly, "rh_monthly_z", "Monthly RH (%)")

  lv <- c("Temperature (\u00B0C)", "Wind speed (m/s)", "Week of year (season)")
  df_list <- list(df_temp, df_w, df_season)
  if (!is.null(df_year)) { df_list <- c(df_list, list(df_year)); lv <- c(lv, "Year") }
  if (!is.null(df_rhdm)) { df_list <- c(df_list, list(df_rhdm)); lv <- c(lv, "Daily-mean RH (%)") }
  if (!is.null(df_rhmo)) { df_list <- c(df_list, list(df_rhmo)); lv <- c(lv, "Monthly RH (%)") }
  df_plot <- dplyr::bind_rows(df_list)
  df_plot$estimate <- exp(eta0 + df_plot$comp)
  df_plot$lower <- exp(eta0 + df_plot$comp - 1.96 * df_plot$comp_sd)
  df_plot$upper <- exp(eta0 + df_plot$comp + 1.96 * df_plot$comp_sd)
  df_plot$variable <- factor(df_plot$variable, levels = lv)

  ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$value, y = .data$estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2, fill = .ce_color()) +
    ggplot2::geom_line(color = .ce_color()) +
    ggplot2::facet_wrap(~ .data$variable, scales = "free", ncol = 2) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = NULL, y = "Expected hourly count")
}

#' Diurnal response of the smart-trap model in local clock hours (1 September).
#'
#' Maps the cyclic circadian smooth of the smart-trap model, defined on
#' zeitgeber time (ZT, 24 hours anchored at sunrise and sunset), onto Barcelona
#' local clock time using representative sunrise and sunset times of
#' 1 September from the hourly data (all days when there is no 1 September), so
#' that the diurnal response reads on a real 24-hour axis. The ribbon is a 95%
#' interval of the shape only (the posterior SD of the smooth; the SD of the
#' intercept is left out). y is the expected hourly count at the reference
#' exposure.
#'
#' @param st_model_inla Smart-trap model (list with `$fit` and `$meta`).
#' @param sts_hourly_citywide_data Hourly citywide smart-trap data (needs
#'   `sunrise_local`, `sunset_local`, and `date_local` or `date_hour_local`).
#' @param standalone If TRUE, adds a title and subtitle for use as a
#'   stand-alone figure.
#' @return ggplot.
#' @keywords internal
.st_inla_circadian_gg <- function(st_model_inla, sts_hourly_citywide_data, standalone = TRUE) {
  x <- sts_hourly_citywide_data
  if (!"date_local" %in% names(x)) {
    if ("date_hour_local" %in% names(x)) x$date_local <- lubridate::as_date(x$date_hour_local)
    else stop(".st_inla_circadian_gg(): data must include date_local or date_hour_local")
  }
  miss <- setdiff(c("sunrise_local", "sunset_local"), names(x))
  if (length(miss)) stop(".st_inla_circadian_gg(): missing columns: ", paste(miss, collapse = ", "))

  x <- x %>% dplyr::mutate(date_local = lubridate::as_date(.data$date_local),
                           month = lubridate::month(.data$date_local),
                           mday = lubridate::mday(.data$date_local))
  x_sep1 <- x %>% dplyr::filter(.data$month == 9, .data$mday == 1)
  x_ref <- if (nrow(x_sep1) > 0) x_sep1 else x
  sun_ref <- x_ref %>% dplyr::filter(!is.na(.data$sunrise_local), !is.na(.data$sunset_local))
  if (!nrow(sun_ref)) stop(".st_inla_circadian_gg(): missing sunrise/sunset rows for Sep-1 reference")

  sunrise_hour <- stats::median(as.numeric(lubridate::hour(sun_ref$sunrise_local)) +
                                  as.numeric(lubridate::minute(sun_ref$sunrise_local)) / 60, na.rm = TRUE)
  sunset_hour <- stats::median(as.numeric(lubridate::hour(sun_ref$sunset_local)) +
                                 as.numeric(lubridate::minute(sun_ref$sunset_local)) / 60, na.rm = TRUE)
  day_len <- sunset_hour - sunrise_hour
  if (!is.finite(day_len) || day_len <= 0) day_len <- day_len + 24
  night_len <- 24 - day_len

  actual_hour_grid <- seq(0, 24, by = 0.1)
  zt_from_hour <- ifelse(
    actual_hour_grid >= sunrise_hour & actual_hour_grid < sunset_hour,
    12 * (actual_hour_grid - sunrise_hour) / day_len,
    ifelse(actual_hour_grid >= sunset_hour,
           12 + 12 * (actual_hour_grid - sunset_hour) / night_len,
           12 + 12 * ((actual_hour_grid + 24) - sunset_hour) / night_len)
  ) %% 24

  zs <- st_model_inla$meta$zt_smooth
  eta0 <- st_model_inla$fit$summary.fixed["(Intercept)", "mean"] +
    log(max(st_model_inla$meta$test_pulse_ref, 1e-6))
  zt_x <- c(zs$ID - 24, zs$ID, zs$ID + 24); zt_y <- rep(zs$mean, 3); zt_ysd <- rep(zs$sd, 3)
  zt_eff <- stats::approx(zt_x, zt_y, xout = zt_from_hour, rule = 2)$y
  zt_sd  <- stats::approx(zt_x, zt_ysd, xout = zt_from_hour, rule = 2)$y

  df <- tibble::tibble(hour = actual_hour_grid,
                       mean = exp(eta0 + zt_eff),
                       q05 = exp(eta0 + zt_eff - 1.96 * zt_sd),
                       q95 = exp(eta0 + zt_eff + 1.96 * zt_sd))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$hour, y = .data$mean)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$q05, ymax = .data$q95), alpha = 0.2, fill = .ce_color()) +
    ggplot2::geom_line(color = .ce_color(), linewidth = 0.9) +
    ggplot2::scale_x_continuous(breaks = seq(0, 24, by = 2), limits = c(0, 24)) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Hour of day, 1 September (Europe/Madrid), from the zeitgeber-hour smooth", y = "Expected hourly count")
  if (isTRUE(standalone)) {
    p <- p + ggplot2::labs(
      title = "ST model diurnal response (Barcelona local hour, 1 September)",
      subtitle = "Cyclic rw2 circadian effect; ZT24 mapped to 1-Sep local clock time")
  }
  p
}

#' Figure of the effects of the smart-trap model: the weather and seasonal
#' effects and the diurnal response as the panels of one grid, two to a row
#' (cowplot). Ribbons are shape-only so that the smaller effects (wind,
#' humidity) remain visible; every panel has its own scales.
#'
#' The curves are those of .st_inla_weather_effects_gg() and
#' .st_inla_circadian_gg(), taken from the data of the plots they return.
#'
#' @param st_model_inla Smart-trap model (list with `$fit` and `$meta`).
#' @param sts_hourly_citywide_data Hourly citywide smart-trap data (needs sunrise/sunset).
#' @param path_to_article_plots Output directory for saved plots.
#' @param file Output filename.
#' @return Path to saved PNG.
make_st_model_inla_effects_panel <- function(st_model_inla, sts_hourly_citywide_data,
                                             path_to_article_plots,
                                             file = "st_model_effects_panel.png") {
  eff <- .st_inla_weather_effects_gg(st_model_inla)$data
  day <- .st_inla_circadian_gg(st_model_inla, sts_hourly_citywide_data, standalone = FALSE)$data
  hours <- tibble::tibble(variable = "Hour of day (1 September)", value = day$hour,
                          estimate = day$mean, lower = day$q05, upper = day$q95)
  one_panel <- function(d, x_breaks = ggplot2::waiver()) {
    ggplot2::ggplot(d, ggplot2::aes(x = .data$value, y = .data$estimate)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2, fill = .ce_color()) +
      ggplot2::geom_line(color = .ce_color()) +
      ggplot2::facet_wrap(~ .data$variable) +
      ggplot2::scale_x_continuous(breaks = x_breaks) +
      ggplot2::theme_bw() +
      ggplot2::labs(x = NULL, y = NULL)
  }
  panels <- c(lapply(levels(eff$variable), function(v) one_panel(eff[eff$variable == v, ])),
              list(one_panel(hours, x_breaks = seq(0, 24, by = 4))))
  grid <- cowplot::plot_grid(plotlist = panels, ncol = 2, align = "hv", axis = "tblr")
  y_lab <- cowplot::ggdraw() + cowplot::draw_label("Expected hourly count", angle = 90, size = 11)
  combo <- cowplot::plot_grid(y_lab, grid, nrow = 1, rel_widths = c(0.03, 1))
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(plot = combo, filename = this_path, width = 10, height = 8.5, bg = "white")
  this_path
}

#' Builds the figure of the effects of the smart-trap model; only the INLA fit is supported.
#' @param Msts The smart-trap model (target `ST_MODEL_MAIN`).
#' @param sts_hourly_citywide_data Hourly citywide smart-trap data (needs sunrise/sunset).
#' @param path_to_article_plots Output directory for saved plots.
#' @return Path to saved PNG.
make_st_model_effects_panel <- function(Msts, sts_hourly_citywide_data, path_to_article_plots) {
  stopifnot(!is.null(Msts))
  if (is.list(Msts) && !is.null(Msts$fit) && !is.null(Msts$meta) && inherits(Msts$fit, "inla")) {
    return(make_st_model_inla_effects_panel(Msts, sts_hourly_citywide_data, path_to_article_plots))
  }
  stop("make_st_model_effects_panel(): only implemented for the INLA ST model.")
}

## Grid-cell-by-year random intercepts ####


#' Distribution of the grid-cell-by-year random intercepts of a brms fit of the
#' Mosquito Alert model (target `MA_MODEL_GRID_RI`): one box plot per year, with
#' the intercepts whose 90% interval excludes zero drawn as points, coloured by
#' sign.
#' @param M10 brmsfit of the Mosquito Alert model (built by `make_M10()`).
#' @param path_to_article_plots Output directory.
#' @return Path to the saved PNG.
make_grid_ri_boxplots = function(M10, path_to_article_plots){

  grid_ris = ranef(M10, probs = c(0.05, 0.95))$`grid_ID:year` %>% as.data.frame() %>% rownames_to_column(var = "grid_year")  %>% as_tibble() %>% clean_names() %>% mutate(year_s = str_sub(grid_year, -4, -1), year = as.integer(year_s), grid_ID = str_split(grid_year,"_", simplify = TRUE)[,1], c = case_when(q5_intercept < 0 & q95_intercept < 0 ~ "l", q5_intercept < 0 & q95_intercept > 0 ~ "m", q5_intercept > 0 & q95_intercept > 0 ~ "h"))
  
  this_plot = ggplot(grid_ris, aes(x = estimate_intercept, y=year_s)) + geom_boxplot(outliers = F) + geom_point(data = grid_ris %>% filter(c !="m"), position=position_jitterdodge(jitter.width=.2, dodge.width = 0.3), pch=21, aes(fill=c), show.legend = F) + ylab("year") + xlab("random intercept estimate")
  
  this_path = paste0(path_to_article_plots, "grid_ri_boxplots.png")
  
  ggsave(plot = this_plot, filename = this_path, width=8, height = 8)
  
  return(this_path)
}


## Analysis flow diagram ####

#' Render and save the simplified analysis flow diagram
#' @param analysis_flow_simplified_filename Path to the GraphViz `.gv` file
#' @param path_to_article_plots Output directory.
#' @return Path to the PNG export of the simplified flow
make_analysis_flow_simplified = function(analysis_flow_simplified_filename, path_to_article_plots){
  this_diagram = DiagrammeR::grViz(analysis_flow_simplified_filename) 
  
  this_path = paste0(path_to_article_plots, "analysis_flow_simplified.png")
  
  this_svg = DiagrammeRsvg::export_svg(this_diagram)
  rsvg::rsvg_png(charToRaw(this_svg), this_path)
  
  return(this_path)
}

# Sampling effort ####

#' Map of the mean Mosquito Alert sampling effort predicted by the sampling-effort
#' model (`asdm`) at each lattice point. The output folder is the global
#' `path_to_article_plots` (R/parameters.R), not an argument.
#' @param asdm_preds Prediction tibble with `crs3035_x`, `crs3035_y`, and `asdm_sampling_effort`
#' @return Path to the saved PNG heatmap
make_map_asdm_sampling_effort_total = function(asdm_preds){
  
this_p = ggplot() + geom_tile(data=asdm_preds %>% group_by(crs3035_x, crs3035_y) %>% summarise(asdm_sampling_effort = mean(asdm_sampling_effort)), aes(x=crs3035_x, y=crs3035_y, fill=asdm_sampling_effort), alpha=1) + scale_fill_distiller("SE", palette = "Blues") + coord_equal() + theme_map() 
  
  this_path = paste0(path_to_article_plots, "map_asdm_sampling_effort_total.png")
    
ggsave(filename = this_path, plot = this_p, width = 6, height = 6)

return(this_path)

}

# BG Trap Model ####

#' Retrospective series of the BG trap model (predicted count per trap and day)
#' for selected neighbourhoods, one line per neighbourhood and year.
#' @param rolling_window_2_preds_barris Summary tibble by barri and date
#' @param barri_key Lookup table with barri metadata
#' @param path_to_article_plots Output directory.
#' @param cap_y If TRUE, the y-axis stops a little above the highest mean (see below).
#' @return Path to the saved PNG with the neighbourhood time series
plot_rolling_window_2_preds_barris = function(rolling_window_2_preds_barris, barri_key, path_to_article_plots, cap_y = TRUE){


  df = rolling_window_2_preds_barris %>%
    mutate(date = as.Date(date)) %>%
    left_join(barri_key) %>%
    rename("Neighborhood" = NOM)
  # Retrospective series (apply_bg_year_levels()): dashed in the years whose level no BG catch measures.
  df$level_known = if ("year_level_measured" %in% names(df)) df$year_level_measured else TRUE
  df$series_group = paste(df$Neighborhood, format(df$date, "%Y"))

  y = as.numeric(df$bg_count_mean)
  y_finite = y[is.finite(y)]

  # With cap_y = TRUE the y-axis is capped to show the variation in the bulk of the series:
  # the cap is the largest mean not above the 99.999th percentile of the means (at or
  # just below the highest mean).
  y_cap = NA_real_
  if (cap_y & length(y_finite) > 0) {
    y_q = as.numeric(stats::quantile(y_finite, probs = 0.99999, na.rm = TRUE, names = FALSE))
    y_cap = max(y_finite[y_finite <= y_q], na.rm = TRUE)
    if (!is.finite(y_cap)) y_cap = max(y_finite, na.rm = TRUE)
  }

  imax = if (length(y) > 0 && any(is.finite(y))) which.max(y) else NA_integer_
  max_txt = if (is.finite(imax)) paste0(signif(y[imax], 3), " on ", as.character(df$date[imax]), " (", df$Neighborhood[imax], ")") else "NA"

  this_plot = df %>%
    ggplot(aes(x = date, y = bg_count_mean, color = Neighborhood, fill = Neighborhood, group = series_group)) +
    geom_ribbon(aes(ymin = bg_count_ci90ll, ymax = bg_count_ci90ul), alpha = .2, color = NA) +
    geom_line(aes(linetype = level_known)) +
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    coord_cartesian(ylim = c(0, 1.05 * y_cap)) +   # a little above the highest mean, so that no line runs along the frame; the bands above it are cut
    theme_bw() +
    guides(color = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
    theme(
      legend.position = "top",            # above the panel, one row, so that it covers no curve
      legend.direction = "horizontal",
      legend.key = element_blank()
    ) +
    xlab("Date") +
    ylab("Predicted count")

  this_path = paste0(path_to_article_plots, "rolling_window_2_preds_barris.png")

  ggsave(plot = this_plot, filename = this_path, height = 6, width = 8)

  return(this_path)
}

#' Citywide retrospective series of the BG trap model (predicted count per trap and day).
#' @param rolling_window_2_preds_citywide Tibble of citywide summaries
#' @param path_to_article_plots Output directory.
#' @return Path to the saved PNG of the citywide trajectory
plot_rolling_window_2_preds_citywide = function(rolling_window_2_preds_citywide, path_to_article_plots){

  # With the retrospective series (apply_bg_year_levels()) the line is dashed in the years whose level no BG catch
  # measures; a series without that column is drawn solid. Lines and bands are grouped by year, so that
  # the step between two years' levels (on 1 January, at the winter floor) is not drawn as a slope.
  df = rolling_window_2_preds_citywide %>% mutate(date = as.Date(date), yr = format(date, "%Y"))
  df$level_known = if ("year_level_measured" %in% names(df)) df$year_level_measured else TRUE

  this_plot = df %>% ggplot(aes(x=date, y=bg_count_mean, group = yr)) + geom_ribbon(aes(ymin = bg_count_ci90ll, ymax=bg_count_ci90ul), fill = "grey", alpha = 1, color = NA) + geom_line(aes(linetype = level_known)) + scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") + theme_bw() + xlab("Date") + ylab("Predicted count") + scale_x_date(date_breaks = "2 month", date_labels = "%m-%Y", date_minor_breaks = "1 month") + theme(axis.text.x=element_text(angle=60, hjust=1))

    this_path = paste0(path_to_article_plots, "rolling_window_2_preds_citywide.png")
    
    ggsave(this_plot, file = this_path, height = 6, width = 8)
    
  return(this_path)
    
}

#' Semantic, family-coherent palette for Urban Atlas class codes: urban fabric
#' in reds fading with density, industry purple, transport greys, port lilac,
#' extraction/construction browns, urban green bright greens, agriculture golden
#' yellows, forest/herbaceous dark green/olive, bare sand, water blue. Codes not
#' listed fall back to a grey ramp. Returns a named vector over `codes`.
.ua_semantic_palette <- function(codes) {
  ua_pal <- c(
    "11100" = "#800026", "11210" = "#BD0026", "11220" = "#E31A1C",
    "11230" = "#FF6B6B", "11240" = "#FF9E9E", "11300" = "#FFD1D1",
    "12100" = "#7B3294", "12210" = "#3B3B3B", "12220" = "#6E6E6E",
    "12230" = "#A3A3A3", "12300" = "#C2A5CF", "12400" = "#E7D4EE",
    "13100" = "#8C510A", "13300" = "#BF812D", "13400" = "#DFC27D",
    "14100" = "#41AB5D", "14110" = "#41AB5D", "14130" = "#0F7B6C",
    "14200" = "#ADDD8E",
    "21000" = "#EDB120", "22000" = "#D9A521", "23000" = "#F5E97E",
    "24000" = "#E3CE6B", "25000" = "#EFE2A3",
    "31000" = "#005A32", "32000" = "#78A22F", "33000" = "#EDE8D5",
    "40000" = "#5AB4AC", "50000" = "#2171B5"
  )
  codes <- as.character(codes)
  missing <- setdiff(codes, names(ua_pal))
  if (length(missing)) {
    ua_pal <- c(ua_pal, stats::setNames(
      grDevices::colorRampPalette(c("#BBBBBB", "#333333"))(length(missing)), missing))
  }
  ua_pal[codes]
}

#' Side-by-side Barcelona land-cover maps for the Urban Atlas 2018 and 2021
#' editions, with a common code-keyed legend (bcn_landcover_map_editions.png).
#'
#' The 2018 panel uses the `code_2018` classes already assigned to the 20 m
#' prediction lattice; the 2021 panel assigns each lattice point its class from
#' the `urban_atlas_2021` status polygons by spatial join. Both panels share the
#' deterministic semantic palette from `.ua_semantic_palette()`.
#' @return Path to the saved PNG.
make_bcn_landcover_map_editions <- function(prediction_points_20m, urban_atlas_2021,
                                            landcover_codes, path_to_article_plots) {
  dt <- data.table::as.data.table(prediction_points_20m)
  dt <- dt[!is.na(code_2018)][, code_2018 := as.character(code_2018)]

  pts <- sf::st_as_sf(dt[, .(crs3035_x, crs3035_y)],
                      coords = c("crs3035_x", "crs3035_y"), crs = 3035, remove = FALSE)
  ua21 <- urban_atlas_2021[, "code_2018"]
  names(ua21)[names(ua21) == "code_2018"] <- "code_2021"
  hit <- sf::st_join(pts, ua21, join = sf::st_intersects, left = TRUE)
  hit <- hit[!duplicated(paste(hit$crs3035_x, hit$crs3035_y)), ]
  dt[, code_2021 := as.character(sf::st_drop_geometry(hit)$code_2021)]

  long <- data.table::rbindlist(list(
    dt[, .(crs3035_x, crs3035_y, code = code_2018, edition = "2018 edition")],
    dt[!is.na(code_2021), .(crs3035_x, crs3035_y, code = code_2021, edition = "2021 edition")]
  ))
  lv <- sort(unique(long$code))
  long[, code := factor(code, levels = lv)]
  pal <- .ua_semantic_palette(lv)

  only18 <- setdiff(unique(dt$code_2018), unique(stats::na.omit(dt$code_2021)))
  only21 <- setdiff(unique(stats::na.omit(dt$code_2021)), unique(dt$code_2018))
  message("classes only in 2018 edition: ", paste(sort(only18), collapse = ", "))
  message("classes only in 2021 edition: ", paste(sort(only21), collapse = ", "))

  this_plot <- ggplot(long) +
    geom_tile(aes(x = crs3035_x, y = crs3035_y, fill = code)) +
    scale_fill_manual(
      "Land cover\n(Urban Atlas)", values = pal,
      guide = guide_legend(ncol = 1, keyheight = unit(0.85, "lines"))
    ) +
    coord_equal() +
    facet_wrap(~edition, ncol = 2) +
    ggthemes::theme_map() +
    theme(
      legend.position = "right",
      legend.key.size = unit(0.45, "cm"),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_blank()
    )
  this_path <- paste0(path_to_article_plots, "bcn_landcover_map_editions.png")
  ggsave(this_path, this_plot, width = 12, height = 6.2, dpi = 300, bg = "white")
  this_path
}

