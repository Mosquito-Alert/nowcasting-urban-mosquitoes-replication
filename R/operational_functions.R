# ============================================================================
# Decision-support output for the Barcelona Public Health Agency.
# ----------------------------------------------------------------------------
#   make_riskzone_progression_fig() -- how a year's top-risk cells firm up
#                                      across the season (pre-season forecast
#                                      -> early season -> peak), at the scale of
#                                      the presence model's 400 m hexagons.
# ============================================================================

#' Season-progression of a year's top-risk zones.
#'
#' For one target year, the MA model refit at each operational snapshot (1 Jan =
#' pre-season forecast from prior years only; 1 Jun = early season; 1 Sep =
#' peak) predicts that year's presence surface. This faceted map highlights the
#' top-`(1 - top_pct)` cells at each snapshot over a neighbourhood outline,
#' showing how much of the end-of-season picture is already visible early.
#'
#' @param riskzone_snapshots list from make_riskzone_snapshots() (year, label, cp).
#' @param car_grid The hexagon grid (sf).
#' @param barri_polys Neighbourhood polygons (sf); the outline drawn is their union.
#' @param path_to_article_plots Output directory (the file name is pasted onto it).
#' @param year The target year.
#' @param top_pct Quantile of the predicted probability above which a cell is highlighted (0.90: the
#'   top 10%).
#' @param file Output filename.
#' @return path to the saved PNG.
make_riskzone_progression_fig <- function(riskzone_snapshots, car_grid, barri_polys,
                                          path_to_article_plots, year = 2025,
                                          top_pct = 0.90,
                                          file = "riskzone_progression.png") {
  ord <- c("1 Jan", "1 Jun", "1 Sep")
  recs <- Filter(function(r) r$year == year, riskzone_snapshots)
  if (!length(recs)) stop("No riskzone snapshots for year ", year)

  cg <- sf::st_transform(car_grid, 4326)
  cg$grid_ID <- as.character(cg$grid_ID)
  bp <- sf::st_union(sf::st_transform(barri_polys, 4326))

  panels <- lapply(recs, function(r) {
    cp <- data.table::as.data.table(r$cp)
    cp[, grid_ID := as.character(grid_ID)]
    thr <- as.numeric(stats::quantile(cp$p, top_pct, na.rm = TRUE))
    m <- merge(cg[, "grid_ID"], as.data.frame(cp), by = "grid_ID")
    m$high <- m$p >= thr
    m$label <- factor(r$label, levels = ord)
    m
  })
  allsf <- do.call(rbind, panels)
  hi <- allsf[allsf$high, ]

  lab_pct <- round((1 - top_pct) * 100)
  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = sf::st_sf(geometry = bp), fill = "grey92", colour = NA) +
    ggplot2::geom_sf(data = allsf[!allsf$high, ], fill = "grey85", colour = NA) +
    ggplot2::geom_sf(data = hi, fill = "#b2182b", colour = NA) +
    ggplot2::geom_sf(data = sf::st_sf(geometry = bp), fill = NA, colour = "grey55", linewidth = 0.2) +
    ggplot2::facet_wrap(~label, nrow = 1) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", size = 12),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA))

  out <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(out, p, width = 11, height = 4.4, dpi = 200, bg = "white")
  out
}

