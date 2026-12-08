# aspb_functions.R
# Yearly BG-count mapping and comparison of model predictions against the ASPB
# (Agencia de Salut Publica de Barcelona) seasonal mosquito risk zones.
#
# Rationale for the year-lag comparison: ASPB defines risk zones at the start of
# each season (from prior experience, human density, tourist sites, etc.) and
# then prioritises those zones for treatment. If treatment works, a zone flagged
# for year Y should be less of a hotspot during year Y. So model predictions from
# year X may align better with ASPB zones declared for year X+1 (untreated-state
# risk) than with the same-year zones. We therefore report both same-year and
# year X -> X+1 comparisons.

# Attach projected coords (EPSG:3035 crs3035_x/y) + lon/lat to the yearly preds.
# point_id in the yearly preds is the row index (.I) of
# prepared_prediction_points_20m[year == 2023], so we join on that.
attach_xy_to_bg_year_preds <- function(bg_year_preds, prepared_prediction_points_20m) {
  pts <- data.table::as.data.table(prepared_prediction_points_20m)
  pts <- pts[year == 2023]
  xy <- data.table::data.table(
    point_id  = seq_len(nrow(pts)),
    crs3035_x = pts$crs3035_x,
    crs3035_y = pts$crs3035_y
  )
  d <- data.table::as.data.table(bg_year_preds)
  merge(d, xy, by = "point_id", all.x = TRUE)
}

# Load every ASPB risk-zone delivery and return one layer with a common schema.
#
# The agency delivers the zones in two shapes: one multi-year file
# (zones_risc_2019_2025.shp; columns `year`, `name`) and single-year files
# (zones_risc_2026.shp; columns `id`, `codi`, `nom`, the year only in the file
# name and as the first two digits of `codi`, the agency's zone type as its
# suffix). All deliveries live side by side, untouched, in
# data/aspb_risk_zones/; this function is the only place that knows their
# schemas. Returns sf with year (integer), zid (1..n within year), name, code,
# type (NA before 2026), source_file, in the CRS of the first delivery.
#
# @param shp_paths A directory, or a vector of paths (non-.shp entries, e.g. the
#   sidecar files a format = "file" target also tracks, are ignored).
load_aspb_zones <- function(shp_paths = "data/aspb_risk_zones") {
  if (length(shp_paths) == 1L && dir.exists(shp_paths)) {
    shp_paths <- list.files(shp_paths, pattern = "^zones_risc_.*[.]shp$", full.names = TRUE)
  }
  shp_paths <- sort(unique(shp_paths[grepl("[.]shp$", shp_paths)]))
  if (!length(shp_paths)) stop("load_aspb_zones(): no zones_risc_*.shp found")
  one <- function(p) {
    z <- sf::st_read(p, quiet = TRUE)
    nm <- names(z)
    yrs <- as.integer(regmatches(basename(p), gregexpr("[0-9]{4}", basename(p)))[[1]])
    year <- if ("year" %in% nm) as.integer(as.character(z$year))
            else if (length(yrs) == 1L) rep(yrs, nrow(z))
            else stop("load_aspb_zones(): no `year` column and no single year in the name of ", basename(p))
    if (anyNA(year)) stop("load_aspb_zones(): missing zone year in ", basename(p))
    if (length(yrs) && (min(year) < min(yrs) || max(year) > max(yrs)))
      stop("load_aspb_zones(): years in ", basename(p), " fall outside the span in its name")
    code <- if ("codi" %in% nm) as.character(z$codi) else NA_character_
    sf::st_sf(year = year,
              name = if ("name" %in% nm) as.character(z$name) else if ("nom" %in% nm) as.character(z$nom) else NA_character_,
              code = code,
              type = ifelse(is.na(code), NA_character_, sub("^.*_", "", code)),
              source_file = basename(p),
              geometry = sf::st_geometry(z))
  }
  zs <- lapply(shp_paths, one)
  crs0 <- sf::st_crs(zs[[1]])
  zs <- lapply(zs, function(z) if (sf::st_crs(z) != crs0) sf::st_transform(z, crs0) else z)
  z <- do.call(rbind, zs)
  per_year <- tapply(z$source_file, z$year, function(x) length(unique(x)))
  if (any(per_year > 1L))
    stop("load_aspb_zones(): year(s) ", paste(names(per_year)[per_year > 1L], collapse = ", "),
         " appear in more than one delivery; remove the superseded file")
  z <- z[order(z$year), ]
  z$zid <- stats::ave(seq_len(nrow(z)), z$year, FUN = seq_along)
  z[, c("year", "zid", "name", "code", "type", "source_file")]
}

# The zones the article analyses: every feature of the agency's layers, all of
# them treated as risk zones. Where a layer carries a zone type (the last part of
# the zone code), `zone_types` can restrict it to the given types, for sensitivity
# checks only; layers without a type are always kept whole.
aspb_risk_zones_only <- function(aspb_zones, zone_types = NULL) {
  if (is.null(zone_types)) return(aspb_zones)
  aspb_zones[is.na(aspb_zones$type) | aspb_zones$type %in% zone_types, ]
}

# All-years risk-zone comparison: each year's ASPB zones (yellow)
# over the BG-count estimates of the preceding year -- the information the zones
# would have been drawn from -- as within-year quartiles. One panel per zone year.
make_risk_zone_comparison_all_years <- function(bg_year_xy, aspb_zones, path_to_article_plots,
                                                zone_types = NULL,
                                                value_col = "bg_count_day_mean",
                                                file = "risk_zone_comparison_all_years.png") {
  bgxy <- data.table::as.data.table(bg_year_xy)
  zones <- aspb_risk_zones_only(aspb_zones, zone_types)
  zone_years <- sort(unique(zones$year))
  zone_years <- zone_years[(zone_years - 1L) %in% unique(bgxy$year)]
  if (!length(zone_years)) stop("make_risk_zone_comparison_all_years(): no zone year has estimates for its preceding year")
  lab <- function(zy) sprintf("%d zones / %d estimates", zy, zy - 1L)
  panels <- data.table::rbindlist(lapply(zone_years, function(zy) {
    d <- bgxy[year == zy - 1L, c("crs3035_x", "crs3035_y", value_col), with = FALSE]
    data.table::setnames(d, value_col, ".val")
    d[, qbg := cut(.val, stats::quantile(.val, probs = seq(0, 1, 0.25), na.rm = TRUE),
                   labels = FALSE, include.lowest = TRUE)]
    d[, panel := lab(zy)]
    d
  }))
  zsf <- sf::st_transform(zones[zones$year %in% zone_years, ], 3035)
  zsf$panel <- factor(lab(zsf$year), levels = lab(zone_years))
  panels[, panel := factor(panel, levels = lab(zone_years))]
  p <- ggplot2::ggplot(panels) +
    ggplot2::geom_tile(ggplot2::aes(crs3035_x, crs3035_y, fill = factor(qbg))) +
    ggplot2::geom_sf(data = zsf, colour = "yellow", fill = NA, linewidth = 0.35, inherit.aes = FALSE) +
    ggplot2::scale_fill_brewer("BG count\nquartile", palette = "Blues") +
    ggplot2::facet_wrap(~panel, ncol = 4) +
    ggplot2::coord_sf(expand = FALSE) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "right", strip.text = ggplot2::element_text(size = 9),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 13, height = 6.5, dpi = 200, bg = "white")
  this_path
}

# Overlap between the ASPB zones and the model's count surface: the source of
# the article's "N of M zones contain estimates in the top two quartiles / top
# quartile".
#
# For each zone the lattice points inside it are classed by the within-year
# quartile of `value_col` for the estimate year (the preceding year by default,
# matching the figure captions; "same" takes the estimates of the zones' own year). Two
# rules are reported side by side because they differ a lot: `any_*` = at least
# one point of the zone falls in the band; `med_*` = the zone's median point does. `null_reps` > 0
# adds a placement null: every zone is moved, shape intact, and the same shares
# are recomputed; the summary carries the null mean and 5-95% range. With
# `null_shift_m = Inf` (default) the zone lands on a random lattice point
# anywhere in the city ("what would zones dropped at random score?"); a finite
# value moves it by a uniform vector within +/- that many metres instead (a
# stricter, local null that keeps the zone in a similar part of town). A move
# is redrawn until at least half as many lattice points fall inside the zone as
# in its true position, so it stays in the city.
#
# @return data.table, one row per zone, with attr "summary" (shares by year and
#   pooled, per rule) and attr "null" (when requested).
make_aspb_zone_overlap <- function(bg_year_xy, aspb_zones, pairing = c("preceding", "same"),
                                   zone_types = NULL, value_col = "bg_count_day_mean",
                                   null_reps = 0L, null_shift_m = Inf, seed = 1L) {
  pairing <- match.arg(pairing)
  d <- data.table::as.data.table(bg_year_xy)[, c("year", "crs3035_x", "crs3035_y", value_col), with = FALSE]
  data.table::setnames(d, c("year", "x", "y", "val"))
  zones <- sf::st_transform(aspb_risk_zones_only(aspb_zones, zone_types), 3035)
  lag <- if (pairing == "preceding") 1L else 0L
  zone_years <- sort(unique(zones$year)); zone_years <- zone_years[(zone_years - lag) %in% unique(d$year)]
  in_poly <- function(px, py, g, dx = 0, dy = 0) {          # indices of lattice points inside polygon g shifted by (dx, dy)
    bb <- sf::st_bbox(g)
    cand <- which(px >= bb[["xmin"]] + dx & px <= bb[["xmax"]] + dx & py >= bb[["ymin"]] + dy & py <= bb[["ymax"]] + dy)
    if (!length(cand)) return(integer(0))
    pts <- sf::st_as_sf(data.frame(x = px[cand] - dx, y = py[cand] - dy), coords = c("x", "y"), crs = 3035)
    cand[lengths(sf::st_intersects(pts, g)) > 0]
  }
  score <- function(q) list(n_pts = length(q), any_top2q = any(q >= 3L), any_top1q = any(q == 4L),
                            med_top2q = stats::median(q) >= 3, med_top1q = stats::median(q) >= 4)
  set.seed(seed)
  res <- list(); nul <- list()
  for (zy in zone_years) {
    dy_ <- d[year == zy - lag]
    q <- cut(dy_$val, stats::quantile(dy_$val, probs = seq(0, 1, 0.25), na.rm = TRUE), labels = FALSE, include.lowest = TRUE)
    zz <- zones[zones$year == zy, ]
    for (k in seq_len(nrow(zz))) {
      g <- sf::st_geometry(zz)[k]
      idx <- in_poly(dy_$x, dy_$y, g)
      if (!length(idx)) next
      res[[length(res) + 1L]] <- c(list(zone_year = zy, estimate_year = zy - lag, zid = zz$zid[k]), score(q[idx]))
      for (r in seq_len(null_reps)) {
        for (try in 1:25) {
          sh <- if (is.finite(null_shift_m)) stats::runif(2, -null_shift_m, null_shift_m) else {
            ri <- sample.int(nrow(dy_), 1L)      # (not `r`: that is the replicate counter)
            c(dy_$x[ri] - mean(dy_$x[idx]), dy_$y[ri] - mean(dy_$y[idx]))
          }
          jdx <- in_poly(dy_$x, dy_$y, g, sh[1], sh[2])
          if (length(jdx) >= 0.5 * length(idx)) break
        }
        if (length(jdx)) nul[[length(nul) + 1L]] <- c(list(rep = r, zone_year = zy), score(q[jdx]))
      }
    }
  }
  out <- data.table::rbindlist(res)
  share <- function(x) x[, .(zones = .N, any_top2q = mean(any_top2q), any_top1q = mean(any_top1q),
                             med_top2q = mean(med_top2q), med_top1q = mean(med_top1q))]
  summ <- rbind(cbind(zone_year = as.character(sort(unique(out$zone_year))), out[order(zone_year), share(.SD), by = zone_year][, -1]),
                cbind(zone_year = "all", share(out)))
  data.table::setattr(out, "summary", summ)
  data.table::setattr(out, "pairing", pairing)
  if (length(nul)) {
    nl <- data.table::rbindlist(nul)
    per_rep <- nl[, .(any_top2q = mean(any_top2q), any_top1q = mean(any_top1q),
                      med_top2q = mean(med_top2q), med_top1q = mean(med_top1q)), by = rep]
    data.table::setattr(out, "null", per_rep[, lapply(.SD, function(v) c(mean = mean(v), q05 = stats::quantile(v, 0.05, names = FALSE),
                                                                           q95 = stats::quantile(v, 0.95, names = FALSE))),
                                             .SDcols = -"rep"][, stat := c("mean", "q05", "q95")][])
  }
  out[]
}

# Single-year BG-count-quartile surface with ASPB risk zones outlined in yellow.
# Greyscale BG-count quartiles with yellow zone outlines for contrast.
make_risk_zone_comparison_blue_yellow <- function(bg_year_xy, aspb_zones,
                                                  path_to_article_plots, this_year,
                                                  zone_year = this_year,
                                                  value_col = "bg_count_day_mean",
                                                  file = NULL, legend_inside = NULL,
                                                  width = 7, height = 6) {
  d <- data.table::as.data.table(bg_year_xy)[year == this_year]
  d$.val <- d[[value_col]]
  d[, qbg := cut(.val, stats::quantile(.val, probs = seq(0, 1, 0.25), na.rm = TRUE),
                 labels = FALSE, include.lowest = TRUE)]
  this_rzs <- sf::st_transform(aspb_zones[aspb_zones$year == zone_year, ], 3035)
  # Greyscale quartiles so the fill palette does not clash with the (turbo)
  # BG-count map placed to its left in the combined figure, but the ASPB
  # risk-zone perimeters stay yellow to stand out against the greys.
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_tile(ggplot2::aes(x = crs3035_x, y = crs3035_y, fill = factor(qbg)), alpha = 1) +
    ggplot2::geom_sf(data = this_rzs, colour = "yellow", fill = NA, linewidth = 0.55) +
    ggplot2::scale_fill_manual(stringr::str_wrap("BG Count Quartile", width = 10),
                               values = c("grey90", "grey75", "grey58", "grey42")) +
    ggplot2::coord_sf(expand = FALSE) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.title.position = "left")
  # `legend_inside` (x and y, as fractions of the panel) puts the legend over the empty
  # corner of the map, so that the map fills the width of the file.
  if (!is.null(legend_inside))
    p <- p + ggplot2::theme(legend.position = "inside", legend.position.inside = legend_inside,
                            legend.title.position = "top")
  if (is.null(file)) file <- sprintf("risk_zone_comparison_%d.png", this_year)
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = width, height = height, dpi = 200)
  this_path
}

# Distance-band gradient: the expected trap count inside the ASPB risk zones and
# in rings around them (0-100 m, 100-250 m, ... from the nearest zone).
# Tests the "risk peaks just outside the zones" pattern. Each zone year is set
# against the model's surface of the same year; the mean is taken over lattice
# points and years. The value is the expected catch per trap-day (the year's
# mean of the daily expected counts). `values_csv`, when given, receives the
# values drawn.
make_aspb_distance_gradient <- function(bg_year_xy, aspb_zones, path_to_article_plots,
                                        file = "aspb_distance_gradient.png",
                                        values_csv = NULL) {
  d <- data.table::as.data.table(bg_year_xy)
  upts <- unique(d[, .(point_id, lon, lat)], by = "point_id")
  pts_sf <- sf::st_transform(sf::st_as_sf(upts, coords = c("lon", "lat"), crs = 4326),
                             sf::st_crs(aspb_zones))
  brks <- c(-Inf, 0, 100, 250, 500, 1000, Inf)
  labs <- c("Inside", "0-100", "100-250", "250-500", "500-1000", ">1000")

  band_dt <- data.table::rbindlist(lapply(sort(unique(aspb_zones$year)), function(ay) {
    zy <- sf::st_union(aspb_zones[aspb_zones$year == ay, ])
    inside <- lengths(sf::st_intersects(pts_sf, zy)) > 0
    dist_m <- as.numeric(sf::st_distance(pts_sf, sf::st_boundary(zy)))
    signed <- ifelse(inside, -dist_m, dist_m)
    data.table::data.table(point_id = upts$point_id, aspb_year = ay,
                           band = cut(signed, breaks = brks, labels = labs))
  }))

  dl <- d[, .(point_id, model_year = year, bg = bg_count_day_mean)]
  m <- merge(dl, band_dt, by.x = c("point_id", "model_year"),
             by.y = c("point_id", "aspb_year"))
  agg <- m[, .(bg = mean(bg, na.rm = TRUE), n = .N), by = .(band)][!is.na(band)]
  agg[, band := factor(band, levels = labs)]
  data.table::setorder(agg, band)
  if (!is.null(values_csv))
    data.table::fwrite(agg[, .(band, females_per_trap_day = bg, point_years = n)], values_csv)
  p <- ggplot2::ggplot(agg, ggplot2::aes(x = band, y = bg, group = 1)) +
    ggplot2::geom_line(colour = "#d95f02", linewidth = 1) +
    ggplot2::geom_point(colour = "#d95f02", size = 2.5) +
    ggplot2::geom_vline(xintercept = 1.5, linetype = 2, colour = "grey40") +
    ggplot2::labs(x = "Distance from the nearest ASPB risk zone (m)",
                  y = "Expected females per trap-day") +
    ggplot2::theme_minimal(base_size = 15)
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 6, height = 6, dpi = 200, bg = "white")
  this_path
}

# Single-year surface of a chosen value column (e.g. year-averaged daily BG
# count for one year), for the article's top-panel map.
make_bcn_map_bg_year_single <- function(bg_year_xy, path_to_article_plots, this_year,
                                        value_col = "bg_count_day_mean",
                                        fill_label = "Mean daily\nBG count",
                                        cap = NA, file = NULL) {
  d <- data.table::as.data.table(bg_year_xy)[year == this_year]
  d$.val <- d[[value_col]]
  if (is.finite(cap)) d$.val <- pmin(d$.val, cap)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = crs3035_x, y = crs3035_y, fill = .val)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c(fill_label, option = "turbo") +
    ggplot2::coord_equal() + ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "right",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  if (is.null(file)) file <- sprintf("map_bg_year_preds_bg_means_%d.png", this_year)
  this_path <- paste0(path_to_article_plots, file)
  # bg = "white": theme_void leaves the PNG transparent, which previews as black
  ggplot2::ggsave(this_path, p, width = 7, height = 6, dpi = 200, bg = "white")
  this_path
}

# Single-year signal-to-noise-ratio surface (map_bg_year_preds_snr_<year>.png).
# SNR = mean predicted BG count / its standard deviation, per prediction point.
# Computed from the sum and sum_sd columns of bg_year_preds (mean/sd is invariant
# to daily-vs-annual scaling), matching the article caption "mean predicted value
# divided by its standard deviation".
make_bcn_map_bg_year_snr <- function(bg_year_xy, path_to_article_plots, this_year,
                                     file = NULL) {
  d <- data.table::as.data.table(bg_year_xy)[year == this_year]
  d$.val <- d$bg_count_year_sum / pmax(d$bg_count_year_sum_sd, 1e-9)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = crs3035_x, y = crs3035_y, fill = .val)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c("SNR", option = "turbo") +
    ggplot2::coord_equal() + ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "right",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  if (is.null(file)) file <- sprintf("map_bg_year_preds_snr_%d.png", this_year)
  this_path <- paste0(path_to_article_plots, file)
  ggplot2::ggsave(this_path, p, width = 8, height = 7, dpi = 150, bg = "white")
  this_path
}
