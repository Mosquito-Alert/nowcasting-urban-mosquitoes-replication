#!/usr/bin/env Rscript
# ============================================================================
# What the agency's risk zones are made of, and how they relate to the model's
# elevated 400 m cells. Two descriptive tables for the article's comparison with
# the agency's risk zones; no model is run and no target is built (reads
# prepared_prediction_points_20m, car_grid, the zone shapefiles and
# notes/hex_context.csv, which scripts/refresh_zone_notes.R writes).
#
#   Rscript scripts/aspb_zone_context.R
# ASPB_NULL_REPS (default 200) sets the number of random placements of the zones.
#
# Writes
#   notes/aspb_zone_landcover_by_band.csv   land-cover composition, distance to
#       private green: inside the zones and in rings around them (the bands of
#       make_aspb_distance_gradient()), pooled over zone years. Explains the
#       "peak just outside the zones" pattern: it uses no model output.
#   notes/aspb_zone_cell_association.csv    share of zones that touch a locally
#       elevated / reliable cell, against two placement nulls (anywhere in the
#       municipality; anywhere on the same land-cover group), and the converse
#       (share of elevated / reliable cells that ever held a zone, against all cells).
# ============================================================================
suppressPackageStartupMessages({library(targets); library(data.table); library(sf)})
source("R/aspb_functions.R")
set.seed(1)
n_null <- as.integer(Sys.getenv("ASPB_NULL_REPS", "200"))

lc_group <- function(code) data.table::fcase(
  code == "11100", "continuous urban fabric (>80%)",
  code %in% c("11210", "11220"), "dense/medium discontinuous fabric (30-80%)",
  code %in% c("11230", "11240", "11300"), "low-density fabric, isolated structures",
  code == "12100", "industrial, commercial, public units",
  code %in% c("12210", "12220", "12230", "12300", "12400"), "roads, rail, port, airport",
  code == "14100", "green urban areas", code == "14200", "sports and leisure",
  substr(code, 1, 1) %in% c("2", "3"), "agricultural, forest, semi-natural", default = "other")

## ---- inputs -------------------------------------------------------------------
pp <- data.table::as.data.table(tar_read(prepared_prediction_points_20m)); pp <- pp[year == max(year)]
pp <- pp[, .(id, lon, lat, lc = lc_group(as.character(code_2018)), dgreen = dist_nearest_private_green)]
pp <- pp[sort(sample(.N, min(.N, 80000L)))]                       # a uniform sample of the 20 m lattice is enough for shares
z <- aspb_risk_zones_only(load_aspb_zones("data/aspb_risk_zones"))
pts <- sf::st_transform(sf::st_as_sf(pp, coords = c("lon", "lat"), crs = 4326), sf::st_crs(z))

## ---- 1. what the zones are made of ------------------------------------------------
brks <- c(-Inf, 0, 100, 250, 500, 1000, Inf); labs <- c("Inside", "0-100", "100-250", "250-500", "500-1000", ">1000")
bands <- data.table::rbindlist(lapply(sort(unique(z$year)), function(ay) {
  zy <- sf::st_union(z[z$year == ay, ]); inside <- lengths(sf::st_intersects(pts, zy)) > 0
  dist <- as.numeric(sf::st_distance(pts, sf::st_boundary(zy)))
  data.table::data.table(zone_year = ay, band = cut(ifelse(inside, -dist, dist), brks, labs), lc = pp$lc, dgreen = pp$dgreen)
}))
comp <- data.table::dcast(bands[, .N, by = .(band, lc)][, share := round(100 * N / sum(N), 1), by = band], lc ~ band, value.var = "share", fill = 0)
data.table::setcolorder(comp, c("lc", labs)); comp <- comp[order(-Inside)]
dg <- bands[, .(lc = "[mean distance to private green, m]", v = round(mean(dgreen, na.rm = TRUE))), by = band]
dm <- bands[, .(lc = "[median distance to private green, m]", v = round(stats::median(dgreen, na.rm = TRUE))), by = band]
sh <- bands[, .(lc = "[share of the lattice in the band, %]", v = round(100 * .N / nrow(bands), 1)), by = band]
extra <- data.table::dcast(rbind(dg, dm, sh), lc ~ band, value.var = "v"); data.table::setcolorder(extra, c("lc", labs))
out1 <- rbind(comp, extra); data.table::fwrite(out1, "notes/aspb_zone_landcover_by_band.csv")
cat("\nLand-cover composition by distance band (% of lattice points in the band), pooled over zone years", paste(range(z$year), collapse = "-"), "\n"); print(out1)

## ---- 2. zones against the model's elevated cells (400 m) -----------------------------
hc <- data.table::fread("notes/hex_context.csv"); hc[, grid_ID := as.character(grid_ID)]
cg <- tar_read(car_grid); cg$grid_ID <- as.character(cg$grid_ID)
cg <- merge(cg, hc[, .(grid_ID, static_med_full, locally_elevated, reliable)], by = "grid_ID")   # the municipal cells
zc <- sf::st_transform(z, sf::st_crs(cg)); ptc <- sf::st_transform(pts, sf::st_crs(cg))
city <- sf::st_union(cg)
score <- function(g) { hit <- sf::st_intersects(g, cg); ok <- lengths(hit) > 0
  c(zones_scored = sum(ok),
    touch_elevated = mean(vapply(hit[ok], function(i) any(cg$locally_elevated[i]), logical(1))),
    touch_reliable = mean(vapply(hit[ok], function(i) any(cg$reliable[i]), logical(1)))) }
g0 <- sf::st_geometry(zc); cen <- suppressWarnings(sf::st_coordinates(sf::st_centroid(g0)))
move <- function(new_xy) sf::st_sfc(lapply(seq_along(g0), function(i) g0[[i]] + (new_xy[i, ] - cen[i, ])), crs = sf::st_crs(g0))
zone_lc <- pp$lc[sf::st_nearest_feature(sf::st_centroid(g0), ptc)]; pxy <- sf::st_coordinates(ptc)
null_any <- t(replicate(n_null, score(move(sf::st_coordinates(sf::st_sample(city, size = length(g0), exact = TRUE))))))
null_lc <- t(replicate(n_null, score(move(pxy[vapply(zone_lc, function(l) { k <- which(pp$lc == l); k[sample.int(length(k), 1L)] }, integer(1)), , drop = FALSE]))))
obs <- score(g0)
summ <- function(m, nm) data.table::data.table(null = nm, stat = colnames(m), null_mean = round(colMeans(m), 3),
                                               null_q05 = round(apply(m, 2, stats::quantile, .05), 3), null_q95 = round(apply(m, 2, stats::quantile, .95), 3))
assoc <- merge(data.table::data.table(stat = names(obs), observed = round(obs, 3)),
               rbind(summ(null_any, "anywhere in the municipality"), summ(null_lc, "anywhere on the same land-cover group")), by = "stat")[stat != "zones_scored"]
ever <- lengths(sf::st_intersects(cg, zc)) > 0
conv <- data.table::data.table(stat = c("cells that ever held a zone: all municipal cells", "... locally elevated cells", "... reliable cells"),
                               observed = round(c(mean(ever), mean(ever[cg$locally_elevated %in% TRUE]), mean(ever[cg$reliable %in% TRUE])), 3),
                               null = sprintf("n = %d", c(nrow(cg), sum(cg$locally_elevated %in% TRUE), sum(cg$reliable %in% TRUE))))
out2 <- rbind(assoc, conv, fill = TRUE); data.table::fwrite(out2, "notes/aspb_zone_cell_association.csv")
cat(sprintf("\nZones against the elevated cells (%d zone-years, %d null replicates; hex_context as of the last zone-notes refresh)\n", length(g0), n_null)); print(out2)
