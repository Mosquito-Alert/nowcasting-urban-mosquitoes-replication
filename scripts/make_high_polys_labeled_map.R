# =============================================================================
# Static satellite map of the consistently elevated grid cells, with the
# corroborated top-ranked cells lettered.
# -----------------------------------------------------------------------------
# Inputs:  notes/hex_context.csv        (per-cell context, from scripts/refresh_zone_notes.R;
#                                         locally_elevated -> shown; without that column: n_cred == 8)
#          notes/highpolys_letters.csv  (grid_ID -> letter for the labelled cells)
#          targets store: car_grid      (geometry only; tar_read invalidates nothing)
# Output:  high_polys_credible_labeled.png and high_polys_all_credible_hatched.png, at the paths set
#          in OUT_MAIN and OUT_SI below (the article's image folder on the authors' machine: set
#          them to a folder of your own)
#
# Run from the project root:  Rscript scripts/make_high_polys_labeled_map.R [reliable | all]
# Basemap tiles are fetched from Esri.WorldImagery via {maptiles} (needs network).
# =============================================================================

suppressMessages({
  library(targets); library(sf); library(data.table)
  library(maptiles); library(terra); library(ggplot2)
})

# MODE: "reliable" (only cells passing the reliability
# standard, lettered) or "all" (every static-credible cell, non-reliable
# ones hatched, no letters). Both are produced when run without arguments.
MODE <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "both"
source("R/parameters.R")   # path_to_article_plots: the folder the figures are written to
OUT_MAIN <- path.expand(file.path(path_to_article_plots, "high_polys_credible_labeled.png"))
OUT_SI   <- path.expand(file.path(path_to_article_plots, "high_polys_all_credible_hatched.png"))

ctx <- fread("notes/hex_context.csv")
let <- fread("notes/highpolys_letters.csv")
draw_map <- function(mode) {
# Shown set: "all" = the static-credible cells (locally elevated beyond land
# cover), non-reliable ones hatched; "reliable" = only cells passing the
# reliability standard (no hatching needed). A hex_context without the column
# locally_elevated: the cells credible in all eight years.
if ("locally_elevated" %in% names(ctx)) {
  cred <- ctx[locally_elevated %in% TRUE]
  if (mode == "reliable") cred <- cred[reliable %in% TRUE]
  cat(mode, ": showing", nrow(cred), "cells\n")
} else {
  cred <- ctx[n_cred == 8]
  cat("showing", nrow(cred), "all-8-years cells (legacy hex_context)\n")
}
# lettered/marked cells may include reference cells outside the shown set
# (e.g. the Montjuic cemetery cell, credible in 4 of 8 years)
stopifnot(nrow(cred) > 0, all(let$grid_ID %in% ctx$grid_ID))

cg <- tar_read(car_grid)
cg$grid_ID <- as.integer(as.character(cg$grid_ID))
g <- merge(cg[, "grid_ID"], as.data.frame(cred[, .(grid_ID)]), by = "grid_ID")
g <- st_transform(g, 3857)
gl <- merge(st_transform(cg[, "grid_ID"], 3857), as.data.frame(let), by = "grid_ID")
if (mode == "all") gl <- gl[0, ]   # the map of all cells carries no letters

# tiles over the municipality (padded), the extent of the article's figure
g_all <- merge(cg[, "grid_ID"], as.data.frame((if ("locally_elevated" %in% names(ctx)) ctx[locally_elevated %in% TRUE] else ctx[n_cred == 8])[, .(grid_ID)]), by = "grid_ID")
bb <- st_as_sfc(st_bbox(st_buffer(st_union(st_geometry(st_transform(g_all, 3857))), 900)))
tiles <- get_tiles(bb, provider = "Esri.WorldImagery", zoom = 14, crop = TRUE)
tdf <- as.data.frame(tiles, xy = TRUE)
names(tdf)[3:5] <- c("r", "gg", "b")
tdf$hex <- rgb(tdf$r, tdf$gg, tdf$b, maxColorValue = 255)

lc <- st_coordinates(suppressWarnings(st_centroid(st_geometry(gl))))
lab <- data.frame(x = lc[, 1], y = lc[, 2], letter = gl$letter)

# Reliability hatching: if hex_context carries the reliability
# columns (scripts/refresh_zone_notes.R merges them from ma_effort_robustness),
# hatch the shown cells that fail the reliability standard (`reliable`).
hatch_sf <- NULL
frag_ids <- if (mode == "reliable") {
  character(0)
} else if ("reliable" %in% names(ctx)) {
  cred[!(reliable %in% TRUE), grid_ID]
} else if ("effort_robust" %in% names(ctx)) {
  seed_ok <- if ("seed_stable" %in% names(ctx)) ctx$seed_stable %in% TRUE else TRUE
  ctx[n_cred == 8 & (!(effort_robust %in% TRUE) | !seed_ok), grid_ID]
} else {
  cat("no reliability columns in hex_context; no hatching drawn\n")
  character(0)
}
if (length(frag_ids)) {
  u <- st_union(st_geometry(g[g$grid_ID %in% frag_ids, ]))
  bb2 <- st_bbox(u)
  # 45-degree lines y = x + c; c chosen so the family sweeps the whole bbox
  ic <- seq(bb2[["ymin"]] - bb2[["xmax"]], bb2[["ymax"]] - bb2[["xmin"]], by = 45)
  lines <- st_sfc(lapply(ic, function(c0)
    st_linestring(rbind(c(bb2[["xmin"]], bb2[["xmin"]] + c0),
                        c(bb2[["xmax"]], bb2[["xmax"]] + c0)))),
    crs = st_crs(g))
  hh <- suppressWarnings(st_intersection(lines, u)); hh <- hh[!st_is_empty(hh)]
  if (length(hh)) hatch_sf <- st_sf(geometry = hh)
  cat("hatching", length(frag_ids), "cells failing the reliability standard\n")
}

p <- ggplot() +
  geom_raster(data = tdf, aes(x, y, fill = hex)) +
  scale_fill_identity() +
  geom_sf(data = g, fill = "black", alpha = 0.25, colour = "#9BDCF5",
          linewidth = 0.55) +
  { if (!is.null(hatch_sf)) geom_sf(data = hatch_sf, colour = "#9BDCF5", linewidth = 0.4) } +
  geom_sf(data = gl, fill = NA, colour = "white", linewidth = 1.1) +
  geom_text(data = lab[lab$letter != "*", ], aes(x, y, label = letter), colour = "#F5C242",
            fontface = "bold", size = 6.2) +
  # asterisks are small glyphs: draw them larger and pulled down to the cell centre
  geom_text(data = lab[lab$letter == "*", ], aes(x, y, label = letter), colour = "#F5C242",
            fontface = "bold", size = 11, vjust = 0.3) +
  coord_sf(expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6))

asp <- diff(st_bbox(bb)[c(2, 4)]) / diff(st_bbox(bb)[c(1, 3)])
OUT <- if (mode == "reliable") OUT_MAIN else OUT_SI
ggsave(OUT, p, width = 8, height = 8 * asp, dpi = 300, bg = "white")
cat("wrote", OUT, "with", nrow(g), "cells,", nrow(gl), "lettered:",
    paste(sort(gl$letter), collapse = ""), "\n")
}
for (m in if (MODE == "both") c("reliable", "all") else MODE) draw_map(m)
