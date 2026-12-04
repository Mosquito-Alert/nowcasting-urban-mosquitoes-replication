#!/usr/bin/env Rscript
# ============================================================================
# The article's land-cover table: the classes of the Copernicus Urban Atlas (2018 edition) present
# within the municipality of Barcelona, with the share of the municipality's area in each.
# ----------------------------------------------------------------------------
# The Urban Atlas polygons (target urban_atlas_2018) are cut to the municipal perimeter (target
# bcn_map_perimeter) and their areas summed by class. The percentages are shares of the perimeter's
# area (101.8 km2); the classes cover the whole municipality.
#
# Needs: the two targets in the pipeline's store. It builds nothing.
#
# Run from the project root:
#   Rscript scripts/landcover_table.R [<out csv>]
#
# Writes the table to the csv file given as the argument (default notes/landcover_table.csv) and prints it.
# ============================================================================
suppressMessages({library(targets); library(sf); library(data.table)})
out <- commandArgs(trailingOnly = TRUE); out <- if (length(out)) out[1] else "notes/landcover_table.csv"
ua <- tar_read(urban_atlas_2018); per <- tar_read(bcn_map_perimeter)
stopifnot(sf::st_crs(ua) == sf::st_crs(per), !sf::st_is_longlat(ua))
x <- suppressWarnings(sf::st_intersection(ua[, c("code_2018", "class_name")], sf::st_geometry(per)))
tab <- data.table(code = as.character(x$code_2018), name = as.character(x$class_name), area = as.numeric(sf::st_area(x)))
tab <- tab[, .(area_km2 = sum(area) / 1e6), by = .(name, code)]
municipality_km2 <- as.numeric(sum(sf::st_area(per))) / 1e6
tab[, coverage_pct := 100 * area_km2 / municipality_km2]
setorder(tab, -coverage_pct)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
fwrite(tab[, .(name, code, area_km2 = round(area_km2, 4), coverage_pct = round(coverage_pct, 2))], out)
options(width = 160)
print(tab[, .(name, code, coverage_pct = sprintf("%.1f", coverage_pct))], row.names = FALSE)
cat(sprintf("municipality %.1f km2; classes present %d; classes together %.1f%% of the municipality\nwritten: %s\n",
            municipality_km2, nrow(tab), tab[, sum(coverage_pct)], out))
