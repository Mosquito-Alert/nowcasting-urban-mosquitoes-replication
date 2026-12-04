#!/usr/bin/env Rscript
# Open-data release of the ASPB risk zones: the comparison layer of the article, cleaned for publication.
#
#   Rscript scripts/make_aspb_open_zones.R [version]
#
# The agency allows the layer to be published provided only the risk-zone information is left.
# Reads every delivery in data/aspb_risk_zones/ (not public) with the pipeline's own reader, keeps every zone
# (the features the article analyses), drops every attribute except the year, numbers the zones within each
# year, checks that nothing else is in the layer, and writes
# data/open/aspb_risk_zones_v<version>/ with a GeoPackage (EPSG:25831), datapackage.json and README.md.
# Needs no pipeline store. The crosswalk from the released numbers to the agency's names and codes goes to
# data/proc/ and is not part of the release.
suppressMessages({ library(sf); library(data.table) })
invisible(lapply(list.files("R", "[.]R$", full.names = TRUE), source))
version <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "1.0.0"

raw_dir <- "data/aspb_risk_zones"
raw <- list.files(raw_dir, pattern = "^zones_risc_.*[.](shp|shx|dbf|prj|cpg)$", full.names = TRUE)
all_zones <- load_aspb_zones(raw)
open <- make_aspb_open_zones(all_zones)
check_aspb_open_zones(open, all_zones)

dir <- sprintf("data/open/aspb_risk_zones_v%s", version)
write_aspb_open_zones_package(open, dir, version = version, raw_files = raw)

# Read the file back and check it as written; then look for any name or code of the deliveries inside the package.
gpkg <- list.files(dir, pattern = "[.]gpkg$", full.names = TRUE)
back <- sf::st_read(gpkg, quiet = TRUE)
chk <- check_aspb_open_zones(back, all_zones)
cat(sprintf("%s: %d features, attributes %s, CRS %s, largest difference from the deliveries %.3g m\n", basename(gpkg), nrow(back),
            paste(setdiff(names(back), attr(back, "sf_column")), collapse = " + "), sf::st_crs(back)$input, attr(chk, "max_shift_m")))
private <- unique(stats::na.omit(c(all_zones$name, all_zones$code, all_zones$type)))
private <- private[nchar(private) >= 6 | private %in% unique(stats::na.omit(all_zones$type))]
for (f in list.files(dir, full.names = TRUE)) {
  bin <- readBin(f, "raw", n = file.size(f))
  hit <- private[vapply(private, function(s) length(grepRaw(enc2utf8(s), bin, fixed = TRUE)) > 0, logical(1))]
  if (length(hit)) stop("a name or code of the deliveries is inside ", basename(f), " (", length(hit), " found)")
}
cat(sprintf("no name, code or type of the deliveries (%d strings searched) is inside any of the %d package files\n", length(private), length(list.files(dir))))
dir.create("data/proc", recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(aspb_open_zones_crosswalk(all_zones), "data/proc/aspb_open_zones_crosswalk_PRIVATE.csv")
cat(sprintf("wrote %s: %d risk zones (all %d features of the deliveries); zones per year: %s\n", dir, nrow(open),
            nrow(all_zones), paste(names(table(open$year)), table(open$year), sep = "=", collapse = ", ")))
