#!/usr/bin/env Rscript
# Build the open-data release of the BG-trap collections (Frictionless Data
# Package) from the raw ASPB workbooks, and check it against the raw reader.
#
#   Rscript scripts/make_bg_open_data.R [version]
#
# Reads data/raw/bg_trap_data (not public) with the tested reader, attaches the
# 400 m hexagon id (car_grid) and, when the store has bg_wrangled, the
# neighbourhood / land cover / private-green distance of each trap, drops all
# coordinates, and writes data/open/bg_trap_collections_v<version>/ with
# bg_collections.csv, datapackage.json (schema + provenance with raw-file
# sha256) and README.md. Run it on the machine whose store holds the final
# bg_wrangled so the derived columns are complete.
suppressMessages({ library(targets); library(data.table); library(sf) })
invisible(lapply(list.files("R", "[.]R$", full.names = TRUE), source))
version <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "0.9.0"

raw <- make_bg_raw_combined("data/raw/bg_trap_data")
cg  <- tar_read(car_grid)
w   <- tryCatch(tar_read(bg_wrangled), error = function(e) NULL)
open <- make_bg_open_collections(raw, car_grid = cg, bg_wrangled = w)
chk <- check_bg_open_against_raw(open, raw)
print(chk$by_year)
if (!chk$ok) stop("open table does not reproduce the raw reader: ", paste(chk$mismatches, collapse = "; "))
cat(sprintf("%d collections, %d traps; derived columns filled: grid %.0f%%, neighbourhood %.0f%%, land cover %.0f%%, green distance %.0f%%\n",
            nrow(open), uniqueN(open$trap_id), 100 * mean(!is.na(open$grid_id_400m)), 100 * mean(!is.na(open$neighbourhood)),
            100 * mean(!is.na(open$landcover_ua_code)), 100 * mean(!is.na(open$dist_private_green_m))))
dir <- sprintf("data/open/bg_trap_collections_v%s", version)
write_bg_open_data_package(open, dir, raw_dir = "data/raw/bg_trap_data", version = version)
back <- read_bg_open_collections(dir)
stopifnot(check_bg_open_against_raw(back, raw)$ok)
cat("wrote", dir, "\n")
