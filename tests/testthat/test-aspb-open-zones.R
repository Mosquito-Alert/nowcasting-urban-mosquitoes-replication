# The open-data release of the risk zones of the Barcelona Public Health Agency (R/aspb_open_data_functions.R).
# The agency's condition is that only the risk-zone information is published. These tests hold the release to
# that: the year, a running number and the polygon for every zone of the yearly layers the agency delivered
# (the "deliveries"), and no name, code or type anywhere in the package. They run on a synthetic layer and
# need no data.
library(sf)

.synthetic_aspb_layer <- function() {
  sq <- function(x, y, s = 100) sf::st_multipolygon(list(list(rbind(c(x, y), c(x + s, y), c(x + s, y + s), c(x, y + s), c(x, y)))))
  # a 2026 zone (4th) has the outline of a 2025 zone (2nd): the same place can be a risk zone in several years
  g <- sf::st_sfc(sq(430000, 4581000), sq(431000, 4582000), sq(430000, 4581000), sq(431000, 4582000), sq(433000, 4584000),
                  sq(429000, 4580000), crs = 25831)
  sf::st_sf(year = c(2025L, 2025L, 2026L, 2026L, 2026L, 2026L), zid = c(1L, 2L, 1L, 2L, 3L, 4L),
            name = c("c. Example, 18", "Parc A", "Parc A", "Jardins B", "Hospital C", "pl. D"),
            code = c(NA, NA, "z01_TYPEA", "z02_TYPEC", "z03_TYPEB", "z04_TYPEA"),
            type = c(NA, NA, "TYPEA", "TYPEC", "TYPEB", "TYPEA"), source_file = c("a.shp", "a.shp", "b.shp", "b.shp", "b.shp", "b.shp"),
            geometry = g)
}

test_that("the release keeps every zone and nothing but year, a running number and the polygon", {
  z <- .synthetic_aspb_layer(); open <- make_aspb_open_zones(z)
  expect_identical(setdiff(names(open), attr(open, "sf_column")), c("year", "zone_id"))
  expect_identical(open$year, z$year)
  expect_identical(open$zone_id, c(1L, 2L, 1L, 2L, 3L, 4L))
  expect_true(all(as.logical(sf::st_equals_exact(sf::st_geometry(open), sf::st_geometry(z), par = 0, sparse = FALSE)[cbind(1:6, 1:6)])))
  chk <- check_aspb_open_zones(open, z); expect_true(chk); expect_identical(attr(chk, "max_shift_m"), 0)
  shuffled <- z[c(6, 2, 4, 1, 5, 3), ]                                           # the order of the input does not matter
  expect_identical(make_aspb_open_zones(shuffled)$zone_id, open$zone_id); expect_true(check_aspb_open_zones(make_aspb_open_zones(shuffled), z))
  cw <- aspb_open_zones_crosswalk(z)
  expect_identical(cw$zone_id, open$zone_id); expect_identical(cw$zid, z$zid); expect_identical(cw$name, z$name)
})

test_that("the check refuses an extra attribute, a missing zone and a moved or swapped outline", {
  z <- .synthetic_aspb_layer(); open <- make_aspb_open_zones(z)
  named <- open; named$name <- "x"
  expect_error(check_aspb_open_zones(named, z), "year` and `zone_id` only")
  expect_error(check_aspb_open_zones(open[-1, ], z), "zones in the deliveries")
  swapped <- open; g <- sf::st_geometry(swapped); g[[5]] <- sf::st_geometry(z)[[6]]; sf::st_geometry(swapped) <- g
  expect_error(check_aspb_open_zones(swapped, z), "geometries differ")
  moved <- open; g <- sf::st_geometry(moved); g[[1]] <- g[[1]] + c(5, 0); sf::st_geometry(moved) <- g
  expect_error(check_aspb_open_zones(moved, z), "geometries differ")
  expect_true(check_aspb_open_zones(moved, z, tol = 6))
})

test_that("the package holds three files, and the GeoPackage reads back as the release", {
  z <- .synthetic_aspb_layer(); open <- make_aspb_open_zones(z)
  dir <- file.path(tempfile("aspb_open_")); on.exit(unlink(dir, recursive = TRUE))
  write_aspb_open_zones_package(open, dir, version = "0.0.1")
  expect_setequal(list.files(dir), c("aspb_risk_zones_2025_2026.gpkg", "datapackage.json", "README.md"))
  gp <- sf::st_read(file.path(dir, "aspb_risk_zones_2025_2026.gpkg"), quiet = TRUE)
  expect_identical(setdiff(names(gp), attr(gp, "sf_column")), c("year", "zone_id"))
  expect_identical(sf::st_crs(gp)$epsg, 25831L)
  chk <- check_aspb_open_zones(gp, z); expect_true(chk); expect_identical(attr(chk, "max_shift_m"), 0)
  expect_true(check_aspb_open_zones(sf::st_transform(gp, 3035), z))            # a copy in another CRS can be checked too
  txt <- paste(c(readLines(file.path(dir, "README.md")), readLines(file.path(dir, "datapackage.json"))), collapse = "\n")
  private <- c("Parc A", "Jardins B", "Hospital C", "c. Example", "ZR01", "ZR05", "TYPEA", "TYPEB", "TYPEC")
  for (leak in private) expect_false(grepl(leak, txt, fixed = TRUE), info = leak)
  bin <- readBin(file.path(dir, "aspb_risk_zones_2025_2026.gpkg"), "raw", n = 1e7)   # nor anywhere inside the GeoPackage itself
  for (leak in private) expect_identical(length(grepRaw(leak, bin, fixed = TRUE)), 0L, info = leak)
  pkg <- jsonlite::read_json(file.path(dir, "datapackage.json"))
  expect_identical(pkg$version, "0.0.1"); expect_identical(length(pkg$resources), 1L); expect_identical(pkg$resources[[1]]$features, 6L)
  expect_identical(pkg$resources[[1]]$hash, paste0("sha256:", digest::digest(file.path(dir, "aspb_risk_zones_2025_2026.gpkg"), algo = "sha256", file = TRUE)))
  expect_error(write_aspb_open_zones_package(z, dir), "year` and `zone_id` only")
})
