# The risk zones of the Barcelona Public Health Agency arrive as layers
# ("deliveries") with different schemas: a multi-year layer with `year` and
# `name`, and single-year layers with `id`, `codi` and `nom` and the year only
# in the file name. load_aspb_zones() is the one place that knows these schemas.
# These tests hold what it returns, and the two rules of the statistic that
# compares the zones with the model's count surface (make_aspb_zone_overlap()):
# a zone counts as in a quartile band if any of its lattice points is, or if its
# median point is. They write synthetic layers and need no data.
library(data.table)

sq <- function(x0, y0, w = 100) sf::st_polygon(list(rbind(c(x0, y0), c(x0 + w, y0), c(x0 + w, y0 + w), c(x0, y0 + w), c(x0, y0))))

write_deliveries <- function(dir, dup_year = FALSE) {
  multi <- sf::st_sf(year = c("2019", "2019", "2020"), name = c("a", "b", "c"),
                     geometry = sf::st_sfc(sq(0, 0), sq(500, 0), sq(0, 500), crs = 25831))
  single <- sf::st_sf(id = 1:3, codi = c("z01_AAA", "z02_BBB", "z03_CCC"),
                      nom = c("x", "y", "z"),
                      geometry = sf::st_sfc(sq(1000, 0), sq(1000, 500), sq(1500, 0), crs = 25831))
  sf::st_write(multi, file.path(dir, "zones_risc_2019_2020.shp"), quiet = TRUE)
  sf::st_write(single, file.path(dir, if (dup_year) "zones_risc_2020.shp" else "zones_risc_2026.shp"), quiet = TRUE)
  dir
}

test_that("deliveries with different schemas load into one layer", {
  d <- file.path(tempfile("zones")); dir.create(d); write_deliveries(d)
  z <- load_aspb_zones(d)
  expect_s3_class(z, "sf")
  expect_equal(names(sf::st_drop_geometry(z)), c("year", "zid", "name", "code", "type", "source_file"))
  expect_type(z$year, "integer")
  expect_equal(as.vector(table(z$year)), c(2L, 1L, 3L))
  expect_equal(z$zid[z$year == 2026], 1:3)
  expect_equal(z$type[z$year == 2026], c("AAA", "BBB", "CCC"))
  expect_true(all(is.na(z$type[z$year < 2026])))
  # a vector of paths including sidecar files (what the target `aspb_zones_files` passes) works too
  z2 <- load_aspb_zones(list.files(d, full.names = TRUE))
  expect_equal(nrow(z2), nrow(z))
  # the zones analysed: every feature by default; a typed layer can be restricted, untyped years stay whole
  expect_equal(nrow(aspb_risk_zones_only(z)), 6L)
  r <- aspb_risk_zones_only(z, zone_types = c("AAA", "BBB"))
  expect_equal(nrow(r), 5L)
  expect_false("CCC" %in% r$type)
  expect_equal(sum(r$year < 2026), 3L)
})

test_that("a year delivered twice is refused", {
  d <- file.path(tempfile("zonesdup")); dir.create(d); write_deliveries(d, dup_year = TRUE)
  expect_error(load_aspb_zones(d), "more than one delivery")
})

test_that("the overlap statistic separates the any-point and median rules", {
  # 20 m lattice over 0..2000 m (EPSG:3035 units are metres; the toy zones are
  # built directly in 3035 so no reprojection moves them). Value rises with x, so
  # quartile 4 is x >= 1500, quartile 3 is 1000 <= x < 1500.
  g <- CJ(crs3035_x = seq(10, 1990, by = 20), crs3035_y = seq(10, 1990, by = 20))
  bg <- rbind(cbind(year = 2019L, g), cbind(year = 2020L, g))[, bg_count_day_mean := crs3035_x]
  zones <- sf::st_sf(year = c(2020L, 2020L, 2020L), zid = 1:3, name = NA_character_, code = NA_character_,
                     type = NA_character_, source_file = "toy",
                     geometry = sf::st_sfc(sq(1600, 100, 200),   # wholly in the top quartile
                                           sq(1400, 600, 200),   # straddles Q3/Q4: any-point hits Q4, median does not
                                           sq(100, 100, 200),    # bottom quartile
                                           crs = 3035))
  ov <- make_aspb_zone_overlap(bg, zones, pairing = "preceding")
  expect_equal(nrow(ov), 3L)
  expect_equal(ov$estimate_year, rep(2019L, 3))
  expect_equal(ov$any_top1q, c(TRUE, TRUE, FALSE))
  expect_equal(ov$med_top1q, c(TRUE, FALSE, FALSE))
  expect_equal(ov$any_top2q, c(TRUE, TRUE, FALSE))
  s <- attr(ov, "summary"); expect_equal(s[zone_year == "all", zones], 3)
  expect_equal(round(s[zone_year == "all", any_top1q], 3), 0.667)
  # same-year pairing needs estimates for the zone year itself
  ov_same <- make_aspb_zone_overlap(bg, zones, pairing = "same")
  expect_equal(ov_same$estimate_year, rep(2020L, 3))
  # the placement null is seeded and returns the three summary rows
  n1 <- attr(make_aspb_zone_overlap(bg, zones, null_reps = 3L, null_shift_m = 300, seed = 7L), "null")
  n2 <- attr(make_aspb_zone_overlap(bg, zones, null_reps = 3L, null_shift_m = 300, seed = 7L), "null")
  expect_equal(n1, n2); expect_equal(n1$stat, c("mean", "q05", "q95"))
  # the citywide null is summarised per replicate: each share is a mean over the zones of
  # one replicate, so the 5% and 95% quantiles bracket the mean and are not the 0 and 1
  # that single draws taken as replicates would give
  n3 <- attr(make_aspb_zone_overlap(bg, zones, null_reps = 4L, seed = 3L), "null")
  expect_true(all(n3[stat == "q05", any_top2q] <= n3[stat == "mean", any_top2q],
                  n3[stat == "mean", any_top2q] <= n3[stat == "q95", any_top2q]))
  expect_false(isTRUE(all.equal(c(n3[stat == "q05", any_top2q], n3[stat == "q95", any_top2q]), c(0, 1))))
})
