# The BG workbooks hold one row per species caught in a collection. A collection
# that caught no Ae. albopictus appears as rows of other species only, or as a
# single row with no species. .collapse_bg_collections() therefore aggregates to
# the collection before it takes the Ae. albopictus females, so that these
# collections stay in the data as zeros. Selecting the Ae. albopictus rows first
# would delete every zero catch (497 of the 1702 collections in the 2020-2025
# workbooks) and leave the count model a zero-truncated sample.
#
# The tests also hold that the quality gate (comments_classification > 1) is
# applied once per collection. They run on a small synthetic sheet and need no
# data.
library(data.table)

raw_rows <- function() data.table(
  trap_name = c("T1", "T1", "T1",   "T2",        "T3", "T3",      "T4",  "T5"),
  end_date  = as.Date(c("2025-07-01", "2025-07-01", "2025-07-01",
                        "2025-07-01", "2025-07-08", "2025-07-08",
                        "2025-07-08", "2025-07-08")),
  date      = as.Date(c("2025-07-01", "2025-07-01", "2025-07-01",
                        "2025-07-01", "2025-07-08", "2025-07-08",
                        "2025-07-08", "2025-07-08")),
  species   = c("Aedes albopictus", "Culex pipiens", "Culiseta longiareolata",
                NA_character_,                       # empty trap: species-NA row
                "Aedes albopictus", "Aedes albopictus",
                "Culex pipiens",                     # caught only Culex
                "Aedes albopictus"),
  females   = c(5, 2, 1, NA, 3, 4, 9, 7),
  trapping_effort = c(8, 8, 8, 8, 7, 7, 7, 7),
  latitude  = c(41.4, 41.4, 41.4, 41.5, 41.6, 41.6, 41.7, 41.8),
  longitude = c(2.1, 2.1, 2.1, 2.2, 2.3, 2.3, 2.4, 2.5),
  trap_status = c("Good", "Good", "Good", "Good", "Good", "Good", "Good", "Good"),
  comments_classification = c(4, 4, 4, 4, 4, 4, 4, 1)  # T5 fails the quality gate
)

test_that("a collection that caught no albopictus survives as a zero", {
  out <- .collapse_bg_collections(raw_rows())
  expect_true("T2" %in% out$trap_name)          # species-NA empty trap
  expect_true("T4" %in% out$trap_name)          # caught only Culex
  expect_equal(out[trap_name == "T2", females], 0)
  expect_equal(out[trap_name == "T4", females], 0)
})

test_that("albopictus females are summed within a collection and other species ignored", {
  out <- .collapse_bg_collections(raw_rows())
  expect_equal(out[trap_name == "T1", females], 5)   # not 5 + 2 + 1
  expect_equal(out[trap_name == "T3", females], 7)   # 3 + 4 across two rows
})

test_that("one row per collection, and collection-level fields are preserved", {
  out <- .collapse_bg_collections(raw_rows())
  expect_equal(nrow(out), uniqueN(raw_rows()[comments_classification > 1],
                                  by = c("trap_name", "end_date")))
  expect_false(any(duplicated(out[, .(trap_name, date)])))
  expect_equal(out[trap_name == "T1", trapping_effort], 8)
  expect_equal(out[trap_name == "T3", trapping_effort], 7)
})

test_that("the quality gate is applied per collection, not per species row", {
  out <- .collapse_bg_collections(raw_rows())
  expect_false("T5" %in% out$trap_name)          # comments_classification == 1 is excluded
  # and excluding it must not take a zero-catch collection with it
  expect_equal(nrow(out[females == 0]), 2L)
})

test_that("an all-NA column keeps its type instead of collapsing to logical", {
  r <- raw_rows(); r[, latitude := NA_real_]
  out <- .collapse_bg_collections(r)
  expect_type(out$latitude, "double")
})

test_that("a collection whose only albopictus row has NA females counts as zero", {
  r <- raw_rows()[trap_name == "T1"][1]
  r[, females := NA_real_]
  out <- .collapse_bg_collections(r)
  expect_equal(out$females, 0)
})
