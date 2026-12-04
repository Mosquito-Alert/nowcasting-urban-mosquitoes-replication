# The open-data release of the BG collections must reproduce the raw reader
# collection for collection, carry no coordinates, and round-trip through the
# Frictionless package on disk. This is the guard for the fragile point the
# reader and the published table share: whatever is published is asserted equal
# to what the tested reader extracts from the field team's workbooks.
library(data.table)

root <- proj_root()
raw_dir <- if (is.na(root)) NA_character_ else file.path(root, "data", "raw", "bg_trap_data")

test_that("open collections reproduce the raw reader and drop every coordinate", {
  skip_if(is.na(raw_dir) || !dir.exists(raw_dir), "raw BG workbooks not present")
  raw  <- make_bg_raw_combined(raw_dir)
  open <- make_bg_open_collections(raw)
  expect_equal(nrow(open), nrow(raw))
  expect_equal(anyDuplicated(open$collection_id), 0L)
  expect_false(any(c("latitude", "longitude", "masked_lon", "masked_lat", "trap_name_lon_lat", "trap_status_text") %in% names(open)))
  expect_true(all(open$females_albopictus >= 0L))
  chk <- check_bg_open_against_raw(open, raw)
  expect_true(chk$ok, info = paste(chk$mismatches, collapse = "; "))
  # zero-catch collections are present
  expect_gt(open[year(end_date) >= 2020, mean(females_albopictus == 0)], 0.15)
})

test_that("the package round-trips through disk with the schema types", {
  skip_if(is.na(raw_dir) || !dir.exists(raw_dir), "raw BG workbooks not present")
  raw  <- make_bg_raw_combined(raw_dir)
  open <- make_bg_open_collections(raw)
  d <- file.path(tempfile("bgopen"), "pkg")
  write_bg_open_data_package(open, d, raw_dir = raw_dir, version = "0.0.0-test")
  expect_true(file.exists(file.path(d, "bg_collections.csv")))
  pkg <- jsonlite::read_json(file.path(d, "datapackage.json"))
  fields <- vapply(pkg$resources[[1]]$schema$fields, function(x) x$name, character(1))
  expect_equal(fields, names(fread(file.path(d, "bg_collections.csv"), nrows = 0)))
  expect_equal(pkg$resources[[1]]$schema$primaryKey, "collection_id")
  expect_equal(length(pkg$provenance$raw_files), length(list.files(raw_dir, pattern = "\\.(xlsx|csv)$")))
  back <- read_bg_open_collections(d)
  expect_equal(names(back), names(open))
  expect_equal(back$collection_id, open$collection_id)
  expect_equal(back$females_albopictus, open$females_albopictus)
  expect_equal(back$trapping_effort_days, open$trapping_effort_days)
  expect_equal(back$end_date, open$end_date)
  expect_true(check_bg_open_against_raw(back, raw)$ok)
})

test_that("a released package under data/open, if present, still matches the raw workbooks", {
  skip_if(is.na(raw_dir) || !dir.exists(raw_dir), "raw BG workbooks not present")
  rel <- Sys.glob(file.path(root, "data", "open", "bg_trap_collections_v*", "datapackage.json"))
  skip_if(!length(rel), "no released package under data/open")
  raw <- make_bg_raw_combined(raw_dir)
  for (p in rel) {
    back <- read_bg_open_collections(dirname(p))
    chk <- check_bg_open_against_raw(back, raw)
    expect_true(chk$ok, info = paste(basename(dirname(p)), paste(chk$mismatches, collapse = "; ")))
  }
})
