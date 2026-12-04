# make_malert_reports_from_api() encodes the paper's definition of a presence
# report: Aedes albopictus (taxon 112), expert-validated or AI with high
# confidence. Everything about the Mosquito Alert half of the article rests on
# it, and every clause is a silent filter.
library(data.table)

api_csv <- function(rows) {
  f <- tempfile(fileext = ".csv")
  data.table::fwrite(rows, f)
  f
}

base_rows <- function() data.table(
  uuid = paste0("u", 1:8),
  user_uuid = c("a", "a", "b", "c", "d", "e", "f", "g"),
  created_at = "2025-07-01 10:00:00",
  lon = 2.17, lat = 41.39,
  result_taxon_id = c(112, 112, 112, 112, 999, 112, 112, 112),
  result_source = c("expert", "ai", "ai", "expert", "expert", "other", "expert", "expert"),
  result_is_high_confidence = c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)
)

test_that("expert reports of taxon 112 are kept regardless of confidence", {
  out <- make_malert_reports_from_api(api_csv(base_rows()))
  expect_true("u1" %in% out$version_uuid)
  expect_true("u4" %in% out$version_uuid)   # expert, low confidence, still kept
})

test_that("AI reports are kept only when flagged high confidence", {
  out <- make_malert_reports_from_api(api_csv(base_rows()))
  expect_true("u2" %in% out$version_uuid)    # ai + high confidence
  expect_false("u3" %in% out$version_uuid)   # ai + low confidence
})

test_that("other taxa and other sources are excluded", {
  out <- make_malert_reports_from_api(api_csv(base_rows()))
  expect_false("u5" %in% out$version_uuid)   # taxon 999
  expect_false("u6" %in% out$version_uuid)   # source 'other'
})

test_that("the certainty category is 2 for expert and 1 for AI", {
  out <- as.data.table(make_malert_reports_from_api(api_csv(base_rows())))
  setnames(out, "movelab_annotation.tiger_certainty_category", "tc")
  expect_equal(out[version_uuid == "u1", tc], 2)
  expect_equal(out[version_uuid == "u2", tc], 1)
})

test_that("high confidence is read from string spellings as well as logicals", {
  r <- base_rows()[1:3]
  r[, result_is_high_confidence := c("True", "true", "False")]
  out <- make_malert_reports_from_api(api_csv(r))
  expect_true(all(c("u1", "u2") %in% out$version_uuid))
  expect_false("u3" %in% out$version_uuid)
})

test_that("rows without coordinates are dropped", {
  r <- base_rows()[1:2]
  r[1, lon := NA_real_]
  out <- make_malert_reports_from_api(api_csv(r))
  expect_false("u1" %in% out$version_uuid)
  expect_true("u2" %in% out$version_uuid)
})

test_that("duplicate uuids collapse to one observation", {
  r <- rbind(base_rows()[1], base_rows()[1])
  out <- make_malert_reports_from_api(api_csv(r))
  expect_equal(nrow(out), 1L)
})

test_that("creation_time is emitted as a UTC ISO-8601 string", {
  out <- make_malert_reports_from_api(api_csv(base_rows()[1]))
  expect_match(out$creation_time, "^\\d{4}-\\d{2}-\\d{2}T\\d{2}:\\d{2}:\\d{2}Z$")
  expect_equal(out$creation_time, "2025-07-01T10:00:00Z")
})

test_that("by default reports are not deduplicated, as in the data the presence model of the article uses", {
  # the target malert_reports_api, behind the Mosquito Alert model, uses
  # dedup_unit = 'none'; malert_reports_api_dedup (one report per participant,
  # cell and day) feeds a robustness refit only. The two must not be confused.
  r <- base_rows()[c(1, 1)]
  r[, uuid := c("x1", "x2")]                 # same user, same cell, same day
  out <- make_malert_reports_from_api(api_csv(r))
  expect_equal(nrow(out), 2L)
})
