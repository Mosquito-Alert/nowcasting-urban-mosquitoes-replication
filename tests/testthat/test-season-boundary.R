# season_start_end_curve() produces the season start and end dates the article
# quotes (among them the target `seasonal_boundary_dates_table`).
# The logic is a chain of choices -- centred smoothing, a threshold placed 10% of
# the way from the off-season floor to the peak, the longest run above it, and
# merging of dips shorter than gap_days -- each of which can move a date.
library(data.table)

season_curve <- function(peak_from = 120, peak_to = 260, year = 2023,
                         low = 0.01, high = 0.30, dip = NULL) {
  d <- data.table(date = as.Date(sprintf("%d-01-01", year)) + 0:364)
  d[, yd := seq_len(.N)]
  d[, prob := low]
  d[yd >= peak_from & yd <= peak_to, prob := high]
  if (!is.null(dip)) d[yd >= dip[1] & yd <= dip[2], prob := low]
  d[]
}

test_that("a clean single season recovers its start and end", {
  d <- season_curve(peak_from = 120, peak_to = 260)
  r <- season_start_end_curve(d, smooth_days = 1L)   # no smoothing: exact edges
  expect_equal(as.integer(format(r$start, "%j")), 120)
  expect_equal(as.integer(format(r$end, "%j")), 260)
  expect_gt(r$peak, r$floor)
})

test_that("a dip shorter than gap_days is merged into one season", {
  d <- season_curve(peak_from = 120, peak_to = 260, dip = c(180, 189))  # 10 days
  r <- season_start_end_curve(d, smooth_days = 1L, gap_days = 14L)
  expect_equal(as.integer(format(r$start, "%j")), 120)
  expect_equal(as.integer(format(r$end, "%j")), 260)
})

test_that("a dip longer than gap_days splits the season and the longest part wins", {
  # 120-179 is 60 days, 220-260 is 41 days, dip of 40 days between them
  d <- season_curve(peak_from = 120, peak_to = 260, dip = c(180, 219))
  r <- season_start_end_curve(d, smooth_days = 1L, gap_days = 14L)
  expect_equal(as.integer(format(r$start, "%j")), 120)
  expect_equal(as.integer(format(r$end, "%j")), 179)
})

test_that("the threshold sits 10% of the way from floor to peak by default", {
  d <- season_curve(low = 0, high = 1)
  r <- season_start_end_curve(d, smooth_days = 1L)
  expect_equal(r$threshold_used, r$floor + 0.10 * (r$peak - r$floor))
})

test_that("an absolute threshold overrides the amplitude rule", {
  d <- season_curve(low = 0.01, high = 0.30)
  r <- season_start_end_curve(d, smooth_days = 1L, abs_threshold = 0.99)
  expect_equal(r$threshold_used, 0.99)
  expect_true(is.na(r$start))          # nothing reaches it
  expect_true(is.na(r$end))
})

test_that("a flat curve yields the whole span, not NA (documents the edge case)", {
  d <- season_curve(low = 0.05, high = 0.05)
  r <- season_start_end_curve(d, smooth_days = 1L)
  # floor == peak so the threshold equals both and every day qualifies
  expect_equal(r$start, min(d$date))
  expect_equal(r$end, max(d$date))
})

test_that("smoothing leaves the edges unsmoothed, which can move the boundary", {
  # frollmean(align='center') is NA at both ends and those days fall back to the
  # raw value, so the first and last smooth_days/2 days are on a different
  # footing from the interior. The test pins the behaviour so a change is visible.
  d <- season_curve(peak_from = 120, peak_to = 260)
  r1 <- season_start_end_curve(d, smooth_days = 1L)
  r28 <- season_start_end_curve(d, smooth_days = 28L)
  expect_true(r28$start <= r1$start)   # centred mean pulls the onset earlier
  expect_true(r28$end >= r1$end)
})
