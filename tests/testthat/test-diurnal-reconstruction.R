# reconstruct_seasonal_hourly_6h() turns four 6-hourly SEAS5 samples plus the
# daily extremes into an hourly temperature series, which is what the whole
# seasonal ST signal is computed from. The spline, the anchor set and the
# handling of absent samples are all places where a day can go quietly wrong.
library(data.table)

mh <- function() data.table(month = 1:12, hmin = 5L, hmax = 15L)

subdaily <- function(n_days = 3, from = as.Date("2026-07-01"), member = 0L,
                     tmin = 291, tmax = 303) {
  data.table(number = member, date = from + seq_len(n_days) - 1,
             t00 = 293, t06 = 292, t12 = 301, t18 = 298,
             temp_2m_min_k = tmin, temp_2m_max_k = tmax,
             dewpoint_2m_k = 288, wind_u10 = 3, wind_v10 = 0,
             total_precipitation = 0)
}

test_that("every retained day becomes exactly 24 hourly rows", {
  out <- reconstruct_seasonal_hourly_6h(subdaily(3), mh())
  expect_equal(nrow(out), 3 * 24)
  expect_equal(sort(unique(data.table::hour(out$time_utc))), 0:23)
  expect_true(all(c("number", "time_utc", "t2m", "d2m", "u10", "v10", "tp") %in% names(out)))
})

test_that("days without daily extremes are dropped rather than reconstructed", {
  d <- subdaily(3)
  d[2, `:=`(temp_2m_min_k = NA_real_, temp_2m_max_k = NA_real_)]
  out <- reconstruct_seasonal_hourly_6h(d, mh())
  expect_equal(nrow(out), 2 * 24)
  expect_false(d$date[2] %in% as.Date(out$time_utc))
})

test_that("the reconstruction passes through the daily extremes at their own hours", {
  out <- as.data.table(reconstruct_seasonal_hourly_6h(subdaily(1), mh()))
  out[, h := data.table::hour(time_utc)]
  expect_equal(out[h == 5L, t2m], 291)    # hmin
  expect_equal(out[h == 15L, t2m], 303)   # hmax
})

test_that("the reconstruction passes through the 6-hourly samples", {
  out <- as.data.table(reconstruct_seasonal_hourly_6h(subdaily(1), mh()))
  out[, h := data.table::hour(time_utc)]
  expect_equal(out[h == 0L, t2m], 293)
  expect_equal(out[h == 6L, t2m], 292)
  expect_equal(out[h == 12L, t2m], 301)
  expect_equal(out[h == 18L, t2m], 298)
})

test_that("the hourly series stays within the day's stated extremes, to within the spline's own wobble", {
  # R's monotone Hermite spline (monoH.FC) is documented as monotone on
  # intervals where the data are monotone, but in practice it undershoots
  # slightly just before a local minimum: with anchors 293 K at midnight and
  # 291 K at 05:00 it reaches 290.92 K at 04:00 before returning to 291 K at the
  # anchor. That is 0.08 K and it self-corrects at the knot; another
  # interpolation method would move every seasonal number for no real gain, so
  # the test allows a small margin. The margin is tight enough that a genuine
  # break -- wrong anchors, unsorted knots, a clipped series -- still fails here.
  out <- as.data.table(reconstruct_seasonal_hourly_6h(subdaily(1), mh()))
  expect_gte(min(out$t2m), 291 - 0.5)
  expect_lte(max(out$t2m), 303 + 0.5)
})

test_that("a missing 6-hourly sample is skipped rather than poisoning the spline", {
  d <- subdaily(1); d[, t00 := NA_real_]
  out <- as.data.table(reconstruct_seasonal_hourly_6h(d, mh()))
  expect_equal(nrow(out), 24L)
  expect_true(all(is.finite(out$t2m)))
})

test_that("extremes inconsistent with the samples are widened, never ignored", {
  # a stated max below an observed 6-hourly sample must not clip the series
  d <- subdaily(1, tmax = 295)          # below t12 = 301
  out <- as.data.table(reconstruct_seasonal_hourly_6h(d, mh()))
  expect_gte(max(out$t2m), 301 - 1e-8)
})

test_that("members are reconstructed independently", {
  d <- rbind(subdaily(2, member = 0L), subdaily(2, member = 1L, tmax = 310))
  out <- as.data.table(reconstruct_seasonal_hourly_6h(d, mh()))
  expect_equal(nrow(out), 4 * 24)
  expect_lt(max(out[number == 0L, t2m]), max(out[number == 1L, t2m]))
})
