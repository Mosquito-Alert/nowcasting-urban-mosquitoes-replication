# score_bernoulli_epred_elpd() and log_mean_exp() produce the ELPD column of the
# leave-future-out table and the ELPD gains quoted against the
# prevalence baseline. Both are hand-rolled, so the risks are the log-sum-exp
# stability and the clamping of extreme probabilities.

test_that("log_mean_exp equals log(mean(exp(x))) without overflowing", {
  x <- c(-3, -1, 0.5)
  expect_equal(log_mean_exp(x), log(mean(exp(x))))
  big <- c(800, 801, 802)                       # exp() would be Inf
  expect_true(is.finite(log_mean_exp(big)))
  expect_equal(log_mean_exp(big) - 800, log(mean(exp(big - 800))))
})

test_that("a single draw scores the log density of that draw", {
  ep <- matrix(0.25, nrow = 1, ncol = 2)
  expect_equal(score_bernoulli_epred_elpd(ep, c(1L, 0L)),
               c(log(0.25), log(0.75)))
})

test_that("draws are averaged on the probability scale, not the log scale", {
  # the distinction matters: log of the mean, not the mean of the logs
  ep <- matrix(c(0.2, 0.8), ncol = 1)
  got <- score_bernoulli_epred_elpd(ep, 1L)
  expect_equal(got, log(mean(c(0.2, 0.8))))
  expect_false(isTRUE(all.equal(got, mean(log(c(0.2, 0.8))))))
})

test_that("a confident correct prediction scores near zero and a confident wrong one scores very negative", {
  ep <- matrix(0.999, nrow = 4, ncol = 1)
  expect_gt(score_bernoulli_epred_elpd(ep, 1L), -0.01)
  expect_lt(score_bernoulli_epred_elpd(ep, 0L), -6)
})

test_that("probabilities of exactly 0 and 1 are clamped instead of giving -Inf", {
  expect_true(is.finite(score_bernoulli_epred_elpd(matrix(0, 3, 1), 1L)))
  expect_true(is.finite(score_bernoulli_epred_elpd(matrix(1, 3, 1), 0L)))
})

test_that("one score is returned per observation", {
  ep <- matrix(runif(5 * 7), nrow = 5, ncol = 7)
  expect_length(score_bernoulli_epred_elpd(ep, rep(c(0L, 1L), length.out = 7)), 7)
})

test_that("malformed inputs fail loudly", {
  expect_error(score_bernoulli_epred_elpd(c(0.3, 0.4), c(1L, 0L)))          # not a matrix
  expect_error(score_bernoulli_epred_elpd(matrix(0.5, 2, 3), c(1L, 0L)))    # length mismatch
  expect_error(score_bernoulli_epred_elpd(matrix(0.5, 2, 2), c(1L, 2L)))    # y not 0/1
})
