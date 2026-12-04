# auc_rank() computes every AUC in the article: those of the leave-future-out
# cross-validation of the Mosquito Alert model, and the skill of the presence
# forecasts by issue month and by lead time (the sweep of
# scripts/run_seasonal_eval_sweep.R). It is a Mann-Whitney statistic computed
# from ranks without a package, so these tests cover the inputs on which such a
# function can go wrong: ties, a constant predictor, a single class and
# missing values.

test_that("perfect separation is 1 and reversed separation is 0", {
  y <- c(0L, 0L, 1L, 1L)
  expect_equal(auc_rank(y, c(0.1, 0.2, 0.8, 0.9)), 1)
  expect_equal(auc_rank(y, c(0.9, 0.8, 0.2, 0.1)), 0)
})

test_that("a constant predictor scores exactly 0.5", {
  y <- c(0L, 1L, 0L, 1L, 1L)
  expect_equal(auc_rank(y, rep(0.4, 5)), 0.5)
})

test_that("ties get half credit rather than being broken arbitrarily", {
  # one tied pair between a positive and a negative, everything else separated
  y <- c(0L, 0L, 1L, 1L)
  p <- c(0.1, 0.5, 0.5, 0.9)
  # pairs: (0.1,0.5) win, (0.1,0.9) win, (0.5,0.5) tie = 0.5, (0.5,0.9) win
  expect_equal(auc_rank(y, p), (1 + 1 + 0.5 + 1) / 4)
})

test_that("a single class returns NA rather than a number", {
  expect_true(is.na(auc_rank(c(1L, 1L, 1L), c(0.2, 0.5, 0.9))))
  expect_true(is.na(auc_rank(c(0L, 0L), c(0.2, 0.5))))
})

test_that("NA observations and NA predictions are dropped pairwise", {
  y <- c(0L, 1L, NA, 1L, 0L)
  p <- c(0.1, 0.9, 0.5, NA, 0.2)
  expect_equal(auc_rank(y, p), auc_rank(c(0L, 1L, 0L), c(0.1, 0.9, 0.2)))
})

test_that("the score is invariant to any monotone rescaling of the predictor", {
  set.seed(3)
  y <- rbinom(60, 1, 0.4); p <- runif(60)
  expect_equal(auc_rank(y, p), auc_rank(y, qlogis(p)))
  expect_equal(auc_rank(y, p), auc_rank(y, p * 1000 + 7))
})
