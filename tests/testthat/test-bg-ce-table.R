# Two helpers behind numbers of the article, each with conventions that can be
# broken without any error: .bg_aligned_draw_ids(), which pairs the posterior
# draws of the BG trap model with those of the Mosquito Alert model, and
# make_bg_model_ce_table(), the expected catch at given Mosquito Alert
# probabilities. The tests read the fitted BG trap model (target
# `BG_MODEL_MAIN`) from the pipeline's store and are skipped where the store
# does not hold it.
library(data.table)

test_that("aligned draw ids are unique, in range, and deterministic", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  n_total <- brms::ndraws(m)

  ids <- .bg_aligned_draw_ids(m, 100)
  expect_lte(length(ids), 100)
  expect_false(any(duplicated(ids)))
  expect_true(all(ids >= 1 & ids <= n_total))
  expect_identical(ids, .bg_aligned_draw_ids(m, 100))     # no RNG involved

  expect_identical(.bg_aligned_draw_ids(m, n_total), seq_len(n_total))
  expect_identical(.bg_aligned_draw_ids(m, n_total * 10), seq_len(n_total))
})

test_that("the conditional-effect table records its conventions and is monotone", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  sc <- attr(m, "bg_ma_model_scalers", exact = TRUE)
  tab <- make_bg_model_ce_table(m, ma_probs = c(0.25, 0.65))

  expect_equal(nrow(tab), 2L)
  # the reference effort is the training mean (trapping_effort_z = 0), not the median
  expect_equal(unique(tab$effort_ref_days), as.numeric(sc$trapping_effort$mean))
  expect_equal(tab$eta_logit, stats::qlogis(c(0.25, 0.65)))
  # a higher local Mosquito Alert probability gives a higher expected catch
  expect_gt(tab$median[2], tab$median[1])
  # the interval brackets the median and is a 90% interval by default
  expect_true(all(tab$lower < tab$median & tab$median < tab$upper))
  expect_equal(unique(tab$level), "90%")
})

test_that("the conditional-effect interval is not dominated by simulation noise", {
  # The table holds the measurement-error covariate at the given value
  # (bg_epred_latent_eta()). If brms instead re-samples it around that value,
  # the 90% band becomes several times wider and hardly reproducible between
  # seeds. A band wider than the median means the covariate is being re-sampled.
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  tab <- make_bg_model_ce_table(m, ma_probs = 0.65)
  expect_lt((tab$upper - tab$lower) / tab$median, 1.0)
})
