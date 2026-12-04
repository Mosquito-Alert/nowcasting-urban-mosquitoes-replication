# The model of sampling effort (target `asdm_main`) decides where pseudoabsences
# fall, and the placement of pseudoabsences is the only route by which reporting
# effort enters the Mosquito Alert model. The effort model is trained on
# SE_expected summed over the year in each sampling cell. Feeding it SE_expected
# on another scale raises no error: the effort term simply stops responding, and
# pseudoabsences are then placed by the socio-economic terms alone.
#
# These tests compare the scale of the effort handed to the model when it
# predicts with the scale of its training data. They read the targets
# `asdm_main` and `trs_daily` from the pipeline's store and are skipped where
# the store does not hold them.
library(data.table)

test_that("the pseudoabsence prediction frame uses the ASDM's training scale", {
  skip_without_store("asdm_main", "trs_daily")
  a <- tar_read_store("asdm_main")
  trs <- as.data.table(tar_read_store("trs_daily"))
  trs[, year := lubridate::year(as.Date(date))]

  train <- as.numeric(a$data$SE_expected)
  train_med <- stats::median(train[is.finite(train) & train > 0], na.rm = TRUE)

  # what make_mosquito_alert_data_from_zenodo_bcn() builds: the annual sum for
  # each sampling cell and year
  pred_sum <- trs[, .(SE_expected = sum(SE_expected, na.rm = TRUE)), by = .(TigacellID, year)]
  med_sum <- stats::median(pred_sum$SE_expected[pred_sum$SE_expected > 0], na.rm = TRUE)

  expect_lt(med_sum / train_med, 10)
  expect_gt(med_sum / train_med, 0.1)
})

test_that("an annual-mean aggregation of the effort would be detectably off the training scale", {
  # The annual mean of the daily values, in place of their sum, lies below a
  # tenth of the training scale: the bound at which
  # make_mosquito_alert_data_from_zenodo_bcn() warns of a mismatch. The
  # comparison of the first test therefore tells the two apart.
  skip_without_store("asdm_main", "trs_daily")
  a <- tar_read_store("asdm_main")
  trs <- as.data.table(tar_read_store("trs_daily"))
  trs[, year := lubridate::year(as.Date(date))]

  train <- as.numeric(a$data$SE_expected)
  train_med <- stats::median(train[is.finite(train) & train > 0], na.rm = TRUE)
  pred_mean <- trs[, .(SE_expected = mean(SE_expected, na.rm = TRUE)), by = .(TigacellID, year)]
  med_mean <- stats::median(pred_mean$SE_expected[pred_mean$SE_expected > 0], na.rm = TRUE)

  expect_lt(med_mean / train_med, 0.1)   # the ratio is about 0.013
})

test_that("effort actually moves the ASDM prediction on the training scale", {
  skip_without_store("asdm_main", "trs_daily")
  a <- tar_read_store("asdm_main")
  trs <- as.data.table(tar_read_store("trs_daily"))
  trs[, year := lubridate::year(as.Date(date))]
  b <- brms::fixef(a)["SE_expected", "Estimate"]

  pred_sum <- trs[, .(SE_expected = sum(SE_expected, na.rm = TRUE)), by = .(TigacellID, year)]
  spread <- b * diff(stats::quantile(pred_sum$SE_expected, c(0.1, 0.9), na.rm = TRUE))
  # between the 10th and 90th percentiles of effort, the effort term must move
  # the prediction by more than 0.5 on the logit scale
  expect_gt(abs(as.numeric(spread)), 0.5)
})
