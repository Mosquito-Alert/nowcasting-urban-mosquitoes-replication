# The BG trap model takes the Mosquito Alert model's linear predictor (eta) as a
# covariate measured with error, through me(). At prediction brms then draws a
# fresh latent value for every row and every draw. Conditional effects must
# instead be evaluated at the given eta, and prediction surfaces must carry the
# Mosquito Alert model's own posterior draws, which are correlated across points
# and dates, not independent noise. bg_epred_latent_eta() does both. These tests
# hold it to that, and to the limits within which eta is held at prediction
# (the clamp, in the second half of the file).
#
# Every test reads the fitted BG trap model (target `BG_MODEL_MAIN`) from the
# pipeline's store and is skipped where the store is absent.
library(data.table)

test_that("bg_epred_latent_eta pins the covariate instead of re-sampling it", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  sc <- attr(m, "bg_ma_model_scalers", exact = TRUE)
  nd <- as.data.frame(m$data[1:3, , drop = FALSE])
  nd[, c("mean_ma_eta_z", "mean_ma_eta_sd_z")] <- NULL   # removed so that they are recomputed from the values set below
  nd$mean_ma_mean_eta <- c(-3, -2, -1); nd$mean_ma_mean_eta_sd <- 0.5
  ids <- c(5L, 50L, 500L)

  a <- bg_epred_latent_eta(m, nd, draw_ids = ids)
  b <- bg_epred_latent_eta(m, nd, draw_ids = ids)
  # the prediction at the latent value is the same on every call for given draws;
  # one that re-samples the covariate is not
  expect_lt(max(abs(a - b)) / mean(a), 1e-4)
})

test_that("a shift in eta moves the log mean by exactly b * shift", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  sc <- attr(m, "bg_ma_model_scalers", exact = TRUE)
  nd <- as.data.frame(m$data[1:3, , drop = FALSE])
  nd[, c("mean_ma_eta_z", "mean_ma_eta_sd_z")] <- NULL
  nd$mean_ma_mean_eta <- c(-3, -2, -1); nd$mean_ma_mean_eta_sd <- 0.5
  ids <- c(5L, 50L, 500L)
  shift <- 0.25

  p0 <- bg_epred_latent_eta(m, nd, draw_ids = ids)
  nd2 <- nd; nd2$mean_ma_mean_eta <- nd$mean_ma_mean_eta + shift * sc$mean_ma_eta$sd
  p1 <- bg_epred_latent_eta(m, nd2, draw_ids = ids)

  me_var <- grep("^bsp_me", brms::variables(m), value = TRUE)
  b <- as.numeric(as.matrix(m, variable = me_var))[ids]
  # the tolerance follows from BG_LATENT_ETA_SD_Z: the latent value is held within about 1e-6
  # of the given one, not exactly at it
  expect_equal(as.numeric(p1 / p0), rep(exp(b * shift), ncol(p0)), tolerance = 1e-4)
})

test_that("eta_draws propagation matches brute-force draw-by-draw prediction", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  sc <- attr(m, "bg_ma_model_scalers", exact = TRUE)
  nd <- as.data.frame(m$data[1:4, , drop = FALSE])
  nd[, c("mean_ma_eta_z", "mean_ma_eta_sd_z")] <- NULL
  ids <- c(3L, 17L, 101L, 502L)
  set.seed(1)
  eta_ref <- c(-3.1, -2.4, -1.8, -2.9)
  eta_draws <- outer(rep(1, length(ids)), eta_ref) +
    matrix(stats::rnorm(length(ids) * length(eta_ref), 0, 0.5), nrow = length(ids))
  eta_draws <- sweep(eta_draws, 2, colMeans(eta_draws) - eta_ref, "-")
  nd$mean_ma_mean_eta <- eta_ref; nd$mean_ma_mean_eta_sd <- 0.5

  fast <- bg_epred_latent_eta(m, nd, eta_draws = eta_draws, draw_ids = ids)
  brute <- t(vapply(seq_along(ids), function(d) {
    n2 <- nd; n2$mean_ma_mean_eta <- eta_draws[d, ]
    n2 <- prepare_newdata_for_bg_model(m, n2)
    n2$mean_ma_eta_sd_z <- BG_LATENT_ETA_SD_Z
    as.numeric(brms::posterior_epred(m, newdata = n2, re_formula = NA,
                                     allow_new_levels = TRUE, draw_ids = ids[d]))
  }, numeric(length(eta_ref))))
  expect_equal(max(abs(fast - brute) / brute) < 1e-4, TRUE)
})

test_that("mis-shaped eta_draws are rejected rather than silently recycled", {
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  nd <- as.data.frame(m$data[1:3, , drop = FALSE])
  nd[, c("mean_ma_eta_z", "mean_ma_eta_sd_z")] <- NULL
  nd$mean_ma_mean_eta <- c(-3, -2, -1); nd$mean_ma_mean_eta_sd <- 0.5
  expect_error(
    bg_epred_latent_eta(m, nd, eta_draws = matrix(0, nrow = 2, ncol = 3),
                        draw_ids = c(1L, 2L, 3L)),
    "eta_draws"
  )
})

test_that("prepare_newdata_for_bg_model does not recompute an existing z column", {
  # Rows taken from the model frame already carry mean_ma_eta_z, so setting
  # mean_ma_mean_eta on them has no effect: prepare_newdata_for_bg_model()
  # computes the z column only where it is absent. A prediction built by copying
  # training rows therefore stays at the training eta, with no error, unless the
  # z column is removed first.
  skip_without_store("BG_MODEL_MAIN")
  m <- tar_read_store("BG_MODEL_MAIN")
  nd <- as.data.frame(m$data[1:3, , drop = FALSE])
  z_before <- nd$mean_ma_eta_z
  nd$mean_ma_mean_eta <- c(99, 99, 99)
  out <- prepare_newdata_for_bg_model(m, nd)
  expect_equal(out$mean_ma_eta_z, z_before)       # unchanged: the column was present

  nd2 <- nd; nd2$mean_ma_eta_z <- NULL
  out2 <- prepare_newdata_for_bg_model(m, nd2)
  expect_false(isTRUE(all.equal(out2$mean_ma_eta_z, z_before)))
})

# ---- the prediction clamp --------------------------------------------------------------------
# The count model is log-linear in eta, and the prediction lattice runs far beyond the values of eta at the
# trap sites. At prediction eta is therefore held within two-sided quantiles of its training values (the 1st
# and 99th percentiles in the pipeline, target `bg_eta_clamp_prob`), on the reference eta and on the eta draws.
test_that("set_bg_eta_clamp() stores the level and the training eta_z; limits are the two-sided training quantiles", {
  skip_without_store()
  f0 <- tar_read_store("BG_MODEL_MAIN")
  f00 <- f0; for (a in grep("^bg_eta_", names(attributes(f00)), value = TRUE)) attr(f00, a) <- NULL
  expect_null(.bg_eta_clamp_limits(f00, NULL))                     # no attribute, no clamp (the fit in the store carries the clamp, so it is removed first)
  f <- set_bg_eta_clamp(f0, 0.99); cl <- .bg_eta_clamp_limits(f)
  z <- f0$data$mean_ma_eta_z
  expect_equal(cl$lo_z, unname(quantile(z, 0.01))); expect_equal(cl$hi_z, unname(quantile(z, 0.99)))
  expect_equal(.bg_eta_clamp_limits(set_bg_eta_clamp(f0, 1))$hi_z, max(z))
  expect_error(.bg_eta_clamp_limits(f0, 0.3), "must be in")
})

test_that("the clamp holds the reference eta and the eta draws at the limits on both paths, and leaves inside values alone", {
  skip_without_store()
  f <- set_bg_eta_clamp(tar_read_store("BG_MODEL_MAIN"), 0.99); cl <- .bg_eta_clamp_limits(f)
  base <- as.data.frame(f$data)[rep(1, 4), ]                       # one row, four eta values
  base$mean_ma_eta_z <- c(cl$hi_z, cl$hi_z + 2, cl$hi_z - 0.5, cl$lo_z - 3)
  e <- colMeans(bg_epred_latent_eta(f, base, re_formula = NA, prepared = TRUE))
  expect_equal(e[[1]], e[[2]], tolerance = 1e-4)                   # above the cap = at the cap (1e-6 latent noise)
  expect_lt(e[[3]], e[[1]])                                        # inside the range is untouched and lower
  expect_equal(e[[4]], colMeans(bg_epred_latent_eta(f, transform(base, mean_ma_eta_z = cl$lo_z), re_formula = NA, prepared = TRUE))[[4]], tolerance = 1e-4)
  sc <- attr(f, "bg_ma_model_scalers"); to_eta <- function(z) z * sc$mean_ma_eta$sd + sc$mean_ma_eta$mean
  ids <- .bg_aligned_draw_ids(f, 6)
  ed <- rbind(matrix(to_eta(c(cl$hi_z, cl$hi_z + 3, cl$hi_z - 0.5, cl$lo_z - 3)), 6, 4, byrow = TRUE))
  o <- bg_epred_latent_eta(f, base, eta_draws = ed, draw_ids = ids, re_formula = NA, prepared = TRUE)
  expect_equal(o[, 1], o[, 2], tolerance = 1e-4)                   # draws above the cap = at the cap
  expect_equal(attr(o, "clamped_row_share"), c(0, 1, 0, 1))
  o0 <- bg_epred_latent_eta(tar_read_store("BG_MODEL_MAIN"), base, eta_draws = ed, draw_ids = ids, re_formula = NA, prepared = TRUE)
  expect_equal(o[, 3], o0[, 3], tolerance = 1e-4)                  # an inside value is identical to the unclamped fit
  expect_gt(o0[1, 2], o[1, 2])                                     # the unclamped fit extrapolates
})

test_that("make_bg_eta_clamp_table() reports the cap at one trap-day and bg_clamp_newdata() clamps a prepared frame", {
  skip_without_store()
  f <- set_bg_eta_clamp(tar_read_store("BG_MODEL_MAIN"), 0.99); tab <- make_bg_eta_clamp_table(f)
  expect_equal(tab$prob, 0.99); expect_gt(tab$cap_per_trap_day_median, 10); expect_lt(tab$cap_per_trap_day_median, 60)
  nd <- as.data.frame(f$data)[1:2, ]; nd$mean_ma_eta_z <- c(10, -10); cl <- .bg_eta_clamp_limits(f)
  expect_equal(bg_clamp_newdata(f, nd)$mean_ma_eta_z, c(cl$hi_z, cl$lo_z))
})
