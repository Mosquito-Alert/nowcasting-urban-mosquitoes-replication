# The count model's zero-inflation part: zi follows the log citywide smart-trap signal, a
# function of the date only, so E[count] = (1 - zi(date)) * mu(eta) and the exact propagation of the
# presence model's draws (bg_epred_latent_eta) must hold unchanged. These tests pin (i) the training
# covariate, (ii) how a prediction frame gets its signal (never silently), (iii) the propagation
# identity on a fitted zero-inflated model.
library(data.table)

test_that("the deployment-mean signal averages end - floor(effort) .. end, inclusive, and tolerates gaps", {
  daily <- data.frame(date = as.Date("2024-07-01") + 0:9, st_hr_total_pp = c(1, 2, 3, 4, 5, NA, 7, 8, 9, 10))
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-05"), 2, daily), mean(c(3, 4, 5)))
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-05"), 2.9, daily), mean(c(3, 4, 5)))      # effort is floored, as for eta
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-05"), 0, daily), 5)                       # a one-day window
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-07"), 2, daily), mean(c(5, 7)))           # the missing day is skipped
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-02"), 7, daily), mean(c(1, 2)))           # window starts before the record
  expect_true(is.na(bg_deployment_mean_signal(as.Date("2024-08-01"), 3, daily)))                    # wholly outside the record
  # the pipeline's daily table carries the signal as st_daily_total
  expect_equal(bg_deployment_mean_signal(as.Date("2024-07-03"), 1, data.frame(date = daily$date, st_daily_total = daily$st_hr_total_pp)), 2.5)
})

fake_fit <- function(lookup = NULL) {
  m <- structure(list(data = data.frame(st_log_z = c(-1, 0, 2))), class = "fake")
  attr(m, "bg_ma_model_scalers") <- list(st_log = list(mean = log(4), sd = 0.5))
  attr(m, "bg_ma_model_zi_signal") <- TRUE
  if (!is.null(lookup)) m <- set_bg_st_signal(m, lookup)
  m
}

test_that("a prediction frame gets its signal from its own column first, then from the fit's record by date, never silently", {
  lk <- data.frame(date = as.Date("2025-01-01") + 0:2, st_hr_total_pp = c(4, 8, 16))
  m <- fake_fit(lk); z <- function(s) (log(s) - log(4)) / 0.5
  expect_equal(bg_newdata_st_log_z(m, data.frame(date = lk$date)), z(c(4, 8, 16)))
  expect_equal(bg_newdata_st_log_z(m, data.frame(date = lk$date, st_hr_total_pp = c(2, NA, 2))), z(c(2, 8, 2)))   # own column wins; the gap is looked up
  expect_equal(bg_newdata_st_log_z(m, data.frame(st_hr_total_pp = 2, st_hr_total_pp_deploy = 32)), z(32))         # a deployment mean wins over the end-date value
  expect_equal(bg_newdata_st_log_z(m, data.frame(st_log_z = 1.5)), 1.5)                                            # already standardised: kept
  expect_error(bg_newdata_st_log_z(m, data.frame(date = as.Date("2026-12-31"))), "no citywide smart-trap signal")  # a forecast date must bring its signal
  expect_error(bg_newdata_st_log_z(fake_fit(), data.frame(x = 1)), "no citywide smart-trap signal")
  expect_equal(bg_ref_st_log_z(m, "mean"), 0); expect_equal(bg_ref_st_log_z(m, "max"), 2)
})

# ---- a small fitted zero-inflated model (cached: compiling and sampling take about two minutes) ----
zi_fixture <- function() {
  testthat::skip_if_not_installed("cmdstanr")
  if (is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL))) testthat::skip("no CmdStan")
  set.seed(11); n <- 240L
  d <- data.frame(trap_year = paste0("t", sample(1:12, n, TRUE), "2024"), trapping_effort = sample(c(1, 7, 7, 7, 14), n, TRUE),
                  mean_ma_mean_eta = stats::rnorm(n, -2.5, 1.2), mean_ma_mean_eta_sd = 0.4,
                  st_hr_total_pp_deploy = exp(stats::rnorm(n, 1.5, 1)), date = as.Date("2024-01-01") + sample(0:364, n, TRUE), pseudo = FALSE)
  zi <- stats::plogis(-1 - 1.5 * as.numeric(scale(log(d$st_hr_total_pp_deploy))))
  mu <- exp(0.3 + 0.8 * as.numeric(scale(d$mean_ma_mean_eta)) + 0.1 * d$trapping_effort)
  d$females <- ifelse(stats::runif(n) < zi, 0L, stats::rnbinom(n, size = 1.5, mu = mu))
  key <- digest::digest(list(d, deparse(make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr)))
  f <- file.path(proj_root(), "tests", "testthat", "_cache", paste0("zi_fixture_", substr(key, 1, 12), ".rds"))
  if (file.exists(f)) return(readRDS(f))
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  m <- suppressWarnings(suppressMessages(make_bg_ma_model_nome_offset_shape_ma_total7_nopseudo_eta_cmdstanr(
    d, nchains = 2, threads_per_chain = 1, iter = 500, use_me = TRUE, effort_term = "quad_raw",
    include_ma7 = FALSE, shape_eta = FALSE, zi_signal = TRUE)))
  saveRDS(m, f); m
}

test_that("the fitting function fits the zero-inflated form and records what prediction needs", {
  m <- zi_fixture()
  expect_true(bg_model_has_zi_signal(m)); expect_equal(m$family$family, "zero_inflated_negbinomial")
  expect_true(all(c("b_zi_Intercept", "b_zi_st_log_z") %in% brms::variables(m)))
  sc <- attr(m, "bg_ma_model_scalers")$st_log; expect_true(is.finite(sc$mean) && sc$sd > 0)
  expect_lt(brms::fixef(m)["zi_st_log_z", "Estimate"], 0)          # more signal, fewer structural zeros
})

test_that("with zero inflation the propagation of eta draws still equals brute-force prediction, draw by draw", {
  m <- zi_fixture(); ids <- c(3L, 40L, 200L, 411L)
  nd <- data.frame(trap_year = "new", trapping_effort = 1, mean_ma_mean_eta = c(-3.1, -2.4, -1.0, -2.9), mean_ma_mean_eta_sd = 0.5,
                   st_hr_total_pp = c(0.3, 2, 12, 25))                 # winter to peak: zi ranges widely
  set.seed(1)
  eta_draws <- outer(rep(1, length(ids)), nd$mean_ma_mean_eta) + matrix(stats::rnorm(length(ids) * nrow(nd), 0, 0.6), nrow = length(ids))
  eta_draws <- sweep(eta_draws, 2, colMeans(eta_draws) - nd$mean_ma_mean_eta, "-")
  fast <- bg_epred_latent_eta(m, nd, eta_draws = eta_draws, draw_ids = ids, re_formula = NA)
  brute <- t(vapply(seq_along(ids), function(k) {
    n2 <- nd; n2$mean_ma_mean_eta <- eta_draws[k, ]
    n2 <- prepare_newdata_for_bg_model(m, n2); n2$mean_ma_eta_sd_z <- BG_LATENT_ETA_SD_Z
    as.numeric(brms::posterior_epred(m, newdata = n2, re_formula = NA, allow_new_levels = TRUE, draw_ids = ids[k]))
  }, numeric(nrow(nd))))
  expect_equal(unname(unclass(fast))[, , drop = FALSE] + 0, brute, tolerance = 1e-4, ignore_attr = TRUE)
  # and the zero part really is in the expectation: the winter row is cut far more than the peak row
  mu_only <- exp(brms::posterior_linpred(m, newdata = transform(prepare_newdata_for_bg_model(m, nd), mean_ma_eta_sd_z = BG_LATENT_ETA_SD_Z),
                                         re_formula = NA, allow_new_levels = TRUE, draw_ids = ids))
  ref <- bg_epred_latent_eta(m, nd, draw_ids = ids, re_formula = NA)
  expect_lt(mean(ref[, 1] / mu_only[, 1]), mean(ref[, 4] / mu_only[, 4]))
})

test_that("a frame with only dates uses the record attached to the fit; a forecast date without a signal is refused", {
  m <- zi_fixture(); m <- set_bg_st_signal(m, data.frame(date = as.Date("2025-07-01") + 0:1, st_hr_total_pp = c(10, 12)))
  nd <- data.frame(trap_year = "new", trapping_effort = 1, mean_ma_mean_eta = -2, mean_ma_mean_eta_sd = 0.5, date = as.Date("2025-07-02"))
  a <- bg_epred_latent_eta(m, nd, draw_ids = 1:5, re_formula = NA)
  b <- bg_epred_latent_eta(m, transform(nd, date = NULL, st_hr_total_pp = 12), draw_ids = 1:5, re_formula = NA)
  expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-4)   # the latent eta is pinned to ~1e-6, not exactly, so two calls differ at that level
  expect_error(bg_epred_latent_eta(m, transform(nd, date = as.Date("2027-01-01")), draw_ids = 1:5, re_formula = NA), "no citywide smart-trap signal")
})

test_that("a prediction window is shortened to the days inside the signal record, and a window wholly outside it is refused", {
  w <- tibble::tibble(date = as.Date("2017-12-27") + 0:6, st_hr_total_pp = c(NA, NA, NA, NA, NA, 0.4, 0.5), st_hr_total_pp_sd = 0.1)   # the window that ends on 2018-01-02
  k <- .window_days_in_signal_record(w, as.Date("2018-01-02"))
  expect_equal(k$date, as.Date(c("2018-01-01", "2018-01-02"))); expect_equal(k$st_hr_total_pp, c(0.4, 0.5))   # kept as they are: nothing set to zero
  full <- transform(w, st_hr_total_pp = 1:7); expect_equal(nrow(.window_days_in_signal_record(full, as.Date("2018-01-02"))), 7L)
  expect_error(.window_days_in_signal_record(transform(w, st_hr_total_pp = NA_real_), as.Date("2026-09-20")), "no day of the window")
  expect_equal(.window_days_in_signal_record(w[, "date"], as.Date("2018-01-02")), w[, "date"])             # inputs without a signal column pass through
  # neither per-date function fills a missing signal with zero
  for (f in list(predict_ma_bg_date_citywide, predict_ma_bg_date_barris)) {
    txt <- paste(deparse(f), collapse = "\n")
    expect_true(grepl(".window_days_in_signal_record(", txt, fixed = TRUE))
    expect_false(grepl("coalesce(.data$st_hr_total_pp, 0)", txt, fixed = TRUE))
  }
})
