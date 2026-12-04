# Year levels of the BG catches for the article's two retrospective series (R/season_level_functions.R): the year
# effect of the count model refitted with a year and a trap effect, applied to the stored daily summaries. A year
# without BG collections is a typical year with the spread of a new year's effect.
library(data.table)

test_that("a year with data gets its posterior mean and spread; a year without is typical, with a new year's spread", {
  set.seed(2); nd <- 4000L
  yd <- cbind(`2018` = rnorm(nd, -0.4, 0.2), `2021` = rnorm(nd, 0, 0.15), `2025` = rnorm(nd, 0.5, 0.25)); sdd <- abs(rnorm(nd, 0.35, 0.05))
  out <- year_levels_from_year_effect_draws(yd, sdd, years = c(2018L, 2019L, 2021L, 2025L, 2026L))
  expect_identical(out$year, c(2018L, 2019L, 2021L, 2025L, 2026L)); expect_identical(out$measured, c(TRUE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(out[year == 2018, level], mean(yd[, "2018"])); expect_equal(out[year == 2025, level_sd], sd(yd[, "2025"]))
  expect_identical(out[year == 2019, level], 0); expect_identical(out[year == 2026, factor], 1)       # a typical year: the nowcast's level
  expect_equal(out[year == 2019, level_sd], sqrt(mean(sdd^2)), tolerance = 0.05)                     # N(0, sd), sd drawn from its posterior
  expect_gt(out[year == 2019, level_sd], max(out[measured == TRUE, level_sd]))
  expect_equal(out$factor, exp(out$level)); expect_true(all(out$factor_lo < out$factor & out$factor < out$factor_hi))
  expect_identical(year_levels_from_year_effect_draws(yd, sdd)$year, c(2018L, 2021L, 2025L))          # default: the years with data
  expect_error(year_levels_from_year_effect_draws(unname(yd), sdd), "column names")
})

test_that("the refit adds a year and a trap effect to the formula of the article's BG trap model and reads both off the trap-year labels", {
  src <- gsub("[[:space:]]+", " ", paste(deparse(body(make_bg_year_effect_model)), collapse = " "))
  expect_true(grepl("formula. = ~. + (1 | year) + (1 | trap)", src, fixed = TRUE))
  expect_true(grepl("substr(ty, nchar(ty) - 3L, nchar(ty))", src, fixed = TRUE)); expect_true(grepl("substr(ty, 1L, nchar(ty) - 4L)", src, fixed = TRUE))
  f <- formals(make_bg_year_effect_model); expect_identical(as.integer(f$iter), 4000L); expect_identical(as.integer(f$chains), 4L)
})

test_that("the levels are applied to the stored summaries: mean times exp(level), band widened in quadrature", {
  s <- data.table(date = as.Date(c("2021-07-01", "2021-07-02", "2022-07-01", "2019-07-01")), bg_count_mean = c(2, 4, 3, 1),
                  bg_count_sd = 0.5, bg_count_ci90ll = c(1, 2, 2, 0.5), bg_count_ci90ul = c(4, 8, 4.5, 2), other = 1:4)
  lv <- data.table(year = c(2019L, 2021L, 2022L), level = c(0, log(2), -log(2)), level_sd = c(0.6, 0, 0.3), measured = c(FALSE, TRUE, TRUE))
  a <- apply_bg_year_levels(s, lv)
  expect_identical(a$date, s$date); expect_identical(a$other, s$other)                 # same rows, same order
  expect_equal(a$bg_count_mean, s$bg_count_mean * c(2, 2, 0.5, 1))                      # the year without data keeps the prediction's level
  expect_equal(a$bg_count_ci90ll[1:2], c(2, 4)); expect_equal(a$bg_count_ci90ul[1:2], c(8, 16))   # no level uncertainty: the band is scaled
  expect_equal(a$bg_count_mean_base, s$bg_count_mean); expect_equal(a$bg_count_ci90ul_base, s$bg_count_ci90ul)
  half0 <- (log(4.5) - log(2)) / 2; half1 <- sqrt(half0^2 + (qnorm(0.95) * 0.3)^2); ctr <- (log(4.5) + log(2)) / 2 - log(2)
  expect_equal(a$bg_count_ci90ll[3], exp(ctr - half1)); expect_equal(a$bg_count_ci90ul[3], exp(ctr + half1))
  expect_true(all(a$bg_count_ci90ll < a$bg_count_mean & a$bg_count_mean < a$bg_count_ci90ul))
  expect_identical(a$year_level_measured, c(TRUE, TRUE, TRUE, FALSE))
  expect_gt(a$bg_count_ci90ul[4] / a$bg_count_ci90ll[4], 4 * 2)                         # the year without data: a much wider band
  expect_error(apply_bg_year_levels(s, lv[year != 2019]), "no level for year")
})
