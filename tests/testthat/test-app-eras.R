# App eras: dated blocks in which the Mosquito Alert app recorded reports and background positions the same way
# (R/app_era_functions.R). They enter only the article's robustness check (make_ma_model_inla_eras(),
# scripts/app_era_sensitivity.R), which refits the Mosquito Alert model with an intercept for each era. The model
# of the article, make_ma_model_inla(), has no era term. These tests hold the first day of each era, the rule that
# gives an era its own intercept, and that neither the article's model nor any prediction function carries an
# era term, so the maps and series of the article cannot depend on one.
library(data.table)

test_that("each era starts on its release date, and dates before 2018 fall in the native era", {
  d <- as.Date(c("2017-06-01", "2018-01-01", "2020-09-27", "2020-09-28", "2021-03-09", "2021-03-10", "2024-04-02",
                 "2024-04-03", "2025-06-26", "2025-06-27", "2026-05-27", "2026-05-28", "2030-01-01"))
  expect_identical(as.character(assign_app_era(d, "fine")),
                   c("E1_native", "E1_native", "E1_native", "E2_new_android", "E2_new_android", "E3_new_both", "E3_new_both",
                     "E4_v33", "E4_v33", "E5_v34", "E5_v34", "E6_v43", "E6_v43"))
  expect_identical(as.character(assign_app_era(d)),
                   c("native", "native", "native", "app2020", "app2020", "app2020", "app2020", "app2020", "app2020", "v34", "v34", "v43", "v43"))
  expect_identical(levels(assign_app_era(d[1])), c("native", "app2020", "v34", "v43"))     # all levels, in time order
  expect_identical(nlevels(assign_app_era(d[1], "fine")), 6L)
  tab <- app_era_table(); expect_true(all(diff(tab$start) > 0))
  expect_identical(unique(tab$era_coarse[tab$era %in% c("E2_new_android", "E3_new_both", "E4_v33")]), "app2020")
})

test_that("the presence model of the article has no era term; the robustness-check copy fits coarse eras by the 25-presence rule", {
  expect_false(any(grepl("era", names(formals(make_ma_model_inla)))))
  expect_false(grepl("era1", paste(deparse(body(make_ma_model_inla)), collapse = " "), fixed = TRUE))
  f <- formals(make_ma_model_inla_eras)
  expect_identical(eval(f$era_term)[1], "coarse"); expect_identical(eval(f$era_prior)[1], "fixed")
  expect_identical(as.integer(f$era_min_presences), 25L)
  # every other argument and default is that of make_ma_model_inla(); the copy only adds the choice year_term = "none"
  f0 <- formals(make_ma_model_inla); common <- setdiff(names(f0), "year_term")
  expect_true(all(names(f0) %in% names(f)))
  expect_identical(lapply(f[common], deparse), lapply(f0[common], deparse))
  expect_identical(eval(f$year_term)[1], eval(f0$year_term)[1]); expect_true(all(eval(f0$year_term) %in% eval(f$year_term)))
})

test_that("an era gets its own intercept only once it holds enough presences; a short one joins the era before it", {
  d <- as.Date(c("2019-07-01", "2020-07-01", "2022-07-01", "2023-07-01", "2025-08-01", "2025-09-01", "2026-07-01"))
  y <- rep(1, 7)
  r <- ma_era_index(d, y, min_presences = 2L)                       # two presences in each era but v43, which has one
  expect_identical(r$levels, c("native", "app2020", "v34")); expect_identical(r$merged, "v43 into v34")
  expect_identical(r$idx, c(1L, 1L, 2L, 2L, 3L, 3L, 3L))
  r0 <- ma_era_index(d, y, min_presences = 0L); expect_identical(r0$levels, c("native", "app2020", "v34", "v43")); expect_length(r0$merged, 0L)
  # a release that has only just come into use (as-issued fit): its rows share the previous era's intercept
  r1 <- ma_era_index(d[1:4], y[1:4], min_presences = 25L); expect_length(r1$levels, 1L); expect_true(all(r1$idx == 1L))   # every era short: one left, no era term
  r2 <- ma_era_index(rep(as.Date(c("2021-07-01", "2025-07-10")), c(30, 3)), rep(1, 33), min_presences = 25L)
  expect_identical(r2$levels, "app2020"); expect_identical(r2$merged, "v34 into app2020")
  # the first era, if short, joins the era after it; pseudoabsences (0) do not count
  r3 <- ma_era_index(as.Date(c("2019-07-01", rep("2022-07-01", 3))), c(0, 1, 1, 1), min_presences = 2L)
  expect_identical(r3$levels, "app2020"); expect_identical(r3$merged, "native into app2020")
})

test_that("no prediction path adds an era intercept", {
  # the prediction functions build the linear predictor from named components; an era term in the fit is left out
  # because none of them names it, and the fit's own prediction rows carry no era index (NA drops the term in INLA)
  for (fn in list(predict_ma_inla_surface, inla_ma_epred, inla_ma_fixed_epred)) expect_false(any(grepl("era", deparse(body(fn)))))
  src <- paste(deparse(body(make_ma_model_inla_eras)), collapse = " "); src <- gsub("[[:space:]]+", " ", src)
  expect_true(grepl("era1 = if (is.null(df$era)) NA_integer_ else df$era", src, fixed = TRUE))   # prediction rows: no era index
})
