# The smart-trap fit must keep complete cases over the columns it uses, and no others. A column
# that is not in the formula would silently drop trap-hours: the lagged temperature
# `meanTM14_lag7d`, missing for three weeks after the record starts or resumes, would
# drop 3.5% of them, and 22% of those of 2020.

fn_text <- function(f) paste(deparse(f), collapse = "\n")

test_that("the complete-case list holds no column the formula does not use", {
  expect_false("meanTM14_lag7d" %in% ST_FIT_COLUMNS)
  expect_false("rh" %in% ST_FIT_COLUMNS)            # humidity comes from the full weather record, not the trap table
  expect_setequal(ST_FIT_COLUMNS, c("aedes_female", "test_pulse", "temp_2m_c", "windspeed", "zt24_mid", "date_local", "trap_ID"))
})

test_that("both fit functions take their complete-case list from the shared constant", {
  for (f in list(make_st_model_inla, .st_fit_lfo)) {
    txt <- fn_text(f)
    expect_true(grepl("needed <- ST_FIT_COLUMNS", txt, fixed = TRUE))
    expect_false(grepl("meanTM14_lag7d", txt, fixed = TRUE))
  }
})

test_that("a trap-hour with a missing unused column is kept by the pulse rule and complete cases", {
  d <- data.frame(aedes_female = c(0, 2, 1), test_pulse = c(2, 2, 2), temp_2m_c = c(20, 22, 24), windspeed = c(1, 2, 3),
                  zt24_mid = c(1, 7, 13), date_local = as.Date("2020-07-16") + 0:2, trap_ID = "ASPB 1",
                  rh = c(NA, 60, 65), meanTM14_lag7d = c(NA, NA, 21))
  cad <- data.frame(trap_ID = "ASPB 1", cadence = 2L)
  kept <- .st_apply_pulse_rule(d, cadence = cad)
  kept <- kept[stats::complete.cases(kept[, ST_FIT_COLUMNS]), ]
  expect_equal(nrow(kept), 3L)
})
