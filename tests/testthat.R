# Run with: Rscript tests/testthat.R   (or testthat::test_dir("tests/testthat"))
#
# brms must be attached, not merely installed: predicting from a model whose
# formula contains me() evaluates that term in the calling environment, so a
# bare namespace reference is not enough.
library(testthat)
suppressMessages({
  library(brms)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(sf)
  library(readxl)
  library(janitor)
})
invisible(lapply(list.files("R", pattern = "[.]R$", full.names = TRUE), source))
test_dir("tests/testthat", stop_on_failure = TRUE)
