## Super-high-resolution (5 m) prediction surface of a neighbourhood (barri).
##
## make_superhires_context() (target `superhi_context`) prepares what every 5 m
## prediction shares: the covariate values of the date, one posterior sample of
## the Mosquito Alert model's latent field (INLA) and one set of draw ids of the
## BG trap model. Sampling these once makes the predictions of different points
## and neighbourhoods mutually consistent and reproducible.
## .enrich_superhires_barri() reads one neighbourhood's 5 m lattice and adds the
## covariates the models need. make_superhi_lattice_files() builds the lattices.
## The surface itself is predicted, in memory-bounded serial chunks, and drawn by
## scripts/run_superhires_sants.R.
## ---------------------------------------------------------------------------

#' Shared prediction context for the 5 m neighbourhood surfaces.
#' @param ma Fitted Mosquito Alert model (INLA, target `MA_MODEL_INLA`); `ma$fit` must have config = TRUE.
#' @param bg Fitted BG trap model (brms, target `BG_MODEL_MAIN`).
#' @param sts_hourly_citywide_daily_preds Citywide daily smart-trap predictions (for the date's smart-trap covariate).
#' @param MA_daily_total Daily Mosquito Alert totals (for the 7-day-total covariate).
#' @param the_date Prediction date (Date or coercible).
#' @param ndraws_ma,ndraws_bg Posterior draws of the Mosquito Alert model (INLA) and of the BG trap model (brms).
#' @param seed Seed for the shared latent sample and the BG draw ids.
#' @return List of shared inputs used for every neighbourhood.
make_superhires_context <- function(ma, bg, sts_hourly_citywide_daily_preds, MA_daily_total,
                                     the_date, ndraws_ma = 300L, ndraws_bg = 600L, seed = 1L) {
  the_date <- as.Date(the_date)
  stp <- data.table::as.data.table(sts_hourly_citywide_daily_preds)
  st_covs <- data.table::as.data.table(extract_st_citywide_daily_covs(stp))
  st_lk <- stats::setNames(st_covs$st_hr_total_pp, as.character(st_covs$date))
  stv <- st_lk[as.character(the_date)]
  if (!length(stv) || is.na(stv)) stv <- stats::median(st_lk, na.rm = TRUE)

  mad <- data.table::as.data.table(MA_daily_total); mad[, date := as.Date(date)]
  ma7 <- mad[, .(MA_total = sum(MA_total, na.rm = TRUE)), by = date][order(date)]
  fgd <- data.table::data.table(date = seq(min(ma7$date), max(ma7$date), by = "day"))
  ma7 <- ma7[fgd, on = "date"]; ma7[is.na(MA_total), MA_total := 0]
  ma7[, MA_total_7d := RcppRoll::roll_sum(MA_total, 7, fill = 0, align = "right")]
  ma7_7d <- { v <- ma7[date == the_date, MA_total_7d]; if (length(v)) v[[1]] else 0 }

  fixed_se <- tryCatch(stats::median(as.numeric(ma$data$asdm_sampling_effort), na.rm = TRUE),
                       error = function(e) NA_real_)
  if (!is.finite(fixed_se)) fixed_se <- 0.5

  ma_samples <- inla_sample_seeded(ma$fit, ndraws_ma, seed = seed, verbose = FALSE)
  set.seed(seed)   # for the BG draw-id subsample below
  bg_total <- tryCatch(brms::ndraws(bg), error = function(e) 4000L)
  bg_draw_ids <- sort(sample.int(bg_total, min(ndraws_bg, bg_total)))

  list(the_date = the_date, stv = as.numeric(stv), ma7_7d = as.numeric(ma7_7d),
       fixed_se = as.numeric(fixed_se), ma_samples = ma_samples, bg_draw_ids = bg_draw_ids)
}

#' Add to one neighbourhood's 5 m lattice its grid_ID, the distance to private green space and the covariates derived from it.
#' @keywords internal
.enrich_superhires_barri <- function(barri, car_grid, private_green) {
  f <- sprintf("data/proc/barri%02d_prediction_points_lc_sf_df_superhi.Rds", as.integer(barri))
  if (!file.exists(f)) stop("missing 5 m lattice: ", f)
  p <- readRDS(f); if (!inherits(p, "sf")) p <- sf::st_as_sf(p)
  p  <- sf::st_transform(p, 3035)
  cg <- sf::st_transform(car_grid, 3035)
  pg <- sf::st_transform(private_green, 3035)
  p <- sf::st_join(p, cg)
  gi <- sf::st_nearest_feature(p, pg)
  p$dist_nearest_private_green <- as.numeric(sf::st_distance(p, pg[gi, ], by_element = TRUE))
  d <- data.table::as.data.table(sf::st_drop_geometry(p))
  d[, BARRI := as.character(BARRI)][, grid_ID := as.character(grid_ID)][, code_2018 := as.character(code_2018)]
  d[, dist_nearest_private_green_neg_exp := -exp(-dist_nearest_private_green / 100)]
  d[, ddf_proximity := exp(-0.01 * dist_nearest_private_green)]
  d[!is.na(grid_ID) & !is.na(code_2018)]
}

#' Build the 5 m lattices of the neighbourhoods that are missing (gated).
#'
#' The 5 m lattices (data/proc/barri<NN>_prediction_points_lc_sf_df_superhi.Rds)
#' are large inputs that the pipeline reads by path. This function builds them:
#' a 5 m point grid over the neighbourhood polygon (st_make_grid centres in
#' EPSG:3035, clipped to the polygon) joined to Urban Atlas land cover. For
#' barri 18 it reproduces the existing lattice file: all 43,813 coordinates and
#' their code_2018 values are identical.
#'
#' The files hold only the columns that .enrich_superhires_barri uses:
#' geometry, BARRI, code_2018, lon/lat and crs3035_x/y.
#'
#' Gate: with gate = FALSE (the value of the target superhi_lattice_generate)
#' the function does nothing, so building the target cannot invalidate or
#' overwrite anything. Set superhi_lattice_generate to TRUE where the files are
#' missing. Existing files are never overwritten (overwrite = FALSE), so where
#' the files exist the function does nothing even with the gate open.
#'
#' @param gate Logical; FALSE = do nothing (return invisibly).
#' @param barris Character/integer neighbourhood codes (e.g. superhi_barri).
#' @param barri_polys Barri polygons (sf, with BARRI).
#' @param urban_atlas Urban Atlas polygons (sf, with code_2018).
#' @param out_dir Output directory.
#' @param overwrite Overwrite existing files (default FALSE).
#' @return Character vector of file paths written (empty if gated off).
make_superhi_lattice_files <- function(gate, barris, barri_polys, urban_atlas,
                                       out_dir = "data/proc", overwrite = FALSE) {
  if (!isTRUE(gate)) return(invisible(character(0)))
  old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE)
  ua3 <- sf::st_transform(urban_atlas, 3035)
  written <- character(0)
  for (b in barris) {
    f <- file.path(out_dir, sprintf("barri%02d_prediction_points_lc_sf_df_superhi.Rds",
                                    as.integer(b)))
    if (file.exists(f) && !overwrite) next
    poly <- sf::st_transform(barri_polys[as.character(barri_polys$BARRI) ==
                                           sprintf("%02d", as.integer(b)), ], 3035)
    if (nrow(poly) == 0) stop("no barri polygon for code ", b)
    g <- sf::st_make_grid(poly, cellsize = 5, what = "centers")
    g <- g[lengths(sf::st_intersects(g, poly)) > 0]
    p <- sf::st_sf(geometry = g)
    p <- sf::st_join(p, ua3["code_2018"])
    p <- p[!is.na(p$code_2018), ]
    xy <- sf::st_coordinates(p)
    ll <- sf::st_coordinates(sf::st_transform(p, 4326))
    p$crs3035_x <- xy[, 1]; p$crs3035_y <- xy[, 2]
    p$lon <- ll[, 1]; p$lat <- ll[, 2]
    p$BARRI <- sprintf("%02d", as.integer(b))
    saveRDS(p, f)
    written <- c(written, f)
    message("wrote ", f, " (", nrow(p), " points)")
  }
  written
}
