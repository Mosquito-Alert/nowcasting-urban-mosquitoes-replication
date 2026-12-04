#!/usr/bin/env Rscript
# The 5 m surface of expected BG trap counts of one neighbourhood on one date.
#
# Produces the article's supplementary figure of the 5 m surface (by default Sants, barri 18, on the date of
# the target superhi_date) and the numbers the article quotes about it: the range of expected counts across
# the 5 m surface and the share of the surface whose 90% interval excludes the neighbourhood mean.
#
# Needs: the pipeline's store (targets superhi_context, MA_MODEL_INLA, BG_MODEL_MAIN, car_grid,
# private_green and barri_key) and the neighbourhood's 5 m lattice,
# data/proc/barri<NN>_prediction_points_lc_sf_df_superhi.Rds (make_superhi_lattice_files() builds one).
# The posterior draws are those the pipeline shares in superhi_context (the sample of the Mosquito Alert
# model's latent field and the draw ids of the BG trap model, for the date superhi_date). Every point is
# predicted here with its 5% and 95% quantiles, which the share of the surface needs.
#
# Run from the project root:
#   Rscript scripts/run_superhires_sants.R
# The lattice of Sants has about 45,000 points; they are predicted in serial chunks of 2,000.
# Environment variables:
#   SHS_BARRI  code of the neighbourhood (default "18")
#   SHS_IMG    folder for the figure (default: the article's image folder, the one that R/parameters.R names
#              in path_to_article_plots)
#   SHS_SMOKE  when set to anything, a test of the code only: a subsample of 3,000 points, with both
#              outputs written to scratch/
#
# Writes the figure superhires_<name>_<date>.png to the image folder and the table of numbers to
# notes/superhires_<name>_summary.csv, and prints that table.

suppressMessages({
  library(targets); library(data.table); library(sf); library(ggplot2)
  library(brms); library(INLA); library(lubridate)
})
invisible(lapply(list.files("R", "[.]R$", full.names = TRUE), source))
sf::sf_use_s2(FALSE)
barri <- Sys.getenv("SHS_BARRI", "18")
smoke <- nzchar(Sys.getenv("SHS_SMOKE", ""))
img   <- path.expand(Sys.getenv("SHS_IMG", path_to_article_plots))
logd  <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

ctx <- tar_read(superhi_context)
ma  <- tar_read(MA_MODEL_INLA); bg <- tar_read(BG_MODEL_MAIN)
cg  <- tar_read(car_grid);      pg <- tar_read(private_green)
bk  <- as.data.table(tar_read(barri_key))
nom <- bk[as.character(BARRI) == barri, NOM][1]
the_date <- as.Date(ctx$the_date)
logd("barri %s (%s), %s: st_hr_total_pp=%.3f MA_total_7d=%.0f asdm_se=%.3f; %d MA samples, %d BG draws",
     barri, nom, the_date, ctx$stv, ctx$ma7_7d, ctx$fixed_se, length(ctx$ma_samples), length(ctx$bg_draw_ids))

lat <- .enrich_superhires_barri(barri, cg, pg)
if (smoke) { set.seed(1); lat <- lat[sample(.N, min(.N, 3000L))]; logd("SMOKE: %d points", nrow(lat)) }
lat[, year := lubridate::year(the_date)]
lat[, st_hr_total_pp := ctx$stv][, asdm_sampling_effort := ctx$fixed_se][, MA_total_7d := ctx$ma7_7d]
logd("%d lattice points at 5 m", nrow(lat))

chunks <- split(seq_len(nrow(lat)), ceiling(seq_len(nrow(lat)) / 2000L))
res <- rbindlist(lapply(seq_along(chunks), function(k) {
  nd  <- copy(lat[chunks[[k]]])
  ep  <- inla_ma_epred(ma, nd, .samples = ctx$ma_samples)
  eta <- qlogis(pmin(pmax(ep, 1e-6), 1 - 1e-6))
  nd[, mean_ma_mean_prob := colMeans(ep)][, mean_ma_mean_prob_sd := apply(ep, 2, sd)]
  nd[, mean_ma_mean_eta := colMeans(eta)][, mean_ma_mean_eta_sd := apply(eta, 2, sd)]
  nd[, trapping_effort := 1][, trap_year := "x"]
  nd[, mean_ma_expected := pmax(mean_ma_mean_prob, 0)][, mean_ma_expected_sd := pmax(mean_ma_mean_prob_sd, 1e-6)]
  nd2 <- prepare_newdata_for_bg_model(bg, nd)
  # The count model is evaluated at the latent predictor with the Mosquito Alert draws themselves (see
  # bg_epred_latent_eta()). brms would otherwise re-sample the me() covariate as independent noise at
  # every point, which inflates the mean and widens every interval with simulation noise, and the
  # share of the surface credibly different from the neighbourhood mean is computed from those intervals.
  .ids <- ctx$bg_draw_ids[seq_len(min(length(ctx$bg_draw_ids), nrow(eta)))]
  ce  <- bg_epred_latent_eta(bg, nd2, eta_draws = eta[seq_along(.ids), , drop = FALSE],
                             draw_ids = .ids, re_formula = NA,
                             allow_new_levels = TRUE, prepared = TRUE)
  if (k %% 5 == 0 || k == length(chunks)) logd("chunk %d/%d", k, length(chunks))
  data.table(crs3035_x = nd$crs3035_x, crs3035_y = nd$crs3035_y, ma_prob = nd$mean_ma_mean_prob,
             bg_mean = colMeans(ce), bg_median = apply(ce, 2, median),
             bg_q05 = apply(ce, 2, quantile, probs = 0.05), bg_q95 = apply(ce, 2, quantile, probs = 0.95))
}))

## ---- numbers ----
# The neighbourhood mean is the mean over the neighbourhood's points of the posterior-mean expected count.
# A point is "credibly different" when its 90% interval excludes that value.
ref <- mean(res$bg_mean)
share_diff  <- mean(res$bg_q95 < ref | res$bg_q05 > ref)
share_above <- mean(res$bg_q05 > ref)
share_below <- mean(res$bg_q95 < ref)
# The surface that is drawn: the posterior-median count, snapped to a 5 m raster.
res[, gx := round(crs3035_x / 5) * 5][, gy := round(crs3035_y / 5) * 5]
dg <- res[, .(bg = mean(bg_median)), by = .(gx, gy)]
q  <- quantile(dg$bg, c(0, .01, .05, .5, .95, .99, 1))
summ <- data.table(barri = barri, name = nom, date = the_date, smoke = smoke,
  n_points = nrow(res), n_cells_5m = nrow(dg),
  ndraws_ma = length(ctx$ma_samples), ndraws_bg = length(ctx$bg_draw_ids),
  min = q[[1]], q01 = q[[2]], q05 = q[[3]], median = q[[4]], q95 = q[[5]], q99 = q[[6]], max = q[[7]],
  ref_mean = ref, share_credibly_different = share_diff, share_above = share_above, share_below = share_below,
  ref_definition = "mean of point posterior-mean expected counts over the barri; different = 90% interval excludes it")
print(t(summ))

## ---- figure (Spectral palette, square-root colour scale) ----
p <- ggplot(dg, aes(gx, gy, fill = bg)) + geom_raster() + coord_equal(expand = FALSE) +
  scale_fill_distiller(palette = "Spectral", direction = -1, name = "Expected\nBG count", trans = "sqrt") +
  theme_void(base_size = 12) +
  theme(legend.position = "right", plot.background = element_rect(fill = "white", colour = NA))
slug <- tolower(gsub("[^A-Za-z]", "", nom))
if (smoke) {
  dir.create("scratch", showWarnings = FALSE)
  fp <- sprintf("scratch/superhires_%s_%s_SMOKE.png", slug, the_date); sf <- sprintf("scratch/superhires_%s_summary_SMOKE.csv", slug)
} else {
  fp <- file.path(img, sprintf("superhires_%s_%s.png", slug, the_date)); sf <- sprintf("notes/superhires_%s_summary.csv", slug)
}
ggsave(fp, p, width = 8, height = 6.5, dpi = 220, bg = "white")
fwrite(summ, sf)
logd("wrote %s and %s", fp, sf)
