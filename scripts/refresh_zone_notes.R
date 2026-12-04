#!/usr/bin/env Rscript
# =============================================================================
# Writes the tables and maps on the Mosquito Alert model's elevated 400 m cells
# and on the cells where the BG trap model predicts high counts, from the
# targets store. Run after the pipeline:
#
#   Rscript scripts/refresh_zone_notes.R
#
# Reads the store (tar_read only: it invalidates no target) and the annotations
# in notes/high_polys_qualitative.csv (the columns grid_ID, group and note are
# written by hand and are kept verbatim), and writes
#   notes/hex_context.csv              model context of every cell (845)
#   notes/risk_zones.csv / .md         cells whose predicted BG count is above a set threshold
#   notes/high_polys_qualitative.csv / .md   annotated cells with their model context
# with further tables from targets, each skipped if the store lacks it; and, to
# path_to_article_plots (the folder for the article's images, set in R/parameters.R):
#   high_polys_credible_all8.html / high_polys_credible_any.html  (web maps)
#   risk_zones_webmap.html
#   riskzones_ma_prob_static_DRAFT.png (static map of the presence probability, labelled)
#
# The columns on reporter concentration need data/proc/malert_reports_api.csv,
# which holds participant identifiers and is not published (docs/data-inputs.md);
# without it they are skipped.
# =============================================================================
suppressMessages({
  library(targets); library(data.table); library(sf); library(tmap); library(ggplot2)
})
invisible(lapply(list.files("R", pattern = "[.]R$", full.names = TRUE), source))
sf::sf_use_s2(FALSE)
# path_to_article_plots is a global variable set in R/parameters.R (sourced above),
# not a target.
OUTDIR <- if (exists("path_to_article_plots")) path.expand(path_to_article_plots) else "scratch/quicklook/"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
NDRAWS <- 2000L; THR <- 10; YRS <- 2018:2025
msg <- function(...) message("[zone-notes] ", ...)

## ---- 1. credibility + rank context from the MA model ------------------------
M <- tar_read(MA_MODEL_INLA)
res <- compute_ma_inla_high_polys(M, ndraws = NDRAWS, years = YRS,
                                  top_n_per_year = 100000L, min_years = 1L)
by_year <- as.data.table(attr(res, "by_year"))
by_year[, yr_rank := rank(-med, ties.method = "min"), by = year]
cell <- by_year[, .(n_cred = sum(lo > 0), med_rank = median(yr_rank),
                    med_eff = median(med)), by = grid_ID]
cell[, grid_ID := as.character(grid_ID)]
cp <- as.data.table(M$citywide_pred)[year %in% YRS]
absr <- cp[, .(mean_p = mean(p)), by = grid_ID][, grid_ID := as.character(grid_ID)]
absr[, pctile := round(100 * frank(mean_p) / .N)]
cell <- merge(cell, absr, by = "grid_ID")
msg("credible all-", length(YRS), " cells at ", NDRAWS, " draws: ", cell[n_cred == length(YRS), .N])

## ---- 2. report support ------------------------------------------------------
D <- as.data.table(tar_read(D_mod_df_M10_sts_hourly_predictive_full))
D[, `:=`(grid_ID = as.character(grid_ID), yr = year(as.Date(date)))]
sup <- D[presence %in% TRUE, .(reports = .N, years_with_reports = uniqueN(yr)), by = grid_ID]
cell <- merge(cell, sup, by = "grid_ID", all.x = TRUE)
cell[is.na(reports), `:=`(reports = 0L, years_with_reports = 0L)]
repw <- dcast(D[presence %in% TRUE, .N, by = .(grid_ID, yr)], grid_ID ~ yr, value.var = "N", fill = 0)
ycols <- setdiff(names(repw), "grid_ID")
repw[, by_year := apply(.SD, 1, function(r) paste(sprintf("%s:%d", substr(ycols, 3, 4),
      as.integer(r)), collapse = " ")), .SDcols = ycols]

## ---- 3. geography + cemetery markers ---------------------------------------
cg <- tar_read(car_grid); cg$grid_ID <- as.character(cg$grid_ID)
bp <- tar_read(barri_polys)
bkey <- unique(as.data.table(sf::st_drop_geometry(bp))[, .(barri = as.character(BARRI),
                                                           barri_name = as.character(NOM))])
pp <- as.data.table(tar_read(prepared_prediction_points_20m))
if ("year" %in% names(pp)) pp <- pp[year == pp$year[1]]
pp[, grid_ID := as.character(grid_ID)]
mb <- pp[, .(barri = sprintf("%02d", as.integer(names(which.max(table(BARRI)))))), by = grid_ID]
ctr <- st_transform(st_sfc(suppressWarnings(st_centroid(st_geometry(cg))), crs = st_crs(cg)), 4326)
xy <- st_coordinates(ctr)
geo <- data.table(grid_ID = cg$grid_ID, lon = round(xy[, 1], 5), lat = round(xy[, 2], 5))
cell <- Reduce(function(a, b) merge(a, b, by = "grid_ID", all.x = TRUE), list(cell, geo, mb))
cell <- merge(cell, bkey, by = "barri", all.x = TRUE)
cemf <- "data/raw/cartography/cemetaries.geojson"
if (file.exists(cemf)) {
  j <- as.data.table(jsonlite::fromJSON(cemf, flatten = TRUE))
  cem <- j[, .(name, lat = as.numeric(geo_epgs_4326_latlon.lat),
               lon = as.numeric(geo_epgs_4326_latlon.lon))][is.finite(lat)]
  cs <- st_transform(st_as_sf(cem, coords = c("lon", "lat"), crs = 4326), 3035)
  dm <- st_distance(st_transform(cg, 3035), cs)
  cell <- merge(cell, data.table(grid_ID = cg$grid_ID,
    cem_name = cem$name[apply(dm, 1, which.min)],
    cem_dist_m = round(apply(dm, 1, min))), by = "grid_ID", all.x = TRUE)
}

## ---- 4. reporter concentration (optional input) -----------------------------
apif <- "data/proc/malert_reports_api.csv"
if (file.exists(apif)) {
  r <- fread(apif)[!is.na(lon) & !is.na(lat)]
  if ("result_taxon_id" %in% names(r)) r <- r[result_taxon_id %in% c(112, "112")]
  w <- st_within(st_as_sf(r, coords = c("lon", "lat"), crs = 4326), st_transform(cg, 4326))
  r[, grid_ID := ifelse(lengths(w) > 0,
        cg$grid_ID[vapply(w, function(i) if (length(i)) i[1] else NA_integer_, 1L)], NA_character_)]
  uc <- r[!is.na(grid_ID), .(api_reports = .N, distinct_users = uniqueN(user_uuid),
        top_user_share = round(max(table(user_uuid)) / .N, 2)), by = grid_ID]
  cell <- merge(cell, uc, by = "grid_ID", all.x = TRUE)
} else msg("no internal-API report file; reporter-concentration columns skipped")
## robustness flags of the sampling-effort denominator (skipped if the store lacks the target)
rob <- tryCatch(as.data.table(tar_read(ma_effort_robustness)), error = function(e) NULL)
if (!is.null(rob)) {
  rob[, grid_ID := as.character(grid_ID)]
  keep <- intersect(c("grid_ID", "pseudoabsences",
                      "static_med_full", "static_lo_full", "static_cred_full", "static_rank_full",
                      "locally_elevated", "cred_all_full", "report_years",
                      "seed_stable", "effort_robust",
                      "dedup_stable", "corroborated", "city_frac", "sliver", "reliable",
                      "n_cred_effortfloor", "med_rank_effortfloor",
                      "delta_seed", "delta_floor", "med_sd_full",
                      "fragile_seed", "fragile_effort", "fragile"), names(rob))
  cell <- merge(cell, rob[, ..keep], by = "grid_ID", all.x = TRUE)
  cnt <- function(col) if (col %in% names(cell)) sum(cell[[col]] %in% TRUE) else NA
  msg("merged reliability flags: reliable = ", cnt("reliable"),
      " | locally_elevated (static) = ", cnt("locally_elevated"),
      " | credible all years (descriptive) = ", cnt("cred_all_full"))
} else msg("ma_effort_robustness not in store -- flags skipped")
## split-half stability summary (skipped if the store lacks the target)
sh <- tryCatch(tar_read(ma_split_half_stability), error = function(e) NULL)
if (!is.null(sh)) {
  su <- as.data.table(attr(sh, "summary"))
  fwrite(su, "notes/ma_split_half_summary.csv")
  msg("wrote notes/ma_split_half_summary.csv (Spearman: ",
      paste(su$split, round(su$spearman, 2), collapse = ", "), ")")
} else msg("ma_split_half_stability not in store -- skipped")
rs <- tryCatch(tar_read(ma_raw_split_consistency), error = function(e) NULL)
if (!is.null(rs)) {
  fwrite(as.data.table(rs), "notes/ma_raw_split_consistency.csv")
  fwrite(as.data.table(attr(rs, "summary")), "notes/ma_raw_split_consistency_summary.csv")
  msg("wrote notes/ma_raw_split_consistency(_summary).csv (temporal r = ", round(attr(rs, "summary")$r_temporal, 3), ")")
} else msg("ma_raw_split_consistency not in store -- skipped")
sb <- tryCatch(tar_read(seasonal_boundary_2026), error = function(e) NULL)
if (!is.null(sb)) {
  fwrite(as.data.table(sb), "notes/seasonal_boundary_2026.csv")
  fwrite(as.data.table(lapply(attr(sb, "summary"), as.character)), "notes/seasonal_boundary_2026_summary.csv")
  msg("wrote notes/seasonal_boundary_2026(_summary).csv")
} else msg("seasonal_boundary_2026 not in store -- skipped")
## seasonal-forecast skill tables behind the skill figure (means by issue month = panel A, lead bins = panel B)
sw <- tryCatch(tar_read(seasonal_eval_sweep), error = function(e) NULL)
if (!is.null(sw)) {
  sk <- as.data.table(sw$skill)[rigorous == TRUE]
  by_init <- dcast(sk[, .(auc = mean(auc, na.rm = TRUE)), by = .(init_month, source)],
                   init_month ~ source, value.var = "auc")
  by_init[, diff_fc_minus_obs := forecast_weather - observed_weather]
  fwrite(by_init, "notes/seasonal_skill_by_init.csv")
  pr <- as.data.table(sw$preds)[!is.na(lead_days) & lead_days >= 0]
  if ("rigorous" %in% names(pr)) pr <- pr[rigorous == TRUE]   # same filter as the figure code
  pr[, bin := pmin(lead_days %/% 30L, 5L)]
  by_lead <- pr[, .(lead_bin = sprintf("%d-%d", bin * 30L, (bin + 1L) * 30L),
                    auc_obs = auc_rank(presence, p_observed), auc_fc = auc_rank(presence, p_forecast),
                    n = .N, npos = sum(presence == 1L)), by = bin][order(bin)]
  by_lead[, diff_fc_minus_obs := auc_fc - auc_obs]
  fwrite(by_lead, "notes/seasonal_skill_by_lead.csv")
  msg("wrote notes/seasonal_skill_by_init.csv and notes/seasonal_skill_by_lead.csv (max |diff| by lead = ",
      round(max(abs(by_lead$diff_fc_minus_obs)), 3), ")")
} else msg("seasonal_eval_sweep not in store -- skipped")
## row ledger (rows in and out of every stage, by year)
rl <- tryCatch(tar_read(row_ledger), error = function(e) NULL)
if (!is.null(rl)) {
  fwrite(rl, "notes/row_ledger.csv"); fwrite(row_ledger_drops(rl), "notes/row_ledger_drops.csv")
  msg("wrote notes/row_ledger.csv and notes/row_ledger_drops.csv")
} else msg("row_ledger not in store -- skipped")
## overlap with the agency's risk zones (both pairings, both rules, placement null)
ovl <- tryCatch(tar_read(aspb_zone_overlap), error = function(e) NULL)
if (!is.null(ovl)) {
  fwrite(rbind(cbind(pairing = "preceding", as.data.table(ovl$preceding)), cbind(pairing = "same", as.data.table(ovl$same))),
         "notes/aspb_zone_overlap.csv")
  fwrite(rbind(cbind(pairing = "preceding", attr(ovl$preceding, "summary")), cbind(pairing = "same", attr(ovl$same, "summary"))),
         "notes/aspb_zone_overlap_summary.csv")
  if (!is.null(attr(ovl$preceding, "null"))) fwrite(attr(ovl$preceding, "null"), "notes/aspb_zone_overlap_null.csv")
  msg("wrote notes/aspb_zone_overlap{,_summary,_null}.csv")
} else msg("aspb_zone_overlap not in store -- skipped")
## season boundaries of the evaluated years (same season definition)
sbt <- tryCatch(tar_read(seasonal_boundary_dates_table), error = function(e) NULL)
if (!is.null(sbt)) {
  fwrite(as.data.table(sbt), "notes/seasonal_boundary_dates_table.csv")
  msg("wrote notes/seasonal_boundary_dates_table.csv (", nrow(sbt), " years)")
} else msg("seasonal_boundary_dates_table not in store -- skipped")
## MA land-cover random intercepts with 90% intervals
lcr <- tryCatch({
  r <- as.data.table(M$fit$summary.random$code_2018)
  setnames(r, c("0.05quant", "0.5quant", "0.95quant"), c("q05", "q50", "q95"))
  r[, code := as.character(ID)]
  codes <- tryCatch(as.data.table(tar_read(landcover_codes)), error = function(e) NULL)
  if (!is.null(codes)) r <- merge(r, codes[, .(code = as.character(Code), name = Name)], by = "code", all.x = TRUE)
  r[, credible := fifelse(q05 > 0, "positive", fifelse(q95 < 0, "negative", "no"))]
  r[order(-mean), .(code, name, mean = round(mean, 3), q05 = round(q05, 3), q50 = round(q50, 3),
                    q95 = round(q95, 3), credible)]
}, error = function(e) { msg("land-cover RI export failed: ", conditionMessage(e)); NULL })
if (!is.null(lcr)) {
  fwrite(lcr, "notes/ma_landcover_RIs.csv")
  msg("wrote notes/ma_landcover_RIs.csv (", sum(lcr$credible != "no"), " credible of ", nrow(lcr), ")")
}
fwrite(cell, "notes/hex_context.csv"); msg("wrote notes/hex_context.csv (", nrow(cell), ")")

## ---- 5. cells above a set BG count threshold ------------------------------
bg <- as.data.table(tar_read(bg_year_preds_xy))
## check of a colour cap of 7 females/day on maps of predicted counts: distribution of per-point mean daily counts
capf <- function(x) {
  q <- quantile(x, c(.5, .9, .95, .99, .999, 1), na.rm = TRUE)
  list(q50 = q[[1]], q90 = q[[2]], q95 = q[[3]], q99 = q[[4]], q999 = q[[5]], max = q[[6]],
       share_gt7 = mean(x > 7, na.rm = TRUE))
}
capq <- rbind(bg[, capf(bg_count_day_mean), by = year][order(year)],
              data.table(year = NA_integer_, bg[, capf(bg_count_day_mean)]))
fwrite(capq, "notes/bg_count_cap_quantiles.csv"); msg("wrote notes/bg_count_cap_quantiles.csv (last row = all years)")
hx <- bg[, .(cnt = mean(bg_count_day_mean, na.rm = TRUE)),
         by = .(grid_ID = as.character(grid_ID), year)]
zone <- hx[, .(years_above_threshold = sum(cnt > THR),
               mean_daily_count = round(mean(cnt), 1),
               peak_daily_count = round(max(cnt), 1),
               peak_year = year[which.max(cnt)]), by = grid_ID]
zone <- zone[years_above_threshold >= 1]
zone[, rank_by_mean_count := frank(-mean_daily_count, ties.method = "min")]
zone <- merge(zone, cell[, .(grid_ID, neighbourhood = barri_name, lon, lat, reports,
    years_with_reports, distinct_users = if ("distinct_users" %in% names(cell)) distinct_users else NA,
    top_user_share = if ("top_user_share" %in% names(cell)) top_user_share else NA)],
    by = "grid_ID", all.x = TRUE)
zone[, maps := sprintf("https://www.google.com/maps/@%.5f,%.5f,18z", lat, lon)]
setorder(zone, -years_above_threshold, -mean_daily_count)
fwrite(zone, "notes/risk_zones.csv")
md <- c("# Operational risk zones - full-model predicted abundance", "",
  sprintf("Hexagons with mean predicted BG count > %d females/24 h in >=1 year (%s); %d hexagons. Regenerated %s from the current store.",
          THR, paste(range(YRS), collapse = "-"), nrow(zone), format(Sys.Date(), "%e %B %Y")), "",
  "| ID | Neighbourhood | Yrs above | Mean/day | Peak/day | Peak yr | Reports | Yrs w/ reports | Reporters | Top share | Map |",
  "|---|---|---|---|---|---|---|---|---|---|---|",
  zone[, sprintf("| %s | %s | **%d** | %.1f | %.1f | %d | %d | %d | %s | %s | [map](%s) |",
    grid_ID, neighbourhood, years_above_threshold, mean_daily_count, peak_daily_count,
    peak_year, reports, years_with_reports,
    ifelse(is.na(distinct_users), "-", distinct_users),
    ifelse(is.na(top_user_share), "-", top_user_share), maps)])
writeLines(md, "notes/risk_zones.md"); msg("wrote notes/risk_zones.{csv,md}")

## ---- 6. qualitative table: preserve annotations, refresh context ------------
qf <- "notes/high_polys_qualitative.csv"
ann <- fread(qf)[, .(grid_ID = as.character(grid_ID), group, note)]
q <- merge(ann, cell, by = "grid_ID", all.x = TRUE)
q[, maps := sprintf("https://www.google.com/maps/@%.5f,%.5f,18z", lat, lon)]
setorder(q, group, med_rank)
fwrite(q, qf)
md2 <- c("# Persistently high polygons + top risk zones - qualitative notes", "",
  sprintf("Annotations (group/note) are human-curated; model context regenerated %s from the current store (%d posterior draws).",
          format(Sys.Date(), "%e %B %Y"), NDRAWS), "",
  "| ID | Group | Note | Neighbourhood | Yrs credible | Median rank | Abs-risk pct | Reports | Yrs w/ reports | Map |",
  "|---|---|---|---|---|---|---|---|---|---|",
  q[, sprintf("| %s | %s | %s | %s | %d | %.0f | %d | %d | %d | [map](%s) |",
    grid_ID, group, note, barri_name, n_cred, med_rank, pctile, reports,
    years_with_reports, maps)])
writeLines(md2, "notes/high_polys_qualitative.md"); msg("wrote qualitative notes (", nrow(q), " cells)")

## ---- 7. webmaps -------------------------------------------------------------
info <- merge(cell, repw[, .(grid_ID, MA_reports_by_year = by_year)], by = "grid_ID", all.x = TRUE)
info <- merge(info, ann, by = "grid_ID", all.x = TRUE)
for (cc in c("group", "note", "MA_reports_by_year")) info[is.na(get(cc)), (cc) := ""]
g <- merge(cg[, "grid_ID"], as.data.frame(info), by = "grid_ID")
g <- st_transform(g, 4326)
PV <- intersect(c("barri_name", "group", "note", "n_cred", "med_rank", "pctile", "reports",
                  "years_with_reports", "MA_reports_by_year", "distinct_users",
                  "top_user_share", "cem_name"), names(g))
mkmap <- function(sub, fname, flat) {
  tmap_mode("view")
  p <- tm_shape(sub) +
    (if (flat) tm_polygons(fill = "#e31a1c", fill_alpha = 0.35, col = "#e31a1c",
                           lwd = 2, id = "grid_ID", popup.vars = PV)
     else tm_polygons(fill = "n_cred", fill_alpha = 0.6, col = "#444444", lwd = 1,
                      id = "grid_ID", popup.vars = PV,
                      fill.scale = tm_scale_intervals(breaks = seq(0.5, 8.5, 1),
                                                      values = "brewer.yl_or_rd"),
                      fill.legend = tm_legend(title = "Years credible"))) +
    tm_basemap("Esri.WorldImagery")
  tmap_save(p, filename = file.path(OUTDIR, fname), width = 1400, height = 1000)
  msg("wrote ", fname, " (", nrow(sub), " hexes)")
}
mkmap(g[g$n_cred == length(YRS), ], "high_polys_credible_all8.html", TRUE)
mkmap(g[g$n_cred >= 1, ], "high_polys_credible_any.html", FALSE)
gz <- merge(cg[, "grid_ID"], as.data.frame(zone), by = "grid_ID")
gz <- st_transform(gz, 4326)
tmap_mode("view")
pz <- tm_shape(gz) +
  tm_polygons(fill = "years_above_threshold", fill_alpha = 0.6, col = "#333333", lwd = 1,
              id = "grid_ID",
              popup.vars = intersect(c("neighbourhood", "years_above_threshold",
                "mean_daily_count", "peak_daily_count", "peak_year", "reports",
                "years_with_reports", "distinct_users", "top_user_share"), names(gz)),
              fill.scale = tm_scale_intervals(breaks = seq(0.5, 8.5, 1),
                                              values = "brewer.yl_or_rd"),
              fill.legend = tm_legend(title = sprintf("Years with >%d/day", THR))) +
  tm_basemap("Esri.WorldImagery")
tmap_save(pz, filename = file.path(OUTDIR, "risk_zones_webmap.html"), width = 1400, height = 1000)
msg("wrote risk_zones_webmap.html")

## ---- 8. static map of the presence probability ------------------------------
hxp <- cp[, .(p = mean(p)), by = grid_ID][, grid_ID := as.character(grid_ID)]
hxp[, r := frank(-p, ties.method = "min")]
K <- ceiling(0.10 * nrow(hxp))
gm <- merge(cg[, "grid_ID"], as.data.frame(hxp), by = "grid_ID")
gm <- st_transform(gm, 4326); gm$top <- gm$r <= K
bpu <- st_union(st_geometry(st_transform(bp, 4326)))
lab_ids <- as.character(ann$grid_ID)
labs <- gm[gm$grid_ID %in% lab_ids, ]
lc <- st_coordinates(suppressWarnings(st_centroid(st_geometry(labs))))
labs_df <- data.frame(x = lc[, 1], y = lc[, 2], grid_ID = labs$grid_ID)
pmap <- ggplot() +
  geom_sf(data = st_sf(geometry = bpu), fill = "grey95", colour = NA) +
  geom_sf(data = gm, aes(fill = p), colour = "white", linewidth = 0.08) +
  geom_sf(data = gm[gm$top, ], fill = NA, colour = "black", linewidth = 0.45) +
  geom_sf(data = st_sf(geometry = bpu), fill = NA, colour = "grey40", linewidth = 0.2) +
  geom_label(data = labs_df, aes(x, y, label = grid_ID), size = 2.4,
             label.padding = unit(0.1, "lines"), alpha = 0.85) +
  scale_fill_viridis_c(name = "Mean predicted\npresence probability",
                       option = "magma", direction = -1) +
  coord_sf(datum = NA) + theme_void(base_size = 11) +
  theme(legend.position = "right",
        plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(OUTDIR, "riskzones_ma_prob_static_DRAFT.png"), pmap,
       width = 8.5, height = 7.2, dpi = 200, bg = "white")
msg("wrote riskzones_ma_prob_static_DRAFT.png (top decile outlined; annotated cells labelled)")
msg("DONE")
