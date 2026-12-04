# Where the article's figures, tables and numbers come from

Each figure and table of the article is listed with the pipeline target or the script that makes it. Figure and table numbers are those of the submitted manuscript; the label is the one used in the manuscript's source and does not change.

A *target* is built by the pipeline (`_targets.R`). A *script* is run by hand from the project root after the targets it reads exist. Figure targets write to the folder named by `path_to_article_plots` (see the README); scripts write tables to `notes/`.

## Figures of the main text

| Figure | Label | Image file | Made by |
|---|---|---|---|
| 1 | `fig:all_sources_time_series_raw_adjusted_2020` | `raw_comparison_time_series_all_daily_rollmean7d.png` | target `raw_comparison_plots` |
| 2 | `fig:scatter_comparisons4` | `bcn_map_all_sources_used_in_models.png` | target `plot_bcn_map_all_sources_used_in_models` |
| 2 | | `raw_comparisons_ma_bg.png`, `raw_comparisons_bg_st.png`, `raw_comparisons_ma_st.png` | target `raw_comparison_plots` |
| 3 | `fig:st-effects` | `st_model_effects_panel.png` | target `st_model_effects_panel` |
| 4 | `fig:ma_model_CEs` | `ma_model_main_fixed_effects.png` | target `ma_model_main_fixed_effects` |
| 5 | `fig:bg_model_ma_CEs` | `bg_model_main_CEs_full.png` | target `bg_model_main_CEs_full` |
| 6 | `fig:bcn_prediction_maps` | `map_bg_year_preds_bg_means_2025.png` | target `map_bg_year_preds_bg_means` |
| 7 | `fig:rolling_window_2_preds_barris` | `rolling_window_2_preds_barris.png` | target `rolling_window_2_preds_barris` |
| 8 | `fig:forecast_vs_best_estimate_ma` | `forecast_vs_best_estimate_ma.png` | target `forecast_vs_best_estimate_ma_fig`, from the file that `scripts/run_forecast_vs_best_estimate.R` makes |
| 9 | `fig:seasonal_outlook_2026` | `seasonal_outlook_2026_multi_init.png` | target `seasonal_outlook_2026_multi_init_fig` |
| 10 | `fig:high_polys` | `high_polys_credible_labeled.png` | `scripts/make_high_polys_labeled_map.R`, with the letters of `notes/highpolys_letters.csv` |

## Supplementary figures

| Figure | Label | Image file | Made by |
|---|---|---|---|
| S1 | `fig:analysis_flow_simplified` | `analysis_flow_simplified.png` | target `analysis_flow_simplified`, from `data/analysis_flow_simplified.gv` |
| S2 | `fig:ma_model_landcover_RIs` | `ma_model_main_landcover_RIs.png` | target `ma_model_main_landcover_RIs_all` |
| S3 | `fig:superhires_sants` | `superhires_sants_2025-09-26.png` | `scripts/run_superhires_sants.R` |
| S4 | `fig:source_coverage_landcover` | `source_coverage_landcover.png` | target `source_coverage_landcover` |
| S5 | `fig:rolling_window_2_preds_citywide` | `rolling_window_2_preds_citywide.png` | target `rolling_window_2_preds_citywide` |
| S6 | `fig:detections_vs_predictions` | `detections_vs_predictions.png` | target `detections_vs_predictions_fig` |
| S7 | `fig:forecast_vs_best_estimate_bg` | `forecast_vs_best_estimate_bg.png` | target `forecast_vs_best_estimate_bg_fig`, from the file that `scripts/run_forecast_vs_best_estimate.R` makes |
| S8 | `fig:forecast_errors` | `forecast_errors_by_cutoff.png` | target `forecast_errors_fig` |
| S9 | `fig:seasonal_skill` | `seasonal_skill_panels.png` | target `seasonal_skill_panels_fig`, from the file that `scripts/run_seasonal_eval_sweep.R` makes |
| S10 | `fig:high_polys_all` | `high_polys_all_credible_hatched.png` | `scripts/make_high_polys_labeled_map.R` |
| S11 | `fig:riskzone_progression` | `riskzone_progression.png` | target `riskzone_progression` |
| S12 | `fig:risk_zone_comparison_2024` | `risk_zone_comparison_2024.png` | target `risk_zone_comparison_2024` |
| S13 | `fig:risk_zone_comparison_all_years` | `risk_zone_comparison_all_years.png` | target `risk_zone_comparison_all_years` |
| S14 | `fig-aspb-gradient` | `aspb_distance_gradient.png` | target `aspb_distance_gradient` |
| S15 | `fig:propensity_cells` | `propensity_by_tenure.png` | `scripts/make_propensity_figure.R` |
| S15 | | `map_asdm_sampling_effort_total.png` | target `map_asdm_sampling_effort_total` |
| S16 | `fig:bcn_landcover_map` | `bcn_landcover_map_editions.png` | target `bcn_landcover_map_editions` |
| S17 | `fig:ma_effort_robustness_ri` | `ma_effort_robustness_ri_comparison.png` | target `ma_effort_robustness_fig` |
| S18 | `fig:ma_dedup_ri_comparison` | `ma_dedup_ri_comparison.png` | target `ma_dedup_ri_comparison` |
| S19 | `fig:ma_riskmap_fragility` | `ma_riskmap_fragility.png` | target `ma_riskmap_fragility_fig` |
| S20 | `fig:source_coverage_continuous` | `source_coverage_continuous.png` | target `source_coverage_continuous` |
| S21 | `fig:ma-inla-lfocv` | `ma_inla_lfo_cv.png` | target `ma_inla_lfo_cv_fig` |
| S22 | `fig:bg-lfo-cv-skill-by-lead` | `bg_lfo_cv_skill_by_lead.png` | target `bg_lfo_cv_skill_fig` |
| S23 | `fig:grid_ri_boxplots` | `grid_ri_boxplots.png` | target `grid_ri_boxplots` |
| S24 | `fig:ma_split_half_stability` | `ma_split_half_stability.png` | target `ma_split_half_fig` |
| S25 | `fig:map_bg_year_preds_snr_2024` | `map_bg_year_preds_snr_2025.png` | target `map_bg_year_preds_snr` |

## Tables

The tables of the manuscript were typed from the outputs named here.

| Table | Label | Made by | Output |
|---|---|---|---|
| S1 | `tab:bg_model_comparison` | target `bg_eta_model_comparison`, built by the ladder step `scripts/loo_ladder.R` | the target |
| S2 | `tab:season_size` | `scripts/season_size_hindsight.R` | `notes/season_size_hindsight.md` and `.csv` |
| S3 | `tab:season_onset_raw_traps` | `scripts/season_onset_raw_traps.R` | `notes/season_onset_raw_traps.md` |
| S4 | `tab:forecast_errors` | targets `forecast_errors` and `forecast_errors_notes` | `notes/forecast_errors.md` |
| S5 | `tab:highpoly_context` | `scripts/refresh_zone_notes.R` | `notes/high_polys_qualitative.md` |
| S6 | `tab:landcover_table` | `scripts/landcover_table.R` | `notes/landcover_table.csv` |
| S7 | `tab:source_coverage_geographic` | target `source_geographic_coverage` | the target |
| S8 | `tab:source_coverage_landcover_group` | target `source_coverage_summary` | the target |
| S9 | `tab:source_coverage_continuous` | target `source_coverage_summary` | the target |

## Numbers quoted in the text

| Topic | Made by | Output |
|---|---|---|
| Counts of observations, model coefficients and variance components, peaks of the series, prediction caps, and most other numbers of Results and Methods | `scripts/run11_article_numbers.R 11` | printed, and several `notes/run11_*.csv` files |
| Fit of the BG trap model to zero catches, calibration by year, the prediction cap | `scripts/run11_zero_check.R` | `notes/run11_zero_check.md` |
| Season dates and their sensitivity to the threshold | targets `seasonal_boundary_citywide` and `seasonal_boundary_citywide_notes` | `notes/seasonal_boundary_citywide.md` |
| Year levels of the two retrospective series | targets `BG_MODEL_YEAR_EFFECTS` and `bg_year_levels`; `scripts/hindsight_series_numbers.R` | `notes/hindsight_series_numbers.md` |
| Forecast errors in magnitude and timing | targets `forecast_errors` and `forecast_errors_notes` | `notes/forecast_errors.md` and four `.csv` files |
| Sources of the forecast errors: the weather forecast, the refit models and the BG trap model; the season in progress over the days observed | `scripts/run_forecast_error_arms.R`, then `scripts/forecast_error_sources.R` | `notes/forecast_error_sources.md` and two `.csv` files |
| Seasonal weather forecasts beside the weather that occurred (hot days, humidity, July 2026) | `scripts/weather_forecast_vs_observed.R` | `notes/weather_forecast_vs_observed.md` and `.csv` |
| Comparison with the agency's risk zones | target `aspb_zone_overlap`; `scripts/refresh_zone_notes.R`; `scripts/aspb_zone_context.R` | `notes/aspb_zone_overlap*.csv`, `notes/aspb_zone_cell_association.csv`, `notes/aspb_zone_landcover_by_band.csv` |
| The high-risk cells and their context | `scripts/refresh_zone_notes.R` | `notes/hex_context.csv`, `notes/high_polys_qualitative.md` |
| Cells above the mean of the municipal cells | `scripts/gate_municipal_mean_run11.R` | `notes/gate_municipal_mean_run11.csv` |
| Stability of the top cells when reports are collapsed by participant | target `ma_dedup_riskzone_table` | `notes/riskzone_dedup_stability.csv` |
| Robustness to app releases | `scripts/app_era_sensitivity.R` | `notes/app_era_sensitivity.md` |
| Hurdle forms of the count model, and the split of the predictor into its temporal and spatial parts | `scripts/bg_offseason_run11_extras.R`, which runs `scripts/bg_offseason_candidates.R` | `notes/run11_hurdle_check/`, `notes/run11_split_check/` |
| Trapping-effort curve without the longest deployments | `scripts/bg_effort_tail_refit_run11.R` | `notes/bg_effort_tail_refit_run11.csv` |
| Where the prediction cap binds | `scripts/clamp_top1pct_junoct_run11.R`, `scripts/item77_quick_run11.R` | `notes/clamp_top1pct_junoct_run11.md`, `notes/item77_quick_run11.md` |
| Ranks of the three neighbourhoods without the cap | `scripts/barri_reordering_unclamped_run11.R` | `notes/barri_reordering_unclamped_run11.md` |
| Temperature response of the smart-trap model | `scripts/item77_quick_run11.R` | `notes/item77_quick_run11.md` |

Three things to know about these scripts.

- `scripts/run11_article_numbers.R` ends with two sections that compare run 11 with the authors' earlier run. They need that run's store; without it each prints an error and the script carries on.
- `scripts/gate_municipal_mean_run11.R` prints the earlier run's values beside the new ones; they are in `notes/gate_municipal_mean_run10.csv`, which is part of this repository.
- `scripts/propose_highpoly_letters.R` proposes which high-risk cells to label in Fig. 10. The choice made for the article is in `notes/highpolys_letters.csv`.
