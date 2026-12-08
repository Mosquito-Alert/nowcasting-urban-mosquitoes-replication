# Inputs of the pipeline

The pipeline reads its inputs from `data/` (and credentials from `auth/`), with the paths given below. Only three small files are part of this repository: `data/barri_table.Rds` (the 73 neighbourhoods of Barcelona and their districts), `data/smart_trap_locations.csv` (the positions of the smart traps, read for the map of the data sources and the table of geographic coverage) and `data/analysis_flow_simplified.gv` (the diagram of the analysis).

The inputs fall into four groups: public sources that can be downloaded again, restricted data whose model-ready form the authors have released, restricted data that is not released, and prepared files that no code in this repository builds.

The pipeline cannot be run without the inputs of the last three groups. A reader who does not have them needs no credential and no request to anyone: the README says under "What can be reproduced" what can be done with public material alone, and the four released datasets of section 2 hold the observations that the models use.

## 1. Public sources

| Input | Where the pipeline expects it | Source | How it is obtained |
|---|---|---|---|
| Hourly weather, ERA5-Land reanalysis | `data/era5_hourly/`, then `data/era5_hourly_processed/` | Copernicus Climate Data Store, dataset `reanalysis-era5-land` | `scripts/era5_download.py` (target `era5_hourly_download`), `scripts/wrangle_era5.py`, checked by `scripts/verify_era5_hours.py` |
| Seasonal forecasts, ECMWF SEAS5 (system 51), 6-hourly | `data/seasonal/6h/` | Copernicus Climate Data Store, dataset `seasonal-original-single-levels` | `scripts/seasonal_6h_download.py`, `scripts/seasonal_hindcast_download.py`, `scripts/seasonal_download.py`, then `scripts/wrangle_seasonal.py` |
| Land cover, Urban Atlas 2018 and 2021 | `data/raw/landcover/CLC_UA_2018/`, `data/raw/landcover/CLC_UA_2021/` | Copernicus Land Monitoring Service | Downloaded by hand as the service's packages for Barcelona |
| Income, population and inequality by census section | `data/raw/demography/30896.csv`, `30904.csv`, `37686.csv` | INE, *Atlas de distribución de renta de los hogares* | Downloaded by hand |
| Census sections of Barcelona | `data/raw/demography/2020_10_TAULA_MAP_SCENSAL.csv` | Ajuntament de Barcelona, open data | Downloaded by hand |
| Administrative units of Barcelona | `data/raw/cartography/BCN_UNITATS_ADM/0301100100_UNITATS_ADM_POLIGONS.json` | Ajuntament de Barcelona, open cartography | Downloaded by hand |
| Mosquito Alert public report dataset | `data/proc/malert_reports_zenodo.Rds` | Zenodo, [10.5281/zenodo.597466](https://doi.org/10.5281/zenodo.597466) | Target `refresh_malert_reports_zenodo_file` |
| Mosquito Alert sampling effort, version v2026.12.03 | `data/proc/zenodo_trs_v2/`, `data/proc/trs_daily_zenodo_v2.Rds` | Zenodo, [10.5281/zenodo.24769323](https://doi.org/10.5281/zenodo.24769323) | Target `refresh_trs_daily_file` |

The weather downloads need an account at the Copernicus Climate Data Store and its key in `~/.cdsapirc`.

The pipeline writes its own weather tables next to these (`data/bcn_weather_daily.Rds` and the `data/bcn_weather_lags_*.Rds` files). They are products, not inputs.

## 2. Restricted data released in model-ready form

The raw data in this category cannot be published. The observations that the models use are released as four datasets, built from the pipeline's data by the scripts named in the last column.

| Raw input | Where the pipeline expects it | Why it is restricted | Released as | Built by |
|---|---|---|---|---|
| Extract of Mosquito Alert reports from the project's internal interface | `data/proc/malert_reports_api.csv` | It holds participant identifiers, and reports more recent than the public dataset | Mosquito Alert presence records, [10.5281/zenodo.24568484](https://doi.org/10.5281/zenodo.24568484) | `scripts/make_ma_open_presences.R` |
| Field workbooks of the BG-Sentinel trapping | `data/raw/bg_trap_data/` | Exact trap locations, some of them on private property | BG trap collections, [10.5281/zenodo.24568626](https://doi.org/10.5281/zenodo.24568626) | `scripts/make_bg_open_data.R` |
| Smart-trap events | `data/smart_trap_events.Rds` | Obtained from the operator's platform with a key | Smart-trap hourly detections, [10.5281/zenodo.24568716](https://doi.org/10.5281/zenodo.24568716) | `scripts/make_st_open_data.R` |
| Risk-zone layers of the Barcelona Public Health Agency | `data/aspb_risk_zones/` | The agency allows the outlines and years to be published, not the other attributes | Risk zones, [10.5281/zenodo.24568691](https://doi.org/10.5281/zenodo.24568691) | `scripts/make_aspb_open_zones.R` |

The released tables carry, for each observation, the covariates that the models take from the restricted layers (for example the distance to the nearest private green space), so the observations can be analysed without those layers.

## 3. Restricted data that is not released

| Input | Where the pipeline expects it | Owner | Role |
|---|---|---|---|
| Layer of private green spaces | `data/raw/private/NDVI_privat.shp`, with the shapefile's companion files (`.dbf`, `.prj`, `.shx` and the others) in the same folder | Barcelona Public Health Agency. It is the city's vegetation-cover layer cut to private plots | The distance to the nearest private green space is a covariate of the Mosquito Alert model, at the observations and at every point of the prediction lattices |
| Records of storm drains with mosquito activity | `data/raw/aspb_drain_data/revisions_items_2019_2025_per_data.xlsx`, `data/drain_locations.Rds`, `data/drains_table_yearly.Rds`, `data/drains_yearly_all.Rds` | Barcelona Public Health Agency | Covariates of the model of sampling effort |

## 4. Prepared files that no code here builds

The pipeline reads these files as they are. They were prepared by the authors outside this pipeline and are not included in this release.

| File | What it is |
|---|---|
| `data/car_grid.Rds` | The lattice of 400 m hexagons on which the Mosquito Alert model has its spatial effect (1,837 cells) |
| `data/bcn_cells.Rds` | The 0.025-degree sampling-effort cells that cover the city |
| `data/barcelona_prediction_points_lc_sf_df_20mx20m.Rds`, `data/barcelona_prediction_points_lc_sf_df_100m.Rds` | The prediction lattices at 20 m and 100 m, with land cover and census joins |
| `data/asdm_main_model_from_citsci_spatial_bias.Rds` | The fitted model of sampling effort |
| `data/bg_trap_data.Rds`, `data/smart_trap_data.Rds` | Earlier daily tables of the two trap networks, still read by one target and by the check of input dates |
| `data/proc/propensity_by_tenure_article.csv` | The table behind the figure of reporting propensity, read by `scripts/make_propensity_figure.R` |
| `data/raw/cartography/cemetaries.geojson` | Outlines of cemeteries, read by `scripts/refresh_zone_notes.R` when it describes the high-risk cells |

One more prepared file does have its code here. The 5 m lattice of a neighbourhood, `data/proc/barri<NN>_prediction_points_lc_sf_df_superhi.Rds`, is made by `make_superhi_lattice_files()` (target `superhi_lattice_files`). The target is switched off by default; `_targets.R` explains how to switch it on.

## 5. Files that scripts make and the pipeline reads

Two long evaluations are run as scripts once the models exist. The pipeline reads their results and warns when they are older than the models.

| File | Made by |
|---|---|
| `data/seasonal/seasonal_eval_sweep.Rds` | `scripts/run_seasonal_eval_sweep.R` |
| `data/seasonal/forecast_vs_best_estimate.Rds` | `scripts/run_forecast_vs_best_estimate.R` |

## 6. Credentials

| What | Where the code looks for it |
|---|---|
| Key for the Copernicus Climate Data Store | `~/.cdsapirc` |
| Key for the smart-trap platform (only for those who have an account with the platform's operator) | `auth/senscape_api_key.txt` |

The key for the smart-trap platform serves one purpose, downloading the raw smart-trap events again, and only those who run the trap network have one. A reader without it does not need it: the detections that the models use are in the released smart-trap dataset (section 2).

The folder `auth/` is never part of the repository.
