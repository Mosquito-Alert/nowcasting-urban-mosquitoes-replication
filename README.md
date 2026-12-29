# Nowcasting urban vector mosquitoes: replication code

This repository holds the code for the article

> Palmer, J.R.B., Eritja, R., Sanpera-Calbet, I., Montalvo, T., Encarnação, J., Michaelakis, A., Molina, I. and Bartumeus, F. *Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making.* Preprint, bioRxiv, 2026. https://doi.org/10.64898/2026.12.19.775505

The article estimates the activity and abundance of the Asian tiger mosquito (*Aedes albopictus*) across Barcelona, day by day and on a 20 m lattice, from three sources of surveillance data: Internet-connected smart traps, citizen-science reports sent through [Mosquito Alert](https://www.mosquitoalert.com), and conventional BG-Sentinel adult traps. Three Bayesian models are fitted in a chain, each feeding the next:

1. a model of the smart traps' hourly detections, which gives a citywide daily signal of mosquito activity;
2. a model of the Mosquito Alert reports, as presences against pseudoabsences drawn in proportion to sampling effort, which gives the spatial pattern;
3. a model of the BG trap counts, which puts the result on the scale of mosquitoes caught per trap and day.

The pipeline code contained in this repository prepares the data, fits the models, makes prediction surfaces, retrospective series, nowcasts, and seasonal forecasts, and produces the figures, tables and numbers used in the article.

## Repository organization

| Path | Contents |
|---|---|
| `_targets.R` | The pipeline, written with the R package [targets](https://docs.ropensci.org/targets/) |
| `R/` | The functions the pipeline calls |
| `scripts/` | Steps run outside the pipeline: the weather downloads, two long evaluations whose results the pipeline reads, the scripts behind tables and numbers quoted in the article, and the builders of the open datasets |
| `tests/` | Tests of the functions. Run them with `Rscript tests/testthat.R` |
| `docs/` | [Where each figure, table and number comes from](docs/article-map.md), [the inputs](docs/data-inputs.md), and [how the pipeline is run](docs/running.md) |
| `data/` | Three small input files. The other inputs belong here too but are not part of the repository |
| `notes/` | Where the scripts write their tables; three small reference files that scripts read are included |
| `renv.lock` | The versions of the R packages |

## What can be reproduced

Some inputs cannot be published, so the pipeline cannot be run from start to finish with public data alone.

| | Public | Not public |
|---|---|---|
| Observations | The Mosquito Alert reports, the BG trap collections, the smart-trap detections and the risk zones of the Barcelona Public Health Agency, as the models use them (four datasets, listed below) | The exact locations of the BG traps, the raw extract of reports, and the names and codes of the risk zones |
| Covariates | Weather (ERA5-Land, SEAS5), land cover (Urban Atlas), census data, Mosquito Alert sampling effort | The agency's layer of private green spaces and its records of storm drains |
| Prepared files | Three small files in `data/` | The prediction lattices and a few other files that the pipeline reads but that no code here builds |

[docs/data-inputs.md](docs/data-inputs.md) lists every input, where it comes from and where the pipeline expects it. With all inputs in place, the pipeline produces the article's results. The authors are repeating their run from a fresh copy of this repository and will report the outcome here.

### For readers without the restricted inputs

The pipeline needs the restricted inputs, so without them it cannot be run. No credential or request is needed for what follows, which uses public material only:

- read every step of the analysis, from the inputs to each figure, table and number of the article ([docs/article-map.md](docs/article-map.md));
- run the tests (`Rscript tests/testthat.R`): they exercise the functions on small made-up data and need none of the inputs;
- download the public inputs with the scripts provided;
- analyse the four datasets below. They hold every observation the models use, with the covariates that the models take from the restricted layers, so the observations can be studied and modelled without those layers.

## Data

| Dataset | DOI |
|---|---|
| Mosquito Alert presence records of *Aedes albopictus*, Barcelona, 2018-2026 | [10.5281/zenodo.24568484](https://doi.org/10.5281/zenodo.24568484) |
| BG-Sentinel trap collections of *Aedes albopictus* females, Barcelona, 2018-2025 | [10.5281/zenodo.24568626](https://doi.org/10.5281/zenodo.24568626) |
| Smart-trap hourly detections of female *Aedes* mosquitoes, Barcelona, 2020-2026 | [10.5281/zenodo.24568716](https://doi.org/10.5281/zenodo.24568716) |
| Mosquito risk zones designated by the Barcelona Public Health Agency (ASPB), 2019-2026 | [10.5281/zenodo.24568691](https://doi.org/10.5281/zenodo.24568691) |
| Mosquito Alert sampling effort, version v2026.12.03 | [10.5281/zenodo.24769323](https://doi.org/10.5281/zenodo.24769323) |

The first four were built from the pipeline's data by `scripts/make_ma_open_presences.R`, `scripts/make_bg_open_data.R`, `scripts/make_st_open_data.R` and `scripts/make_aspb_open_zones.R`.

## Running it

[docs/running.md](docs/running.md) describes the order of the steps, the settings and the hardware. In short: restore the R packages, put the inputs in `data/`, build the pipeline with `targets`, run the two evaluation scripts when the models exist, and finish with the scripts for the tables.

## Where outputs go

- **Figures.** The figure targets write PNG files to the folder named by `path_to_article_plots` in `R/parameters.R`: the folder that the environment variable `NOWCAST_ARTICLE_PLOTS` names or, without it, `~/research/nowcasting-mosquitoes-article/images/`. Set the variable or create that folder. A change of folder makes `targets` rebuild the figures, not the models.
- **Tables and numbers.** The scripts write to `notes/`.
- **Data products.** Intermediate files are written under `data/`, and the pipeline's own store is `_targets/`.

## Glossary

| Term in the code | Meaning |
|---|---|
| run 11, run 10 (in printed output) | Runs of the pipeline by the authors. Run 11 was their first complete run with the models of the article, on data to 5 September 2026; the article's results come from a later run of the same models on data to 28 November 2026. Where a script prints "run 11", read "this run". A few scripts print beside it the values of run 10, the run before, when its files are present (see [docs/article-map.md](docs/article-map.md)) |
| item 77, item 67f, item 47, laptop trial (in printed output) | Numbered requests in the authors' working notes, and their own tests before the full run. Each script is described by what it computes |
| MA, `malert` | Mosquito Alert |
| ST, `sts` | Smart traps |
| BG | BG-Sentinel adult mosquito traps |
| ASPB | Agència de Salut Pública de Barcelona, the Barcelona Public Health Agency |
| barri | Neighbourhood (Barcelona has 73) |
| `M10`, `MA_MODEL_MAIN` | The Mosquito Alert model. `M10` is its historical name |
| eta | The linear predictor of the Mosquito Alert model, which the BG trap model takes as a covariate |
| `trs`, sampling effort | Mosquito Alert's daily estimate of sampling effort in each 0.025-degree cell |
| `asdm` | The fitted model of sampling effort across the city, from which pseudoabsences are drawn |
| `car_grid` | The lattice of 400 m hexagons on which the Mosquito Alert model has its spatial effect |
| superhires | The 5 m prediction surface of one neighbourhood |
| LFO | Leave-future-out cross-validation |
| sweep | The evaluation of presence forecasts by lead time (`scripts/run_seasonal_eval_sweep.R`) |
| backtest, FVBE | The forecasts issued for past seasons, compared with the best estimate (`scripts/run_forecast_vs_best_estimate.R`) |
| as issued | Refitted with only the data that existed at a past date |

## Software

- R 4.5.2 and the packages of `renv.lock` (`renv::restore()`).
- INLA 24.12.11, installed from [r-inla.org](https://www.r-inla.org): it is not on CRAN.
- CmdStan 2.36.0, for the BG trap model, through `cmdstanr` 0.8.1 (and `brms` 2.22.0).
- For the download scripts: Python 3 with `cdsapi`, `xarray`, `pandas`, `cfgrib` and `eccodes`, and an account at the Copernicus Climate Data Store.

## Use of AI tools

Anthropic's Claude large language models were used, under the direction and supervision of the authors, as an assistant for writing and reviewing the code in this repository and for verification checks on data-processing steps. All analyses, results and conclusions were specified, reviewed and verified by the authors, who take full responsibility for them.

## Licence and citation

The code is released under the GNU General Public License, version 3 (see `LICENSE`).

If you use it, please cite the article and this code:

Palmer, J.R.B. (2026). Replication code for "Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making" (version 1.1.0). Zenodo. https://doi.org/10.5281/zenodo.24609857

That DOI always leads to the latest version. The article cites version 1.0.0, https://doi.org/10.5281/zenodo.24609858.

`CITATION.cff` has both.

## Versions

- 1.1.0 (December 2026). Nine scripts have new names that say what they compute, and so do the files they write. The comments that described only some of a function's arguments now describe all of them. The code that computes the results is unchanged. The release notes list the old and new names.
- 1.0.0 (December 2026). The code as cited in the article.

## Contact

John R.B. Palmer, Universitat Pompeu Fabra.
