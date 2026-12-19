# Running the pipeline

This page describes how the authors ran the pipeline for the article, and how to repeat that run. It assumes that the inputs are in place (see [data-inputs.md](data-inputs.md)). The pipeline reads the raw input files listed there, not the four public data packages: those hold the observations the models use, for anyone who wants to examine or re-model them, but some inputs are not public, so the pipeline cannot be run from public data alone. Some scripts' printed output calls the authors' run "run 11".

## Time and hardware

The authors' run took about 35 and a half hours on a computer with 24 cores and 192 GB of memory:

- 19 hours for the models, the predictions, the forecasts, the figures and the scripts behind the article's numbers;
- 15 hours for the comparison of count models (the "ladder" of table S1);
- an hour and a half for the leave-future-out cross-validation.

That run started from the inputs and the data preparation of the authors' previous run. Downloading the inputs, ERA5-Land above all, takes additional time.

Memory is the constraint. Each yearly prediction surface loads the Mosquito Alert and BG trap models and the 20 m lattice. The authors' run built two yearly surfaces at once, beside other targets. Its R processes then held about 150 GB between them for a minute (a sum that counts shared memory more than once), and about 85 GB of the computer's memory were in use. With fewer targets built at once it needs less: the comparison of count models alone stays under 30 GB. On a computer with less memory, build the yearly surfaces one at a time, as the steps below do; the authors have not measured the memory of a run done that way. The pipeline keeps only the objects in use in memory (`memory = "transient"` in `_targets.R`) and limits the cores that a single target uses (`ncores = 8`).

## 1. Software

- **R 4.5.2**, with the package versions recorded in `renv.lock`. Install INLA first (next item): `renv::restore()` cannot fetch INLA and otherwise stops at it without installing anything. Then, from the project root, run `renv::restore()`. Every R session in the project may print that renv "was loaded from project library, but this project is configured to use renv 1.1.6"; the message is harmless.
- **INLA 24.12.11.** INLA is not on CRAN, and the instructions at [r-inla.org](https://www.r-inla.org/download-install) install its current version, not this one. The authors used the build for macOS on Apple silicon, which r-inla.org offers for R 4.4 only (it works under R 4.5); download it and install the file:

  ```r
  url <- "https://inla.r-inla-download.org/R/stable/bin/macosx/big-sur-arm64/contrib/4.4/INLA_24.12.11.tgz"
  download.file(url, f <- tempfile(fileext = ".tgz"), mode = "wb")
  install.packages(f, repos = NULL, type = "binary")
  ```

  The `md5sum.txt` file in the same folder of r-inla.org gives its checksum. On other systems take version 24.12.11 from the matching folder. The source package installs on macOS but lacks the compiled solver, and fails at the first fit.
- **CmdStan 2.36.0.** The BG trap model is fitted with Stan through `brms` (2.22.0) and `cmdstanr` (0.8.1). Install it with `cmdstanr::install_cmdstan(version = "2.36.0")`: without the version the newest CmdStan is installed, and `cmdstanr` uses the newest one it finds in `~/.cmdstan`. A C++ compiler is needed (on macOS, the Xcode command-line tools).
- **Python 3**, with `cdsapi`, `xarray`, `pandas`, `cfgrib` and `eccodes`, as the first `python` on the path. The pipeline calls it on every build (the target `era5_hourly_wrangle` runs `scripts/wrangle_era5.py`), not only for the downloads: the script skips the months already processed, but with only the downloaded weather files it needs these packages, and without `python` the target completes with no weather processed. The downloads need an account at the Copernicus Climate Data Store, with its key in `~/.cdsapirc`.

## 2. Settings that repeat the article

| Setting | Value for the article | What it does |
|---|---|---|
| As-of date | 28 November 2026, in `make_end_date()` in `R/parameters.R` | The last day of data used. Leave `PIPELINE_MODE` unset: `PIPELINE_MODE=LIVE` replaces the date with today's |
| `ERA5_FREEZE=1` and `NOWCAST_FREEZE_INPUTS=1` | Set both, for every targets command | The download targets use the files already in `data/` instead of fetching new copies. A fresh store without them downloads the public inputs again, and newer versions of some of them would change the results. The variables enter the commands of the download targets, so set them for `tar_outdated()` and the other targets functions too: without them about 40 targets, the three models among them, read as outdated |
| `TARGETS_PRED_NDRAWS_CITYWIDE`, `TARGETS_PRED_NDRAWS_BARRIS`, `TARGETS_PRED_SUBSAMPLE_CITYWIDE` | Leave unset | The defaults (250 posterior draws; 20,000 lattice points a day for the citywide series) are the article's |
| `FRESHNESS_SKIP` | Leave unset | The first target, `data_freshness`, stops the run when an input ends too long before the as-of date |
| `NOWCAST_ARTICLE_PLOTS` | A folder of your own, set for every targets command | The folder the figures are written to, by the targets and by the figure scripts (`path_to_article_plots` in `R/parameters.R`). Without the variable it is the authors' folder. The value enters the targets that write figures: with another value they read as outdated, and the models do not |

The pipeline runs with `error = "continue"`: a target that fails does not stop the others. After every step, `targets::tar_errored()` should return nothing.

## 3. The steps, in the order the authors ran them

All commands run from the project root.

**1. The three models.**

```r
targets::tar_make(names = c("ST_MODEL_MAIN", "MA_MODEL_MAIN", "BG_MODEL_MAIN"))
```

This builds the smart-trap model, the Mosquito Alert model and the BG trap model, and everything they need. It takes about 20 minutes on the authors' machine once the inputs are in place.

From an empty store the first `tar_make()` reports six errors, in the targets `bcn_weather_daily_filename` and `bcn_weather_*_filename`: they declare the weather tables `data/bcn_weather_daily.Rds` and `data/bcn_weather_lags_*.Rds` as files that must exist, and other targets write those files later in the same build. Run the same `tar_make()` again: it rebuilds those twelve targets in seconds, rewrites the same bytes and rebuilds nothing else. The same happens after the weather record is extended.

Then check the BG trap model's convergence: R-hat at most 1.02 and bulk effective sample size at least 400 on its main terms, and no divergent transitions. `summary(targets::tar_read(BG_MODEL_MAIN))` shows all three. (Check 10 of `scripts/pipeline_run_checks.R` applies the same rule, but that script runs its checks in order and needs the whole run.)

**2. The predictions**, in three groups:

- *The daily series* (targets whose names start with `predictions_ma_bg_dates_`) run in parallel, one year per worker:

  ```r
  Sys.setenv(TARGETS_FUTURE_WORKERS = "4")
  targets::tar_make_future(names = tidyselect::starts_with("predictions_ma_bg_dates_"), workers = 4)
  ```

  The worker count has to be given both ways: `_targets.R` sets up the workers from the environment variable.
- *The yearly 20 m surfaces* (`bg_year_preds_y2018` to `bg_year_preds_y2025`) and the shared draws of the 5 m surface (`superhi_context`) are built one at a time, with `targets::tar_make()`. The 5 m surface itself is drawn by `scripts/run_superhires_sants.R` (step 6).
- *The maps and the comparison with the risk zones* can run in parallel again, with four workers.

If a parallel run stops making progress, with its workers idle, stop it and finish the remaining targets with `targets::tar_make()`. Finished targets are kept.

**3. The two forecast evaluations.** They are run as scripts once the models exist. The pipeline reads their results and warns when they are older than the models.

```sh
Rscript scripts/run_seasonal_eval_sweep.R
FVBE_STEP=day FVBE_NDRAWS=100 Rscript scripts/run_forecast_vs_best_estimate.R
```

They need the 6-hourly seasonal forecasts of every issue month they score. Download them first, one issue at a time, for example:

```sh
SEASONAL_INIT_YEAR=2026 SEASONAL_INIT_MONTH=5 python scripts/seasonal_6h_download.py
```

The first script scores issues of January, March, May, July and September; the second scores issues of February, April, June and August. A missing file is skipped with a message in the log, not an error, so read the logs.

Three scripts then separate the sources of the forecast errors. The first refits the models again and takes about two hours; the others take minutes. They read the store and the files above and change nothing in it:

```sh
Rscript scripts/run_forecast_error_arms.R
Rscript scripts/forecast_error_sources.R
Rscript scripts/weather_forecast_vs_observed.R
```

**4. The rest of the pipeline**, except the model comparison:

```r
targets::tar_make()
```

**5. The comparison of count models**, last:

```sh
nice -4 Rscript scripts/loo_ladder.R
```

It refits the BG trap model for every observation that approximate leave-one-out cross-validation cannot handle, which takes most of a day. The script stops if any rung of the comparison failed. A comparison table read from a store in which a rung failed would be the previous run's.

If step 4 ran first, `targets::tar_make()` will already have built the comparison inside the pipeline. That gives the same table, but without the script's check, so confirm that `targets::tar_errored()` is empty.

**6. The tables and numbers.** Run the scripts listed in [article-map.md](article-map.md), for example:

```sh
Rscript scripts/article_numbers.R 11
Rscript scripts/refresh_zone_notes.R
Rscript scripts/aspb_zone_context.R
Rscript scripts/landcover_table.R
Rscript scripts/run_superhires_sants.R
```

**7. The tests and the checks.**

```sh
Rscript tests/testthat.R
NOWCAST_RUN_LAUNCH="<date and time the run started, YYYY-mm-dd HH:MM:SS>" Rscript scripts/pipeline_run_checks.R
```

The checks were fixed by the authors before their run. Checks 8, 12, 16 and 18 read the logs of the authors' own launcher; elsewhere they fail for lack of those logs, which says nothing about the results.

## 4. How close a repeated run should come

The code fixes its random seeds. Even so, a repeated run differs from the article in the last digits of some numbers, even on the same machine with the same versions: INLA fits its models on several threads, and a multithreaded fit is not reproducible to the last digit. A run of the three models from an empty store on the authors' machine rebuilt identical data and gave fits that differ from the article's in the third significant digit; the BG trap model, which inherits these small differences, stays within three Monte Carlo standard errors on every term. Other hardware, or other versions of the linear-algebra libraries, INLA or Stan, can add to these differences.

## 5. Downloading the public inputs

| Input | Command |
|---|---|
| ERA5-Land, hourly | Built by the target `era5_hourly_download` (which calls `scripts/era5_download.py`), then `scripts/wrangle_era5.py`. Check the result with `python scripts/verify_era5_hours.py` |
| SEAS5, 6-hourly | `scripts/seasonal_6h_download.py` (one issue per call, as above). `scripts/seasonal_hindcast_download.py` fetches the hindcasts |
| SEAS5, daily, latest issue | `scripts/seasonal_download.py`, then `scripts/wrangle_seasonal.py` |
| Mosquito Alert public dataset and sampling effort | Targets `refresh_malert_reports_zenodo_file` and `refresh_trs_daily_file`, when `NOWCAST_FREEZE_INPUTS` is not set |
