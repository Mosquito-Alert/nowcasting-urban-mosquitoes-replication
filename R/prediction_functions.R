# prediction_functions.R
#
# Prediction and post-processing functions: they generate predictions from the
# fitted models, aggregate them, and prepare outputs for analysis and figures.

# Prediction functions

#' Generate daily smart trap predictions across all traps
#' @param sts_daily_D Observed smart trap data with lagged features
#' @param Msts brmsfit object for the smart trap model
#' @param start_date,end_date Date range to predict
#' @param bcn_weather_daily,bcn_weather_lags_14d,bcn_weather_ppt_lags Weather covariate tables
#' @return Tibble with observed and imputed smart trap counts plus prediction SEs
make_sts_daily_preds = function(sts_daily_D, Msts, start_date, end_date, bcn_weather_daily, bcn_weather_lags_14d, bcn_weather_ppt_lags){

sts_daily_preds = expand.grid(date = seq.Date(from=start_date, to=end_date, by="day"), trap_ID = unique(sts_daily_D$trap_ID)) %>% mutate(trap_ID = as.character(trap_ID)) %>% left_join(bcn_weather_daily) %>% left_join(bcn_weather_lags_14d %>% dplyr::select(date, meanHRM14 = meanHRM, meanTM14 = meanTM)) %>% left_join(bcn_weather_ppt_lags %>% dplyr::select(date, PPT_30d)) %>% left_join(sts_daily_D %>% dplyr::select(trap_ID, date, mean_14d_st_count_last_week, st_count = count)) %>% mutate(year = year(date), trap_year = paste0(trap_ID, year), pulses = 48, sea_days = yday(date)) %>% dplyr::select(date, trap_ID, mean_14d_st_count_last_week, st_count, meanHRM14, maxTX, pulses, sea_days, trap_year ) %>% mutate(nday = as.integer(date - as_date("2018-01-01")))

new_preds = tryCatch(
  predict(Msts, newdata = sts_daily_preds, allow_new_levels = TRUE),
  error = function(e) {
    # Daily path: the hourly smart-trap model (brms or INLA) cannot be
    # predicted on this daily grid (it lacks the hourly covariates). Return NA
    # predictions; st_imp falls back to the observed st_count below. The daily
    # series used by the models comes from the hourly model aggregated to days.
    warning("make_sts_daily_preds(): legacy daily prediction unavailable for this ST model; using observed counts only.")
    cbind(Estimate = rep(NA_real_, nrow(sts_daily_preds)), Est.Error = rep(NA_real_, nrow(sts_daily_preds)))
  })
# Warnings are expected here because not all covariates are available. Predictions for those date-trap pairs are NaN and are handled below.

sts_daily_preds$st_pred = new_preds[, "Estimate"]
sts_daily_preds$st_pred_se = new_preds[, "Est.Error"]

sts_daily_preds = sts_daily_preds %>% 
  mutate(
    st_imp = if_else(!is.na(st_count), st_count, st_pred), 
    st_imp_se = if_else(!is.na(st_count), 0, st_pred_se))

return(sts_daily_preds)

}


# sts_daily_pres_agg ####

#' Aggregate smart trap predictions to the city level and derive rolling stats
#' @param sts_daily_preds Output from `make_sts_daily_preds`
#' @param MA_daily_total Daily Mosquito Alert totals
#' @return Tibble with aggregated smart trap series and MA lag summaries
make_sts_daily_preds_agg = function(sts_daily_preds, MA_daily_total){
  sts_daily_preds %>% as_tibble() %>% group_by(date) %>% summarize(st_count = mean(st_count), st_imp = mean(st_imp), st_imp_se = sum(st_imp_se), .groups = "drop") %>% arrange(date) %>% mutate(st_imp_zero = st_imp < .5, st_imp_mean_xd = roll_mean(st_imp, n = 7, fill = NA, align = "right"), st_imp_mean_xd_zero = st_imp_mean_xd < .5) %>% left_join(MA_daily_total) %>% replace_na(list(MA_total = 0)) %>% arrange(date) %>% mutate(MA_total_7d = roll_sum(MA_total, n = 7, fill = NA, align = "right"), MA_mean_7d = roll_mean(MA_total, n = 7, fill = NA, align = "right"), MA_mean_20d = roll_mean(MA_total, n = 20, fill = NA, align = "right")) 
  
  
  
}


sts_hourly_prepare_newdata_for_epred <- function(fit, df) {
  stopifnot(!is.null(fit))
  stopifnot(!is.null(df) && nrow(df) > 0)

  # Determine which covariates are required by the fitted model by inspecting
  # the training data stored on the brmsfit.
  train <- tryCatch(fit[["data"]], error = function(e) NULL)
  train_cols <- if (is.data.frame(train)) names(train) else character(0)
  want <- c("temp_2m_c", "meanTM14", "meanTM14_z", "rh", "windspeed", "doy_cc", "zt24_mid", "test_pulse")
  required <- intersect(want, train_cols)

  # Require core predictors (excluding those we can derive below).
  required_base <- setdiff(intersect(c("temp_2m_c", "rh", "windspeed", "zt24_mid", "test_pulse"), required), c("doy_cc", "meanTM14_z"))
  missing_base <- setdiff(required_base, names(df))
  if (length(missing_base) > 0) {
    stop("hourly_data is missing required columns: ", paste(missing_base, collapse = ", "))
  }

  # Cyclic day-of-year (only if required by the model).
  if ("doy_cc" %in% required) {
    if (!"doy_cc" %in% names(df)) {
      if (!"doy_local" %in% names(df)) {
        if (!"date_local" %in% names(df)) {
          stop("hourly_data must include date_local (or doy_local) to compute doy_cc")
        }
        df$doy_local <- lubridate::yday(df$date_local)
      }
      df$doy_cc <- (as.integer(df$doy_local) - 1L) %% 365L
    }

    df$doy_cc <- as.numeric(df$doy_cc)
  }

  # Standardise meanTM14 only if the model expects meanTM14_z.
  if ("meanTM14_z" %in% required && !"meanTM14_z" %in% names(df)) {
    if (!"meanTM14" %in% names(df)) {
      stop("hourly_data must include meanTM14 or meanTM14_z")
    }
    scalers <- attr(fit, "scalers", exact = TRUE)
    scaler <- if (!is.null(scalers)) scalers[["meanTM14"]] else NULL
    if (is.null(scaler) || is.null(scaler$mean) || is.null(scaler$sd)) {
      stop("Model fit is missing attr(fit, 'scalers') for meanTM14; cannot compute meanTM14_z")
    }
    m <- as.numeric(scaler$mean)
    s <- as.numeric(scaler$sd)
    if (!is.finite(s) || s <= 0) {
      df$meanTM14_z <- rep(0, nrow(df))
    } else {
      df$meanTM14_z <- (df$meanTM14 - m) / s
    }
  }

  # Trap-year grouping (needed for conditional predictions when re_formula = NULL).
  if (!"trap_year" %in% names(df)) {
    if (!("trap_ID" %in% names(df) && "date_local" %in% names(df))) {
      stop("hourly_data must include trap_ID and date_local to compute trap_year")
    }
    df$year_local <- lubridate::year(df$date_local)
    df$trap_year <- as.factor(interaction(df$trap_ID, df$year_local, drop = TRUE, sep = "__"))
  }

  # Ensure cyclic smooth predictors are within their period.
  df$zt24_mid <- as.numeric(df$zt24_mid)
  df$zt24_mid <- df$zt24_mid %% 24

  # Drop rows with missing predictors (mgcv::PredictMat() is not NA-tolerant).
  pred_cols <- intersect(required, names(df))
  if (length(pred_cols)) {
    df <- df[stats::complete.cases(df[, pred_cols, drop = FALSE]), , drop = FALSE]
  }

  df
}


#' Build an hourly prediction grid from Barcelona-wide ERA5
#'
#' Constructs a trap-hour data frame suitable for predicting from the ASPB 1--5
#' hourly smart-trap model, but without requiring observed smart-trap events.
#' This enables generating a complete daily covariate series over the full
#' Mosquito Alert date range.
#'
#' The resulting grid includes:
#' - Local and UTC hour timestamps
#' - Weather covariates (temp, RH, wind)
#' - A 14-day trailing mean temperature (`meanTM14`)
#' - Sunrise/sunset-derived Zeitgeber time midpoint (`zt24_mid`)
#'
#' @param era5_bcn_hourly Tibble/data.frame like the `era5_bcn_hourly` target.
#'   Must include `time_utc` and ERA5 variables `t2m`, `d2m`, `u10`, `v10`.
#' @param start_date,end_date Local date range to include (Date or coercible).
#' @param tz_local Olson timezone for local timestamps, default "Europe/Madrid".
#' @param trap_ids Character vector of trap IDs to replicate the citywide
#'   covariate over. Default is ASPB 1--5.
#' @param lat,lon Latitude/longitude used for sunrise/sunset calculations.
#'   Default is Barcelona city center.
#' @param meanTM14_fallback How to fill `meanTM14` when the 14-day window is not
#'   available (e.g., start of series). Options: "temp_2m_c" or "global_mean".
#'
#' @return Tibble with one row per trap-hour and columns required by
#'   `make_sts_hourly_daily_preds_from_hourly_fit()`.
#'
#' @export
make_sts_hourly_pred_grid_from_era5 <- function(
    era5_bcn_hourly,
    start_date,
    end_date,
    tz_local = "Europe/Madrid",
    trap_ids = paste0("ASPB ", 1:5),
    lat = 41.3851,
    lon = 2.1734,
    meanTM14_fallback = c("temp_2m_c", "global_mean")
) {
  meanTM14_fallback <- match.arg(meanTM14_fallback)
  if (is.null(era5_bcn_hourly) || !nrow(era5_bcn_hourly)) {
    return(tibble::tibble())
  }

  stopifnot("time_utc" %in% names(era5_bcn_hourly))
  needed_era5 <- c("t2m", "d2m", "u10", "v10")
  missing_needed <- setdiff(needed_era5, names(era5_bcn_hourly))
  if (length(missing_needed) > 0) {
    stop("era5_bcn_hourly is missing required columns: ", paste(missing_needed, collapse = ", "))
  }
  if (!requireNamespace("suncalc", quietly = TRUE)) {
    stop("Package 'suncalc' is required to compute sunrise/sunset features.")
  }
  if (!requireNamespace("RcppRoll", quietly = TRUE)) {
    stop("Package 'RcppRoll' is required to compute 14-day rolling means.")
  }

  start_date <- lubridate::as_date(start_date)
  end_date <- lubridate::as_date(end_date)
  stopifnot(is.finite(start_date), is.finite(end_date))
  if (end_date < start_date) stop("end_date must be >= start_date")

  # Extend the input window 30 days backwards to stabilise the meanTM14 series
  # and to support meanTM14_lag7d (the 14-day mean ending 7 days earlier).
  # The time grid is built from local midnight boundaries so that it includes
  # every local hour of the start and end dates.
  start_ext <- start_date - 30

  start_ext_utc <- lubridate::with_tz(lubridate::as_datetime(start_ext, tz = tz_local), tzone = "UTC")
  end_utc <- lubridate::with_tz(lubridate::as_datetime(end_date + 1, tz = tz_local), tzone = "UTC") - lubridate::hours(1)

  era5_raw <- era5_bcn_hourly %>%
    dplyr::transmute(
      date_hour_utc = lubridate::as_datetime(.data$time_utc, tz = "UTC"),
      t2m = .data$t2m,
      d2m = .data$d2m,
      u10 = .data$u10,
      v10 = .data$v10
    ) %>%
    dplyr::filter(!is.na(.data$date_hour_utc)) %>%
    dplyr::filter(.data$date_hour_utc >= start_ext_utc, .data$date_hour_utc <= end_utc) %>%
    dplyr::arrange(.data$date_hour_utc)

  # The last observed ERA5 hour bounds the grid: hours after it have no weather,
  # and carrying the last hour forward to end_date would invent constant weather
  # for them (and for any Mosquito Alert rows dated there). Any local day that
  # would need hours past that point is dropped whole, so no partial day enters
  # a daily total.
  .obs_max <- suppressWarnings(max(era5_raw$date_hour_utc, na.rm = TRUE))
  # Build a complete hourly UTC grid and fill any missing weather values.
  full_utc <- tibble::tibble(
    date_hour_utc = seq(from = start_ext_utc, to = end_utc, by = "1 hour")
  ) %>%
    dplyr::left_join(era5_raw %>% dplyr::select("date_hour_utc", dplyr::all_of(needed_era5)), by = "date_hour_utc") %>%
    (function(.g) {
      # Carrying the last observed hour forward across a hole is silent, and a
      # hole is exactly what a partially downloaded month looks like: the filled
      # hours become constants and flatten the curves over those days. The
      # data-freshness check (R/freshness_functions.R) only checks how far the
      # data reach, not whether they have holes, so warn here.
      # Only interior holes count: hours missing between the first and last
      # observed hour. A window that simply starts before the ERA5 record (the
      # 30-day backward extension for meanTM14 on the earliest years) is not a hole.
      .bad <- !stats::complete.cases(.g[, needed_era5, drop = FALSE])
      .obs <- which(!.bad)
      if (length(.obs)) {
        .inside <- seq.int(min(.obs), max(.obs))
        .bad <- .bad & seq_along(.bad) %in% .inside
      } else {
        .bad[] <- FALSE
      }
      .miss <- sum(.bad)
      if (.miss > 0L) {
        .runs <- rle(.bad)
        .worst <- suppressWarnings(max(.runs$lengths[.runs$values], na.rm = TRUE))
        .at <- .g$date_hour_utc[which(.bad)[1]]
        warning(sprintf(paste0(
          "ERA5 hourly grid has %d missing hour(s) between %s and %s (longest run %d h, ",
          "first at %s). They are being filled by carrying the nearest observed hour, ",
          "which makes the affected period a constant. Re-download the month before ",
          "trusting anything that ends inside the gap."),
          .miss, format(min(.g$date_hour_utc)), format(max(.g$date_hour_utc)),
          .worst, format(.at)), call. = FALSE)
      }
      .g
    })() %>%
    tidyr::fill(dplyr::all_of(needed_era5), .direction = "downup") %>%
    dplyr::mutate(
      date_hour_local = lubridate::with_tz(.data$date_hour_utc, tzone = tz_local),
      date_local = lubridate::as_date(.data$date_hour_local)
    ) %>%
    (function(.g) {
      .keep <- .g %>% dplyr::group_by(.data$date_local) %>%
        dplyr::filter(max(.data$date_hour_utc) <= .obs_max) %>% dplyr::ungroup()
      .dropped <- nrow(.g) - nrow(.keep)
      if (.dropped > 0L && is.finite(.obs_max)) message(sprintf(
        "ERA5 grid bounded at the last observed hour (%s UTC): %d requested hour(s) after it dropped rather than carried forward.",
        format(.obs_max), .dropped))
      .keep
    })() %>%
    dplyr::filter(.data$date_local >= start_ext, .data$date_local <= end_date)

  era5 <- full_utc %>%
    dplyr::arrange(.data$date_hour_utc) %>%
    dplyr::mutate(
      temp_2m_c = .data$t2m - 273.15,
      dewpoint_2m_c = .data$d2m - 273.15,
      rh = 100 * 10^(7.591398 * ((.data$dewpoint_2m_c / (.data$dewpoint_2m_c + 240.726)) - (.data$temp_2m_c / (.data$temp_2m_c + 240.726)))),
      rh = pmin(100, pmax(0, .data$rh)),
      windspeed = sqrt(.data$u10^2 + .data$v10^2)
    )

  # 14-day trailing mean temperature based on hourly temp_2m_c.
  window_hours <- 24L * 14L
  temp_prev <- dplyr::lag(era5$temp_2m_c, 1)
  era5$meanTM14 <- RcppRoll::roll_meanr(temp_prev, n = window_hours, fill = NA_real_, na.rm = TRUE)

  if (meanTM14_fallback == "temp_2m_c") {
    era5 <- era5 %>%
      dplyr::mutate(meanTM14 = dplyr::if_else(is.na(.data$meanTM14), .data$temp_2m_c, .data$meanTM14))
  } else {
    gm <- mean(era5$temp_2m_c, na.rm = TRUE)
    era5 <- era5 %>%
      dplyr::mutate(meanTM14 = dplyr::if_else(is.na(.data$meanTM14), gm, .data$meanTM14))
  }

  # Lagged 14-day mean temperature ending 7 days ago.
  era5 <- era5 %>%
    dplyr::arrange(.data$date_hour_utc) %>%
    dplyr::mutate(meanTM14_lag7d = dplyr::lag(.data$meanTM14, 24L * 7L))

  # Sunrise/sunset per local date (single city-scale location).
  sun_dates <- sort(unique(era5$date_local))
  sun_times_list <- Map(
    f = function(date) {
      suncalc::getSunlightTimes(
        date = as.Date(date),
        lat = lat,
        lon = lon,
        tz = tz_local
      )[1, c("sunrise", "sunset")]
    },
    date = sun_dates
  )

  sun_times <- dplyr::bind_rows(lapply(sun_times_list, as.data.frame))
  sun_tbl <- tibble::tibble(
    date_local = sun_dates,
    sunrise_local = lubridate::as_datetime(sun_times$sunrise, tz = tz_local),
    sunset_local = lubridate::as_datetime(sun_times$sunset, tz = tz_local)
  )

  base <- era5 %>%
    dplyr::left_join(sun_tbl, by = "date_local") %>%
    dplyr::transmute(
      date_hour_utc = .data$date_hour_utc,
      date_hour_local = .data$date_hour_local,
      date_local = .data$date_local,
      temp_2m_c = .data$temp_2m_c,
      meanTM14 = .data$meanTM14,
      meanTM14_lag7d = .data$meanTM14_lag7d,
      rh = .data$rh,
      windspeed = .data$windspeed,
      sunrise_local = .data$sunrise_local,
      sunset_local = .data$sunset_local,
      trap_ID = "ASPB 1"
    )

  # Compute ZT24 midpoint on the single-trap base grid.
  base <- add_zt24_midpoint(base)

  # Restrict to requested local date window and replicate across traps.
  base <- base %>%
    dplyr::filter(.data$date_local >= start_date, .data$date_local <= end_date) %>%
    dplyr::select(-trap_ID)

  tidyr::expand_grid(
    trap_ID = as.character(trap_ids),
    base
  ) %>%
    dplyr::mutate(trap_ID = as.character(.data$trap_ID))
}


#' Aggregate hourly smart-trap model predictions to daily with posterior SD
#'
#' @description
#' Uses posterior expected counts from a fitted hourly brms model and aggregates
#' them into daily predictions. This is designed for downstream use as a
#' measurement-error covariate in other brms models via `me(mean, sd)`.
#'
#' The default aggregation is:
#' 1) Sum expected hourly counts within trap-day (daily total per trap)
#' 2) Average those daily totals across traps (daily mean-across-traps)
#'
#' It also returns the daily total summed across traps.
#'
#' @param fit A brmsfit object (hourly count model).
#' @param hourly_data Optional data frame to predict on. Defaults to `fit$data`.
#' @param ndraws Number of posterior draws to use for aggregation.
#' @param chunk_days Number of unique dates to process per chunk.
#' @param seed Random seed used by brms when drawing posterior samples.
#' @param re_formula Random-effects formula passed to brms prediction.
#'   Use `NA` to ignore all group-level effects.
#' @param include_predictive Also summarise posterior predictive draws of the daily series (brms
#'   model only): their quantiles `predictive_probs`, in the columns ending in `_pp_q05` and so on.
#' @param predictive_probs Quantiles of the posterior predictive draws.
#' @param level_year Passed on when `fit` is the INLA smart-trap model: for a model with a citywide
#'   year level, the year whose level is used.
#'
#' @return Tibble with one row per date and columns:
#'   - date
#'   - st_daily_mean, st_daily_mean_sd: mean across traps of daily totals (+ SD)
#'   - st_daily_total, st_daily_total_sd: total across traps (+ SD)
make_sts_hourly_daily_preds_from_hourly_fit <- function(
    fit,
    hourly_data = NULL,
    ndraws = 400,
    chunk_days = 30L,
    seed = 20260120L,
  re_formula = NA,
  include_predictive = FALSE,
  predictive_probs = c(0.05, 0.95),
    level_year = NULL) {
  # Dispatch: if `fit` is an INLA ST model (list with $fit + $meta), use the INLA
  # daily-prediction path (fast component reconstruction + inla.posterior.sample).
  if (!inherits(fit, "brmsfit") && is.list(fit) && !is.null(fit[["meta"]]) && !is.null(fit[["fit"]])) {
    return(make_sts_hourly_daily_preds_from_inla(
      st_model_inla = fit, hourly_data = hourly_data,
      ndraws = min(as.integer(ndraws), 200L), chunk_days = max(as.integer(chunk_days), 60L), seed = seed,
      level_year = level_year
    ))
  }
  stopifnot(!is.null(fit))

  df <- hourly_data
  if (is.null(df)) {
    stop("hourly_data is required for hourly→daily aggregation (fit$data does not contain date/trap identifiers)")
  }
  stopifnot(!is.null(df) && nrow(df) > 0)

  if (!"date_local" %in% names(df)) {
    if ("date_hour_local" %in% names(df)) {
      df$date_local <- lubridate::as_date(df$date_hour_local)
    } else {
      stop("hourly_data must include date_local or date_hour_local")
    }
  }
  if (!"trap_ID" %in% names(df)) {
    stop("hourly_data must include trap_ID")
  }

  df <- df %>%
    dplyr::mutate(
      date = lubridate::as_date(.data$date_local),
      trap_ID = as.character(.data$trap_ID)
    )

  df <- sts_hourly_prepare_newdata_for_epred(fit = fit, df = df)

  all_dates <- sort(unique(df$date))
  if (!length(all_dates)) {
    return(tibble::tibble(
      date = as.Date(character(0)),
      st_daily_mean = numeric(0),
      st_daily_mean_sd = numeric(0),
      st_daily_total = numeric(0),
      st_daily_total_sd = numeric(0)
    ))
  }

  chunk_days <- as.integer(chunk_days)
  if (!is.finite(chunk_days) || chunk_days <= 0) {
    stop("chunk_days must be a positive integer")
  }

  date_chunks <- split(all_dates, ceiling(seq_along(all_dates) / chunk_days))
  out <- vector("list", length(date_chunks))

  for (j in seq_along(date_chunks)) {
    these_dates <- date_chunks[[j]]
    idx <- which(df$date %in% these_dates)
    this_df <- df[idx, , drop = FALSE]
    if (!nrow(this_df)) next

    if (!is.null(seed)) {
      set.seed(seed)
    }

    ep <- brms::posterior_epred(
      fit,
      newdata = this_df,
      allow_new_levels = TRUE,
      re_formula = re_formula,
      ndraws = ndraws
    )

    # Sum within trap-day.
    trap_day <- interaction(this_df$trap_ID, this_df$date, drop = TRUE, sep = "__")
    trap_day_sum <- rowsum(t(ep), group = trap_day, reorder = FALSE) # trap_day x draws
    trap_day_sum_t <- t(trap_day_sum) # draws x trap_day

    trap_day_labels <- colnames(trap_day_sum_t)
    trap_day_dates <- lubridate::as_date(sub(".*__", "", trap_day_labels))
    date_fac <- factor(trap_day_dates)

    # Total across traps (per date) for each draw.
    date_total <- rowsum(t(trap_day_sum_t), group = date_fac, reorder = FALSE) # date x draws
    date_total_t <- t(date_total) # draws x date

    # Mean across traps (per date) for each draw.
    n_traps_by_date <- as.numeric(table(date_fac))
    date_mean_t <- t(date_total / n_traps_by_date) # draws x date

    dts <- lubridate::as_date(colnames(date_mean_t))
    chunk_out <- tibble::tibble(
      date = dts,
      st_daily_mean = colMeans(date_mean_t),
      st_daily_mean_sd = apply(date_mean_t, 2, stats::sd),
      st_daily_total = colMeans(date_total_t),
      st_daily_total_sd = apply(date_total_t, 2, stats::sd)
    )

    if (isTRUE(include_predictive)) {
      probs <- sort(unique(as.numeric(predictive_probs)))
      probs <- probs[is.finite(probs) & probs > 0 & probs < 1]

      if (!is.null(seed)) {
        set.seed(seed + 10L * j)
      }
      pp <- brms::posterior_predict(
        fit,
        newdata = this_df,
        allow_new_levels = TRUE,
        re_formula = re_formula,
        ndraws = ndraws
      )

      # Aggregate posterior predictive replicates the same way as epred.
      trap_day_pp <- interaction(this_df$trap_ID, this_df$date, drop = TRUE, sep = "__")
      trap_day_sum_pp <- rowsum(t(pp), group = trap_day_pp, reorder = FALSE) # trap_day x draws
      trap_day_sum_pp_t <- t(trap_day_sum_pp) # draws x trap_day

      trap_day_dates_pp <- lubridate::as_date(sub(".*__", "", colnames(trap_day_sum_pp_t)))
      date_fac_pp <- factor(trap_day_dates_pp)

      date_total_pp <- rowsum(t(trap_day_sum_pp_t), group = date_fac_pp, reorder = FALSE) # date x draws
      n_traps_by_date_pp <- as.numeric(table(date_fac_pp))
      date_mean_pp_t <- t(date_total_pp / n_traps_by_date_pp) # draws x date

      # Summarise across draws => predictive uncertainty (parameters + observation noise).
      chunk_out$st_daily_mean_pp = colMeans(date_mean_pp_t)
      chunk_out$st_daily_mean_pp_sd = apply(date_mean_pp_t, 2, stats::sd)
      chunk_out$st_daily_total_pp = colMeans(t(date_total_pp))
      chunk_out$st_daily_total_pp_sd = apply(t(date_total_pp), 2, stats::sd)

      if (length(probs)) {
        for (p in probs) {
          suffix <- sprintf("q%02d", as.integer(round(100 * p)))
          chunk_out[[paste0("st_daily_mean_pp_", suffix)]] <- apply(date_mean_pp_t, 2, stats::quantile, probs = p, names = FALSE, na.rm = TRUE)
          chunk_out[[paste0("st_daily_total_pp_", suffix)]] <- apply(t(date_total_pp), 2, stats::quantile, probs = p, names = FALSE, na.rm = TRUE)
        }
      }
    }

    out[[j]] <- chunk_out
  }

  dplyr::bind_rows(out) %>%
    dplyr::arrange(.data$date)
}

# predict MA model on 20m lattice ####

#' Prepare spatial prediction points with all required covariates
#' @param fixed_asdm_se Median ASDM sampling effort of the Mosquito Alert model's
#'   training data (the `fixed_asdm_se` target), assigned to every point
#' @param barri_polys,car_grid sf objects for barri and grid geometries
#' @param D_mod_df_M10 Mosquito Alert model data; only neighbourhoods present in
#'   it are kept
#' @param prediction_points Base sf/tibble of target lattice points
#' @param private_green sf polygons of private green areas
#' @param drains_yearly_water_buff200,drains_yearly_water_buff500 Drain buffer sf objects
#' @param sts_daily_preds_agg Aggregated smart trap predictions
#' @return Data table of enriched prediction points across years
make_prepared_prediction_points = function(fixed_asdm_se, barri_polys, D_mod_df_M10, car_grid, prediction_points, private_green, drains_yearly_water_buff200, drains_yearly_water_buff500, sts_daily_preds_agg = NULL){

  bind_rows(lapply(unique(drains_yearly_water_buff200$year), function(this_year){
  
  BARRIS_in_data = barri_polys %>% filter(BARRI %in% unique(D_mod_df_M10$BARRI))
  

these_pred_points = prediction_points %>% st_join(car_grid) %>% st_join(private_green %>% dplyr::select(id_ndvi) %>% st_transform(st_crs(prediction_points))) %>% mutate(private_green = !is.na(id_ndvi)) %>% dplyr::select(-id_ndvi)

nearest_private_green_indexes = these_pred_points %>% st_nearest_feature(private_green %>% st_transform(st_crs(these_pred_points)))

dist_nearest_private_green = these_pred_points %>% st_distance(private_green[nearest_private_green_indexes,]%>% st_transform(st_crs(these_pred_points)), by_element = TRUE)

these_pred_points = these_pred_points %>% mutate(dist_nearest_private_green = as.numeric(dist_nearest_private_green), dist_nearest_private_green_neg_exp = -exp(dist_nearest_private_green), ddf_proximity = ddf(dist_nearest_private_green))

# adding drains

these_pred_points = these_pred_points %>% rowid_to_column("id")

these_water200_ids = these_pred_points %>% st_filter(drains_yearly_water_buff200 %>% filter(year==this_year)) %>% pull(id) %>% unique()

these_water500_ids = these_pred_points %>% st_filter(drains_yearly_water_buff500 %>% filter(year==this_year)) %>% pull(id) %>% unique()

these_pred_points = these_pred_points %>% mutate(water_drain_zone200 = id %in% these_water200_ids, water_drain_zone500 = id %in% these_water500_ids)

these_pred_points = these_pred_points %>% as.data.table()

these_pred_points = these_pred_points %>% filter(BARRI %in% BARRIS_in_data$BARRI)

# Assign the fixed (median) ASDM sampling-effort scalar. It is precomputed by
# the `fixed_asdm_se` target directly from the Mosquito Alert training data, so
# the prediction points do not depend on any fitted model object.
se_val <- suppressWarnings(as.numeric(fixed_asdm_se))
if (length(se_val) != 1L || !is.finite(se_val)) se_val <- 0.5
se_val <- min(max(se_val, 1e-6), 1 - 1e-6)
these_pred_points$asdm_sampling_effort = se_val


these_pred_points$year = this_year

return(these_pred_points)

  }))

}

# Prefer ST epred-based daily totals when available, with predictive fallback.
extract_st_citywide_daily_covs <- function(st_df) {
  stopifnot(!is.null(st_df))

  st_df <- st_df %>%
    dplyr::mutate(date = lubridate::as_date(.data$date))

  if (all(c("st_daily_total", "st_daily_total_sd") %in% names(st_df))) {
    out <- st_df %>%
      dplyr::transmute(
        date = .data$date,
        st_hr_total_pp = .data[["st_daily_total"]],
        st_hr_total_pp_sd = .data[["st_daily_total_sd"]]
      )
  } else if (all(c("st_daily_total_pp", "st_daily_total_pp_sd") %in% names(st_df))) {
    out <- st_df %>%
      dplyr::transmute(
        date = .data$date,
        st_hr_total_pp = .data[["st_daily_total_pp"]],
        st_hr_total_pp_sd = .data[["st_daily_total_pp_sd"]]
      )
  } else {
    out <- st_df %>% dplyr::transmute(date = .data$date)
  }

  out %>% dplyr::distinct(date, .keep_all = TRUE)
}

# Predict MALERT BG periods ####

# Prepare newdata for MA models that use transformed predictors
prepare_newdata_for_ma_model <- function(M10, newdata) {
  stopifnot(!is.null(M10))
  stopifnot(!is.null(newdata))

  train <- tryCatch(M10$data, error = function(e) NULL)
  if (is.null(train)) return(newdata)
  preprocess <- attr(M10, "ma_preprocess", exact = TRUE)

  # Use a fixed ASDM sampling-effort value for MA predictions: the training median.
  # This keeps offset handling comparable across prediction contexts and avoids
  # introducing arbitrary spatial variation from prediction-point SE values.
  fixed_asdm_se <- if (!is.null(preprocess)) preprocess$fixed_asdm_se else NA_real_
  if (is.null(fixed_asdm_se) || length(fixed_asdm_se) != 1) fixed_asdm_se <- NA_real_
  if (!is.finite(fixed_asdm_se) && "asdm_sampling_effort" %in% names(train)) {
    fixed_asdm_se <- suppressWarnings(stats::median(as.numeric(train$asdm_sampling_effort), na.rm = TRUE))
  }
  if (!is.finite(fixed_asdm_se)) fixed_asdm_se <- 0.5
  fixed_asdm_se <- min(max(fixed_asdm_se, 1e-6), 1 - 1e-6)

  newdata$asdm_sampling_effort <- fixed_asdm_se

  # Offset handling: if the model uses a precomputed offset column, newdata must include it.
  if ("effort_offset" %in% names(train) && !"effort_offset" %in% names(newdata)) {
    effort_offset_raw <- qlogis(fixed_asdm_se)
    if (!is.null(preprocess) && is.finite(preprocess$off_mu)) {
      off_mu <- preprocess$off_mu
    } else if ("effort_offset_raw" %in% names(train)) {
      off_mu <- mean(train$effort_offset_raw, na.rm = TRUE)
    } else if ("asdm_sampling_effort" %in% names(train)) {
      train_se <- pmin(pmax(as.numeric(train$asdm_sampling_effort), 1e-6), 1 - 1e-6)
      off_mu <- mean(qlogis(train_se), na.rm = TRUE)
    } else {
      stop("prepare_newdata_for_ma_model(): model is missing preprocessing metadata needed to reconstruct effort_offset")
    }
    if (!is.finite(off_mu)) off_mu <- 0
    newdata$effort_offset <- effort_offset_raw - off_mu
  }

  # Center/scale st_hr_total_pp for models that created *_z columns.
  if ("st_hr_total_pp_z" %in% names(train) && !"st_hr_total_pp_z" %in% names(newdata)) {
    # Prefer explicit columns; otherwise fill from the st_daily_total* names or from training means.
    if (!"st_hr_total_pp" %in% names(newdata) && "st_daily_total" %in% names(newdata)) {
      newdata$st_hr_total_pp <- newdata$st_daily_total
    }
    if (!"st_hr_total_pp_sd" %in% names(newdata) && "st_daily_total_sd" %in% names(newdata)) {
      newdata$st_hr_total_pp_sd <- newdata$st_daily_total_sd
    }
    if (!"st_hr_total_pp" %in% names(newdata) && "st_daily_total_pp" %in% names(newdata)) {
      newdata$st_hr_total_pp <- newdata$st_daily_total_pp
    }
    if (!"st_hr_total_pp_sd" %in% names(newdata) && "st_daily_total_pp_sd" %in% names(newdata)) {
      newdata$st_hr_total_pp_sd <- newdata$st_daily_total_pp_sd
    }

    if (!"st_hr_total_pp" %in% names(newdata) && "st_hr_total_pp" %in% names(train)) {
      fill <- mean(train$st_hr_total_pp, na.rm = TRUE)
      if (!is.finite(fill)) fill <- 0
      newdata$st_hr_total_pp <- rep(fill, nrow(newdata))
    }

    if (!"st_hr_total_pp_sd" %in% names(newdata)) {
      if ("st_hr_total_pp_sd" %in% names(train)) {
        fill_sd <- suppressWarnings(stats::median(as.numeric(train$st_hr_total_pp_sd), na.rm = TRUE))
      } else {
        fill_sd <- 0.01
      }
      if (!is.finite(fill_sd) || fill_sd <= 0) fill_sd <- 0.01
      newdata$st_hr_total_pp_sd <- rep(fill_sd, nrow(newdata))
    }

    need <- c("st_hr_total_pp", "st_hr_total_pp_sd")
    missing_need <- setdiff(need, names(newdata))
    if (length(missing_need)) {
      stop(
        "newdata is missing required columns for the me() MA model: ",
        paste(missing_need, collapse = ", "),
        ". Provide citywide daily predictions (or include st_hr_total_pp/st_hr_total_pp_sd) before calling posterior_epred()."
      )
    }

    if (!is.null(preprocess) && is.finite(preprocess$st_mu) && is.finite(preprocess$st_sd) && preprocess$st_sd > 0) {
      st_mu <- preprocess$st_mu
      st_sd <- preprocess$st_sd
    } else if ("st_hr_total_pp" %in% names(train)) {
      st_mu <- mean(train$st_hr_total_pp, na.rm = TRUE)
      st_sd <- stats::sd(train$st_hr_total_pp, na.rm = TRUE)
    } else {
      stop("prepare_newdata_for_ma_model(): model is missing preprocessing metadata needed to reconstruct st_hr_total_pp_z")
    }
    if (!is.finite(st_sd) || st_sd <= 0) st_sd <- 1
    if (!is.finite(st_mu)) st_mu <- 0

    newdata$st_hr_total_pp_z <- (newdata$st_hr_total_pp - st_mu) / st_sd
    if (!"st_hr_total_pp_sd_z" %in% names(newdata)) {
      newdata$st_hr_total_pp_sd_z <- newdata$st_hr_total_pp_sd / st_sd
    }
  }

  if ("dist_nearest_private_green_z" %in% names(train) && !"dist_nearest_private_green_z" %in% names(newdata)) {
    if (!"dist_nearest_private_green" %in% names(newdata)) {
      stop("newdata is missing dist_nearest_private_green required to compute dist_nearest_private_green_z")
    }
    if (!is.null(preprocess) && is.finite(preprocess$dist_mu) && is.finite(preprocess$dist_sd) && preprocess$dist_sd > 0) {
      dist_mu <- preprocess$dist_mu
      dist_sd <- preprocess$dist_sd
    } else if ("dist_nearest_private_green" %in% names(train)) {
      dist_mu <- mean(train$dist_nearest_private_green, na.rm = TRUE)
      dist_sd <- stats::sd(train$dist_nearest_private_green, na.rm = TRUE)
    } else {
      stop("prepare_newdata_for_ma_model(): model is missing preprocessing metadata needed to reconstruct dist_nearest_private_green_z")
    }
    if (!is.finite(dist_sd) || dist_sd <= 0) dist_sd <- 1
    if (!is.finite(dist_mu)) dist_mu <- 0
    newdata$dist_nearest_private_green_z <- (newdata$dist_nearest_private_green - dist_mu) / dist_sd
  }

  # Spatial-spline MA models: backfill lon/lat (from grid_ID centroids) only when
  # missing. The lattice prediction path already carries real point coordinates
  # (so the surface stays smooth); the BG-trap path falls back to cell centroids.
  if (all(c("lon", "lat") %in% names(train))) {
    grid_xy <- if (!is.null(preprocess)) preprocess$grid_xy else NULL
    if (!is.null(grid_xy) && "grid_ID" %in% names(newdata)) {
      if (!"lon" %in% names(newdata)) newdata$lon <- NA_real_
      if (!"lat" %in% names(newdata)) newdata$lat <- NA_real_
      idx <- match(as.character(newdata$grid_ID), as.character(grid_xy$grid_ID))
      newdata$lon <- dplyr::coalesce(as.numeric(newdata$lon), grid_xy$lon[idx])
      newdata$lat <- dplyr::coalesce(as.numeric(newdata$lat), grid_xy$lat[idx])
    }
  }

  # Space-time tensor MA models use numeric `year`; coerce newdata to match so
  # mgcv/brms does not treat a factor `year` as a missing numeric variable.
  if ("year" %in% names(train) && is.numeric(train$year) &&
      "year" %in% names(newdata) && !is.numeric(newdata$year)) {
    newdata$year <- suppressWarnings(as.numeric(as.character(newdata$year)))
  }

  newdata
}

# Prepare newdata for BG models that used standardized predictors at fit time
prepare_newdata_for_bg_model <- function(bg_ma_model, newdata) {
  stopifnot(!is.null(bg_ma_model))
  stopifnot(!is.null(newdata))

  train <- tryCatch(bg_ma_model$data, error = function(e) NULL)
  train_names <- if (!is.null(train)) names(train) else character(0)
  scalers <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)
  use_me <- attr(bg_ma_model, "bg_ma_model_use_me", exact = TRUE)

  if (is.null(scalers) && !is.null(train)) {
    if ("mean_ma_mean_prob" %in% names(train)) {
      ma_mu <- mean(train$mean_ma_mean_prob, na.rm = TRUE)
      ma_sd <- stats::sd(train$mean_ma_mean_prob, na.rm = TRUE)
      if (!is.finite(ma_sd) || ma_sd <= 0) ma_sd <- 1
      if (!is.finite(ma_mu)) ma_mu <- 0
    } else {
      ma_mu <- 0
      ma_sd <- 1
    }

    if ("MA_total_7d" %in% names(train)) {
      mt <- log1p(dplyr::coalesce(train$MA_total_7d, 0))
      mt_mu <- mean(mt, na.rm = TRUE)
      mt_sd <- stats::sd(mt, na.rm = TRUE)
      if (!is.finite(mt_sd) || mt_sd <= 0) mt_sd <- 1
      if (!is.finite(mt_mu)) mt_mu <- 0
    } else {
      mt_mu <- 0
      mt_sd <- 1
    }

    scalers <- list(
      mean_ma_mean_prob = list(mean = ma_mu, sd = ma_sd),
      MA_total_7d_log1p = list(mean = mt_mu, sd = mt_sd)
    )
  }

  if (is.null(scalers)) {
    return(newdata)
  }

  if (!"mean_ma_mean_prob_z" %in% names(newdata) && "mean_ma_mean_prob_z" %in% train_names) {
    if (!"mean_ma_mean_prob" %in% names(newdata)) {
      stop("newdata is missing mean_ma_mean_prob required to compute mean_ma_mean_prob_z")
    }
    ma_mu <- scalers$mean_ma_mean_prob$mean
    ma_sd <- scalers$mean_ma_mean_prob$sd
    if (!is.finite(ma_sd) || ma_sd <= 0) ma_sd <- 1
    if (!is.finite(ma_mu)) ma_mu <- 0
    newdata$mean_ma_mean_prob_z <- (newdata$mean_ma_mean_prob - ma_mu) / ma_sd

    if (!"mean_ma_mean_prob_sd_z" %in% names(newdata)) {
      if (!"mean_ma_mean_prob_sd" %in% names(newdata)) {
        if (!is.null(train) && "mean_ma_mean_prob_sd" %in% names(train)) {
          fill_sd <- suppressWarnings(stats::median(as.numeric(train$mean_ma_mean_prob_sd), na.rm = TRUE))
        } else {
          fill_sd <- 1e-3
        }
        if (!is.finite(fill_sd) || fill_sd <= 0) fill_sd <- 1e-3
        newdata$mean_ma_mean_prob_sd <- rep(fill_sd, nrow(newdata))
      }

      newdata$mean_ma_mean_prob_sd <- dplyr::if_else(
        is.na(newdata$mean_ma_mean_prob_sd) | newdata$mean_ma_mean_prob_sd <= 0,
        1e-3,
        newdata$mean_ma_mean_prob_sd
      )

      newdata$mean_ma_mean_prob_sd_z <- newdata$mean_ma_mean_prob_sd / ma_sd
    }
  }

  if (!"mean_ma_eta_z" %in% names(newdata) && "mean_ma_eta_z" %in% train_names) {
    if (!"mean_ma_mean_eta" %in% names(newdata)) {
      stop("newdata is missing mean_ma_mean_eta required to compute mean_ma_eta_z")
    }

    if (!is.null(scalers$mean_ma_eta)) {
      eta_mu <- scalers$mean_ma_eta$mean
      eta_sd <- scalers$mean_ma_eta$sd
    } else if (!is.null(train) && "mean_ma_mean_eta" %in% names(train)) {
      eta_mu <- mean(train$mean_ma_mean_eta, na.rm = TRUE)
      eta_sd <- stats::sd(train$mean_ma_mean_eta, na.rm = TRUE)
    } else {
      eta_mu <- 0
      eta_sd <- 1
    }

    if (!is.finite(eta_sd) || eta_sd <= 0) eta_sd <- 1
    if (!is.finite(eta_mu)) eta_mu <- 0
    newdata$mean_ma_eta_z <- (newdata$mean_ma_mean_eta - eta_mu) / eta_sd

    if (!"mean_ma_eta_sd_z" %in% names(newdata)) {
      if (!"mean_ma_mean_eta_sd" %in% names(newdata)) {
        if (!is.null(train) && "mean_ma_mean_eta_sd" %in% names(train)) {
          fill_eta_sd <- suppressWarnings(stats::median(as.numeric(train$mean_ma_mean_eta_sd), na.rm = TRUE))
        } else {
          fill_eta_sd <- 0.1
        }
        if (!is.finite(fill_eta_sd) || fill_eta_sd <= 0) fill_eta_sd <- 0.1
        newdata$mean_ma_mean_eta_sd <- rep(fill_eta_sd, nrow(newdata))
      }

      newdata$mean_ma_mean_eta_sd <- dplyr::if_else(
        is.na(newdata$mean_ma_mean_eta_sd) | newdata$mean_ma_mean_eta_sd <= 0,
        0.1,
        newdata$mean_ma_mean_eta_sd
      )

      newdata$mean_ma_eta_sd_z <- pmax(newdata$mean_ma_mean_eta_sd / eta_sd, 1e-4)
    }
  }

  # For BG models fit on expected Mosquito Alert counts rather than on mean
  # probabilities.
  if ("mean_ma_expected_log1p" %in% train_names && !"mean_ma_expected_log1p" %in% names(newdata)) {
    if (!"mean_ma_expected" %in% names(newdata)) {
      if ("mean_ma_mean_prob" %in% names(newdata)) {
        newdata$mean_ma_expected <- pmax(dplyr::coalesce(newdata$mean_ma_mean_prob, 0), 0)
      } else {
        stop("newdata is missing mean_ma_expected (or mean_ma_mean_prob fallback) required by bg_ma_model")
      }
    }
    newdata$mean_ma_expected_log1p <- log1p(pmax(dplyr::coalesce(newdata$mean_ma_expected, 0), 0))
  }

  if ("mean_ma_expected_log1p_z" %in% train_names && !"mean_ma_expected_log1p_z" %in% names(newdata)) {
    if (!"mean_ma_expected_log1p" %in% names(newdata)) {
      if (!"mean_ma_expected" %in% names(newdata)) {
        if ("mean_ma_mean_prob" %in% names(newdata)) {
          newdata$mean_ma_expected <- pmax(dplyr::coalesce(newdata$mean_ma_mean_prob, 0), 0)
        } else {
          stop("newdata is missing mean_ma_expected/mean_ma_expected_log1p required by bg_ma_model")
        }
      }
      newdata$mean_ma_expected_log1p <- log1p(pmax(dplyr::coalesce(newdata$mean_ma_expected, 0), 0))
    }

    if ("mean_ma_expected_log1p_z" %in% names(train)) {
      mu <- mean(train$mean_ma_expected_log1p, na.rm = TRUE)
      sigma <- stats::sd(train$mean_ma_expected_log1p, na.rm = TRUE)
      if (!is.finite(mu)) mu <- 0
      if (!is.finite(sigma) || sigma <= 0) sigma <- 1
      newdata$mean_ma_expected_log1p_z <- (newdata$mean_ma_expected_log1p - mu) / sigma
    }
  }

  if ("MA_total_7d_log1p" %in% train_names && !"MA_total_7d_log1p" %in% names(newdata)) {
    if (!"MA_total_7d" %in% names(newdata)) {
      stop("newdata is missing MA_total_7d required to compute MA_total_7d_log1p")
    }
    newdata$MA_total_7d_log1p <- log1p(dplyr::coalesce(newdata$MA_total_7d, 0))
  }

  # Raw-count form: z-scored log1p 7-day count (only if the model uses it).
  if ("MA_total_7d_log1p_z" %in% train_names && !"MA_total_7d_log1p_z" %in% names(newdata)) {
    if (!"MA_total_7d" %in% names(newdata)) {
      stop("newdata is missing MA_total_7d required to compute MA_total_7d_log1p_z")
    }
    mt_mu <- scalers$MA_total_7d_log1p$mean
    mt_sd <- scalers$MA_total_7d_log1p$sd
    if (is.null(mt_sd) || !is.finite(mt_sd) || mt_sd <= 0) mt_sd <- 1
    if (is.null(mt_mu) || !is.finite(mt_mu)) mt_mu <- 0
    mt <- log1p(dplyr::coalesce(newdata$MA_total_7d, 0))
    newdata$MA_total_7d_log1p_z <- (mt - mt_mu) / mt_sd
  }

  # Binary "zero Mosquito Alert reports in the past 7 days" flag (only if the
  # model uses it). Robust to report flooding; no scaler needed.
  if ("MA_total_7d_zero" %in% train_names && !"MA_total_7d_zero" %in% names(newdata)) {
    if (!"MA_total_7d" %in% names(newdata)) {
      stop("newdata is missing MA_total_7d required to compute MA_total_7d_zero")
    }
    newdata$MA_total_7d_zero <- as.numeric(dplyr::coalesce(newdata$MA_total_7d, 0) == 0)
  }

  # Quadratic raw-effort terms (only when the model was fit with effort_term =
  # "quad_raw", i.e. it carries trapping_effort_z in its training data).
  if ("trapping_effort_z" %in% train_names && !"trapping_effort_z" %in% names(newdata)) {
    if (!"trapping_effort" %in% names(newdata)) {
      stop("newdata is missing trapping_effort required to compute trapping_effort_z")
    }
    te_sc <- scalers$trapping_effort
    te_mu <- if (!is.null(te_sc)) te_sc$mean else mean(pmax(as.numeric(train$trapping_effort), 1e-3), na.rm = TRUE)
    te_sd <- if (!is.null(te_sc)) te_sc$sd else stats::sd(pmax(as.numeric(train$trapping_effort), 1e-3), na.rm = TRUE)
    if (!is.finite(te_mu)) te_mu <- 0
    if (!is.finite(te_sd) || te_sd <= 0) te_sd <- 1
    te <- pmax(as.numeric(newdata$trapping_effort), 1e-3)
    newdata$trapping_effort_z  <- (te - te_mu) / te_sd
    newdata$trapping_effort_z2 <- newdata$trapping_effort_z^2
  }

  # Zero-inflation part: the standardised log citywide smart-trap signal, from a column the
  # frame brings or, by date, from the daily record attached to the fit. Never filled in silently.
  if ("st_log_z" %in% train_names) newdata$st_log_z <- bg_newdata_st_log_z(bg_ma_model, newdata)

  # If the fitted model used me(), ensure the scaled sd column exists.
  if (isTRUE(use_me)) {
    if ("mean_ma_eta_z" %in% train_names) {
      if (!"mean_ma_eta_sd_z" %in% names(newdata)) {
        stop("bg_ma_model was fit with use_me=TRUE (eta path) but newdata is missing mean_ma_eta_sd_z")
      }
    } else if (!"mean_ma_mean_prob_sd_z" %in% names(newdata)) {
      stop("bg_ma_model was fit with use_me=TRUE but newdata is missing mean_ma_mean_prob_sd_z")
    }
  }

  newdata
}

# Negligible measurement-error sd: brms then draws the latent covariate
# essentially at the supplied value instead of re-sampling around it.
BG_LATENT_ETA_SD_Z <- 1e-6

#' Posterior draw indices for pairing BG draws with upstream MA draws.
#' Returns at most `n_needed` ids, evenly spread over the BG posterior, so that
#' draw d of the BG model is paired with draw d of the MA model. The two are
#' independent posteriors, so any fixed pairing is a valid joint Monte Carlo
#' sample; what matters is that the pairing is fixed rather than re-randomised.
.bg_aligned_draw_ids <- function(bg_ma_model, n_needed) {
  n_total <- brms::ndraws(bg_ma_model)
  n <- min(as.integer(n_needed), n_total)
  if (n >= n_total) seq_len(n_total) else unique(round(seq(1, n_total, length.out = n)))
}

#' Expected BG count without brms re-sampling the measurement-error covariate.
#'
#' The BG model enters the local MA probability as
#' `me(mean_ma_eta_z, mean_ma_eta_sd_z)`. At prediction time brms draws a fresh
#' latent eta per row from N(mean_ma_eta_z, mean_ma_eta_sd_z), independently for
#' every row and every draw. That does not suit this pipeline in two ways:
#'
#'  1. The MA posterior has already been drawn upstream (inla_ma_epred gives
#'     ndraws x npoints of correlated eta). Collapsing it to (mean, sd) and
#'     letting brms re-expand it replaces a spatially and temporally correlated
#'     posterior with white noise, so sums over dates or points get the wrong
#'     uncertainty (independent noise averages out; the real field does not).
#'  2. For a conditional effect (a curve meant to be evaluated at a given eta)
#'     the re-sampling turns the curve into a draw from the measurement model:
#'     the 90% band is dominated by simulation noise rather than posterior
#'     uncertainty (curves from two seeds correlated 0.08) and the log link
#'     inflates the mean of that band. On mapped surfaces the marginal
#'     per-point value is unaffected (the sd supplied is the true per-point sd);
#'     only the correlation structure of point 1 is at stake there.
#'
#' This helper predicts at the latent value instead. Pass `eta_draws` to
#' propagate the real MA posterior: because the link is log and the me() term is
#' linear in the predictor, the draw-aligned expectation is exactly
#'   E_d,i = E_d,i(at eta_ref) * exp(b_d * (eta_z_{d,i} - eta_z_ref_i)),
#' so one posterior_epred call plus an elementwise multiply gives the correct
#' answer with correlated MA uncertainty and no Jensen inflation.
#'
#' @param bg_ma_model Fitted BG brmsfit.
#' @param newdata Prediction rows (raw or already through
#'   `prepare_newdata_for_bg_model()`, see `prepared`).
#' @param eta_draws Optional ndraws x nrow(newdata) matrix of MA eta draws on
#'   the original (logit) scale, row d aligned with `draw_ids[d]`. When given,
#'   `newdata$mean_ma_mean_eta` must be `colMeans(eta_draws)`.
#' @param draw_ids,ndraws Posterior draws to use. `draw_ids` is required for
#'   alignment when `eta_draws` is supplied; it is derived from `ndraws` if not
#'   given.
#' @param re_formula,allow_new_levels Passed to brms::posterior_epred().
#' @param prepared TRUE when `newdata` has already been through prepare_newdata_for_bg_model().
#' @param eta_clamp_prob The prediction cap: the quantile of the training eta at which the predictor
#'   is capped, in (0.5, 1]; NULL takes the model's own, and a model without one is not capped.
#' @return ndraws x nrow(newdata) matrix of expected counts.
bg_epred_latent_eta <- function(bg_ma_model, newdata, eta_draws = NULL,
                                draw_ids = NULL, ndraws = NULL,
                                re_formula = NA, allow_new_levels = TRUE,
                                prepared = FALSE, eta_clamp_prob = NULL) {
  nd <- if (isTRUE(prepared)) newdata else prepare_newdata_for_bg_model(bg_ma_model, newdata)
  for (.sdcol in c("mean_ma_eta_sd_z", "mean_ma_mean_prob_sd_z")) {
    if (.sdcol %in% names(nd)) nd[[.sdcol]] <- BG_LATENT_ETA_SD_Z
  }
  # Clamp: the count model is log-linear in the MA eta and the
  # lattice runs far beyond the trap-supported range (training max 2.0 logit,
  # lattice point-days up to 6.3), so eta is held inside the training quantiles
  # at prediction on every count path -- the reference eta here and the eta
  # draws below, both sides. The level comes from the fit (set_bg_eta_clamp(),
  # applied to BG_MODEL_MAIN by the pipeline) unless given explicitly; a fit
  # without the attribute is not clamped.
  .cl <- .bg_eta_clamp_limits(bg_ma_model, eta_clamp_prob)
  .ref_clamped <- rep(FALSE, nrow(nd)); .ref_hi <- .ref_clamped; .ref_lo <- .ref_clamped
  if (!is.null(.cl) && "mean_ma_eta_z" %in% names(nd)) {
    .z <- as.numeric(nd$mean_ma_eta_z)
    .ref_hi <- is.finite(.z) & .z > .cl$hi_z; .ref_lo <- is.finite(.z) & .z < .cl$lo_z
    .ref_clamped <- .ref_hi | .ref_lo
    nd$mean_ma_eta_z <- pmin(pmax(.z, .cl$lo_z), .cl$hi_z)
  }

  n_total <- brms::ndraws(bg_ma_model)
  if (is.null(draw_ids)) {
    n <- if (is.null(ndraws)) n_total else min(as.integer(ndraws), n_total)
    draw_ids <- if (n >= n_total) seq_len(n_total) else
      unique(round(seq(1, n_total, length.out = n)))
  }

  ep <- brms::posterior_epred(bg_ma_model, newdata = nd, re_formula = re_formula,
                              allow_new_levels = allow_new_levels, draw_ids = draw_ids)
  if (is.null(eta_draws)) {
    attr(ep, "eta_clamp") <- .cl
    attr(ep, "clamped_row_share") <- as.numeric(.ref_clamped)
    attr(ep, "clamped_row_share_hi") <- as.numeric(.ref_hi)   # above the cap: the side that matters
    attr(ep, "clamped_row_share_lo") <- as.numeric(.ref_lo)   # below the floor: harmless (winter)
    return(ep)
  }

  eta_draws <- as.matrix(eta_draws)
  if (nrow(eta_draws) != length(draw_ids) || ncol(eta_draws) != nrow(nd)) {
    stop(sprintf(paste0("bg_epred_latent_eta(): eta_draws is %dx%d but %d draws x %d rows ",
                        "were requested; row d of eta_draws must pair with draw_ids[d]."),
                 nrow(eta_draws), ncol(eta_draws), length(draw_ids), nrow(nd)))
  }
  me_var <- grep("^bsp_me", brms::variables(bg_ma_model), value = TRUE)
  if (length(me_var) != 1L) {
    stop("bg_epred_latent_eta(): expected exactly one bsp_me* coefficient, found ",
         length(me_var))
  }
  b <- as.numeric(as.matrix(bg_ma_model, variable = me_var))[draw_ids]

  scalers <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)
  eta_mu <- scalers$mean_ma_eta$mean; eta_sd <- scalers$mean_ma_eta$sd
  if (!is.finite(eta_sd) || eta_sd <= 0) eta_sd <- 1
  eta_z_draws <- (eta_draws - eta_mu) / eta_sd
  .row_share <- rep(0, ncol(eta_z_draws)); .row_hi <- .row_share; .row_lo <- .row_share
  if (!is.null(.cl)) {
    .row_hi <- colMeans(eta_z_draws > .cl$hi_z)        # share of draws above the cap, per row
    .row_lo <- colMeans(eta_z_draws < .cl$lo_z)        # share of draws below the floor, per row
    .row_share <- .row_hi + .row_lo
    eta_z_draws <- pmin(pmax(eta_z_draws, .cl$lo_z), .cl$hi_z)
  }
  delta <- sweep(eta_z_draws, 2L, as.numeric(nd$mean_ma_eta_z), "-")
  out <- ep * exp(b * delta)   # b is length-ndraws: recycles down the draw dimension
  attr(out, "eta_clamp") <- .cl
  attr(out, "clamped_row_share") <- .row_share
  attr(out, "clamped_row_share_hi") <- .row_hi
  attr(out, "clamped_row_share_lo") <- .row_lo
  out
}

#' Clamp limits for the MA eta at prediction.
#'
#' `prob` (default: the fit's `bg_eta_clamp_prob` attribute, set by
#' set_bg_eta_clamp(); NULL = no clamp) gives the two-sided quantiles of the
#' training eta_z between which predictions are held: 0.99 = the 1st and 99th
#' percentiles (a cap of about 20 females per trap-day at
#' the me() slope), 1 = the training range. Returns NULL when no clamp applies.
.bg_eta_clamp_limits <- function(bg_ma_model, prob = NULL) {
  if (is.null(prob)) prob <- attr(bg_ma_model, "bg_eta_clamp_prob", exact = TRUE)
  if (is.null(prob) || !is.finite(prob)) return(NULL)
  prob <- as.numeric(prob)
  if (prob <= 0.5 || prob > 1) stop("bg eta clamp: eta_clamp_prob must be in (0.5, 1], got ", prob)
  z <- attr(bg_ma_model, "bg_eta_train_z", exact = TRUE)
  if (is.null(z)) z <- bg_ma_model$data$mean_ma_eta_z
  z <- as.numeric(z); z <- z[is.finite(z)]
  if (!length(z)) stop("bg eta clamp: the fit carries no training eta_z")
  lo <- unname(stats::quantile(z, 1 - prob)); hi <- unname(stats::quantile(z, prob))
  sc <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)
  mu <- sc$mean_ma_eta$mean; sd <- sc$mean_ma_eta$sd
  list(prob = prob, lo_z = lo, hi_z = hi, lo_eta = lo * sd + mu, hi_eta = hi * sd + mu, n_train = length(z))
}

#' Attach the prediction clamp to a BG fit (the alias target BG_MODEL_MAIN does
#' this with the pipeline's `bg_eta_clamp_prob`), keeping the raw fit target --
#' and therefore the LOO ladder's rung on it -- untouched. Stores the training
#' eta_z so the limits do not depend on the data frame travelling with the fit.
set_bg_eta_clamp <- function(bg_ma_model, prob) {
  if (is.null(prob) || !is.finite(prob)) return(bg_ma_model)
  z <- as.numeric(bg_ma_model$data$mean_ma_eta_z); z <- sort(z[is.finite(z)])
  attr(bg_ma_model, "bg_eta_clamp_prob") <- as.numeric(prob)
  attr(bg_ma_model, "bg_eta_train_z") <- z
  bg_ma_model
}

#' The clamp as the article quotes it: limits and the cap in expected females
#' at one trap-day and at the mean deployment length (population level).
make_bg_eta_clamp_table <- function(bg_ma_model) {
  cl <- .bg_eta_clamp_limits(bg_ma_model)
  if (is.null(cl)) return(data.frame(prob = NA_real_, note = "no clamp attribute on the fit"))
  sc <- attr(bg_ma_model, "bg_ma_model_scalers", exact = TRUE)
  cap_at <- function(z, effort) {
    nd <- data.frame(mean_ma_eta_z = z, mean_ma_eta_sd_z = BG_LATENT_ETA_SD_Z,
                     trapping_effort = effort, trap_year = "x", stringsAsFactors = FALSE)
    if (bg_model_has_zi_signal(bg_ma_model)) nd$st_log_z <- bg_ref_st_log_z(bg_ma_model, "max")   # cap = upper bound: zero inflation at its smallest
    nd <- prepare_newdata_for_bg_model(bg_ma_model, nd)
    nd$mean_ma_eta_z <- z
    ep <- bg_epred_latent_eta(bg_ma_model, nd, re_formula = NA, prepared = TRUE, eta_clamp_prob = cl$prob)
    c(mean = mean(ep), median = stats::median(ep), q05 = unname(stats::quantile(ep, 0.05)), q95 = unname(stats::quantile(ep, 0.95)))
  }
  c1 <- cap_at(cl$hi_z, 1); cm <- cap_at(cl$hi_z, sc$trapping_effort$mean)
  data.frame(prob = cl$prob, lo_z = cl$lo_z, hi_z = cl$hi_z, lo_eta = cl$lo_eta, hi_eta = cl$hi_eta, n_train = cl$n_train,
             cap_per_trap_day_mean = c1[["mean"]], cap_per_trap_day_median = c1[["median"]],
             cap_per_trap_day_q05 = c1[["q05"]], cap_per_trap_day_q95 = c1[["q95"]],
             mean_effort_days = sc$trapping_effort$mean, cap_at_mean_effort_median = cm[["median"]])
}

#' Share of lattice point-days clamped, per year and in the July peak week,
#' from the yearly surfaces (each carries a per-point `share_clamped` column and
#' a per-date table as attribute "clamp_by_date").
make_bg_eta_clamped_shares <- function(year_preds) {
  if (!is.list(year_preds) || inherits(year_preds, "data.frame")) year_preds <- list(year_preds)
  rows <- lapply(year_preds, function(yp) {
    yp <- data.table::as.data.table(yp); if (!nrow(yp)) return(NULL)
    yy <- yp$year[1]
    by_date <- attr(yp, "clamp_by_date", exact = TRUE)
    peak <- NA_real_; peak_day <- as.Date(NA)
    if (!is.null(by_date) && nrow(by_date)) {
      by_date <- data.table::as.data.table(by_date)
      pk <- by_date$date[which.max(by_date$mean_count)]
      wk <- by_date[abs(as.numeric(date - pk)) <= 3]
      peak <- stats::weighted.mean(wk$share_clamped, wk$n_points); peak_day <- pk
      peak_hi <- if ("share_clamped_hi" %in% names(wk)) stats::weighted.mean(wk$share_clamped_hi, wk$n_points) else NA_real_
    } else peak_hi <- NA_real_
    hi_col <- if ("share_clamped_hi" %in% names(yp)) yp$share_clamped_hi else rep(NA_real_, nrow(yp))
    data.table::data.table(year = yy, n_points = nrow(yp),
      share_pointdays_clamped = mean(yp$share_clamped, na.rm = TRUE),          # both sides
      share_pointdays_above_cap = mean(hi_col, na.rm = TRUE),                  # the side that changes counts
      share_points_any_clamped = mean(yp$share_clamped > 0, na.rm = TRUE),
      peak_day = peak_day, share_peak_week_clamped = peak, share_peak_week_above_cap = peak_hi)
  })
  data.table::rbindlist(rows)[order(year)]
}

bg_model_requires_ma_sd <- function(bg_ma_model) {
  use_me_attr <- attr(bg_ma_model, "bg_ma_model_use_me", exact = TRUE)
  if (isTRUE(use_me_attr)) return(TRUE)

  ftxt <- tryCatch(paste(deparse(stats::formula(bg_ma_model)), collapse = " "), error = function(e) "")
  if (grepl("me\\(", ftxt)) return(TRUE)

  train <- tryCatch(bg_ma_model$data, error = function(e) NULL)
  if (!is.null(train) && "mean_ma_mean_prob_sd_z" %in% names(train)) return(TRUE)
  if (!is.null(train) && "mean_ma_eta_sd_z" %in% names(train)) return(TRUE)

  FALSE
}

summarise_draws_by_group <- function(draw_dt, group, probs = c(0.025, 0.975), prefix = "value", ci_label = 95) {
  draw_mat <- as.matrix(draw_dt)
  idx <- split(seq_len(nrow(draw_mat)), group)

  out <- data.table::rbindlist(lapply(names(idx), function(g) {
    this_rows <- idx[[g]]
    draw_means <- colMeans(draw_mat[this_rows, , drop = FALSE], na.rm = TRUE)
    data.table::data.table(
      group = g,
      mean = mean(draw_means, na.rm = TRUE),
      sd = stats::sd(draw_means, na.rm = TRUE),
      qlow = as.numeric(stats::quantile(draw_means, probs[1], na.rm = TRUE)),
      qhigh = as.numeric(stats::quantile(draw_means, probs[2], na.rm = TRUE))
    )
  }))

  out <- out %>%
    dplyr::rename(
      !!paste0(prefix, "_mean") := .data$mean,
      !!paste0(prefix, "_sd") := .data$sd,
      !!paste0(prefix, "_ci", ci_label, "ll") := .data$qlow,
      !!paste0(prefix, "_ci", ci_label, "ul") := .data$qhigh
    )

  out
}

#' Predict Mosquito Alert expectations aligned with BG trap sampling windows
#'
#' This is the MA -> BG hand-off: for each BG collection it summarises the MA
#' model over that collection's trapping window, producing the eta / eta_sd
#' columns the BG model is then fitted on.
#'
#' @param bg BG collections, one row per collection, with the trap and its trapping window.
#' @param sts_hourly_citywide_daily_preds Daily citywide smart-trap signal, joined to the days of each
#'   window by date (NULL: none).
#' @param M10 Fitted Mosquito Alert model used for posterior predictions
#' @param sts_daily_preds_agg Aggregated smart trap predictions
#' @param inla_seed Seed for INLA's posterior sampler when the MA model is an
#'   INLA fit. INLA does not use R's random number generator, so set.seed() alone
#'   would leave these draws -- and therefore the BG model's training data --
#'   different on every run. Passing a seed forces serial sampling, which INLA
#'   warns about; the warning is suppressed. NULL leaves the sampler unseeded.
#' @param fixed_asdm_se Mosquito Alert sampling effort at which the presence model is predicted (NULL:
#'   its median in the model's data, or 0.5).
#' @param ndraws Posterior draws.
#' @param ncores Cores (NULL: a variable `ncores` of the calling environment, else 1).
#' @return Tibble summarising MA expectations and probabilities per BG trap observation
make_ma_bg_preds_sds = function(
    bg,
    M10,
  sts_daily_preds_agg = NULL,
    sts_hourly_citywide_daily_preds = NULL,
    fixed_asdm_se = NULL,
    ndraws = 1000,
    ncores = NULL,
    inla_seed = 1L
) {

  if (is.null(ncores)) {
    ncores <- get0("ncores", envir = parent.frame(), inherits = TRUE)
  }
  if (is.null(ncores) || length(ncores) != 1 || !is.numeric(ncores) || !is.finite(ncores)) {
    ncores <- 1L
  }
  ncores <- max(1L, as.integer(ncores))

  if (is.null(fixed_asdm_se)) {
    fixed_asdm_se <- tryCatch(median(M10$data$asdm_sampling_effort, na.rm = TRUE), error = function(e) NA_real_)
    if (length(fixed_asdm_se) != 1 || !is.finite(fixed_asdm_se)) fixed_asdm_se <- 0.5
  }

  # INLA MA model: sample the latent field once up front and reuse the same
  # draws for every trap (the per-trap reconstruction is pure matrix algebra, so
  # this is both fast and fork-safe under mclapply). brms keeps its native path.
  is_inla <- is_inla_ma_model(M10)
  ma_inla_samples <- NULL
  if (is_inla) {
    # INLA's sampler does not use R's RNG (its default seed = 0 lets GMRFLib
    # pick one), so set.seed() alone would leave these draws -- and therefore
    # the eta / eta_sd columns handed to the BG model -- different on every run.
    # Pass the seed to INLA (this forces serial sampling; the warning says so).
    if (!is.null(inla_seed)) set.seed(inla_seed)
    ma_inla_samples <- suppressWarnings(INLA::inla.posterior.sample(
      ndraws, M10$fit,
      seed = if (is.null(inla_seed)) 0L else as.integer(inla_seed), verbose = FALSE))
  }

  # Precompute citywide covariate table (date -> st_hr_total_pp, st_hr_total_pp_sd) if provided.
  citywide_add <- NULL
  if (!is.null(sts_hourly_citywide_daily_preds) && nrow(sts_hourly_citywide_daily_preds) > 0) {
    citywide_add <- extract_st_citywide_daily_covs(sts_hourly_citywide_daily_preds)

    citywide_add <- citywide_add %>%
      dplyr::mutate(
        st_hr_total_pp_sd = dplyr::if_else(
          is.na(.data$st_hr_total_pp_sd) | .data$st_hr_total_pp_sd <= 0,
          0.01,
          .data$st_hr_total_pp_sd
        )
      )
  }

  results_list <- parallel::mclapply(seq_len(nrow(bg)), function(i) {
    tryCatch({
      message_parallel(i)

      this_bg <- bg[i, ]
      this_end_date <- lubridate::as_date(this_bg$date)
      effort_days <- suppressWarnings(floor(as.numeric(this_bg$trapping_effort)))
      if (!is.finite(effort_days) || effort_days < 0) effort_days <- 0
      effort_days <- as.integer(effort_days)
      this_start_date <- this_end_date - effort_days
      this_dist_nearest_private_green <- this_bg$dist_nearest_private_green
      this_water_drain_zone500 <- if (!is.null(this_bg$water_drain_zone500)) this_bg$water_drain_zone500 else NA

      these_dates <- seq.Date(from = this_start_date, to = this_end_date, by = "day")

      this_sts_daily_preds <- NULL

      if (!is.null(sts_daily_preds_agg) && nrow(sts_daily_preds_agg) > 0) {
        this_sts_daily_preds <- sts_daily_preds_agg %>%
          dplyr::filter(.data$date %in% these_dates)
      } else {
        # No daily smart-trap table supplied: build a minimal daily frame.
        # st_imp is only used for the derived ma_st_* summaries; set a
        # neutral constant to keep the output columns stable.
        this_sts_daily_preds <- tibble::tibble(date = these_dates) %>%
          dplyr::mutate(st_imp = 1)
      }

      this_sts_daily_preds <- this_sts_daily_preds %>%
        dplyr::mutate(
          date = lubridate::as_date(.data$date),
          end_date = this_end_date,
          females = this_bg$females,
          trap_name_lon_lat = this_bg$trap_name_lon_lat,
          SE = 0.5,
          grid_ID = this_bg$grid_ID,
          BARRI = this_bg$BARRI,
          SEC_CENS = this_bg$SEC_CENS,
          code_2018 = this_bg$code_2018,
          year = lubridate::year(.data$date),
          dist_nearest_private_green = this_dist_nearest_private_green,
          water_drain_zone500 = this_water_drain_zone500,
          asdm_sampling_effort = fixed_asdm_se,
          barri_tract = paste0(.data$BARRI, "_", .data$SEC_CENS)
        )

      if (!"st_imp" %in% names(this_sts_daily_preds)) {
        this_sts_daily_preds$st_imp <- 1
      }

      if (!is.null(citywide_add)) {
        this_sts_daily_preds <- this_sts_daily_preds %>%
          dplyr::left_join(citywide_add, by = "date")
      }

      if ("st_hr_total_pp" %in% names(this_sts_daily_preds) && "st_hr_total_pp_sd" %in% names(this_sts_daily_preds)) {
        this_sts_daily_preds <- this_sts_daily_preds %>%
          dplyr::filter(is.finite(.data$st_hr_total_pp), is.finite(.data$st_hr_total_pp_sd))
      }

      if (nrow(this_sts_daily_preds) == 0) {
        stop(
          "No valid dates for trap ", this_bg$trap_name_lon_lat,
          " on end_date ", as.character(this_end_date),
          " after aligning to available MA/ST covariates."
        )
      }

      this_sts_daily_preds <- prepare_newdata_for_ma_model(M10, this_sts_daily_preds)

      if (is_inla) {
        # Drop-in for posterior_epred(): ndraws x ndates P(presence) draws,
        # sharing one latent sample so the within-trap aggregation is coherent.
        ma_pred <- inla_ma_epred(M10, this_sts_daily_preds, .samples = ma_inla_samples)
        # eta on the logit scale, recovered exactly from the probability draws.
        ma_eta <- qlogis(pmin(pmax(ma_pred, 1e-6), 1 - 1e-6))
      } else {
        ma_pred <- posterior_epred(
          M10,
          newdata = this_sts_daily_preds,
          allow_new_levels = TRUE,
          sample_new_levels = "gaussian",
          ndraws = ndraws
        )

        ma_eta <- posterior_linpred(
          M10,
          newdata = this_sts_daily_preds,
          allow_new_levels = TRUE,
          sample_new_levels = "gaussian",
          ndraws = ndraws,
          transform = FALSE
        )
      }

      ma_prob_summary <- ma_pred %>%
        t() %>%
        as.data.frame() %>%
        as_tibble() %>%
        bind_cols(this_sts_daily_preds %>% dplyr::select(trap_name_lon_lat, date, dplyr::any_of("st_imp"))) %>%
        pivot_longer(cols = -c(trap_name_lon_lat, date, st_imp)) %>%
        mutate(ma_st = st_imp * value) %>%
        group_by(trap_name_lon_lat, name) %>%
        summarise(
          ma_st_expected = sum(ma_st),
          log_ma_st_expected = log(ma_st_expected),
          ihs_ma_st_expected = ihs(ma_st_expected),
          ma_expected = sum(value),
          ma_cumulative_prob = 1 - prod(1 - value),
          ma_mean_prob = mean(value),
          ma_mean_logodds = mean(value / (1 - value)),
          ma_mean_log_prob = mean(log(value)),
          .groups = "drop"
        ) %>%
        group_by(trap_name_lon_lat) %>%
        summarise(
          mean_ma_st_expected = mean(ma_st_expected),
          mean_ma_st_expected_sd = sd(ma_st_expected),
          mean_log_ma_st_expected = mean(log_ma_st_expected),
          mean_log_ma_st_expected_sd = sd(log_ma_st_expected),
          mean_ihs_ma_st_expected = mean(ihs_ma_st_expected),
          mean_ihs_ma_st_expected_sd = sd(ihs_ma_st_expected),
          mean_ma_expected = mean(ma_expected),
          mean_ma_expected_sd = sd(ma_expected),
          mean_ma_mean_prob = mean(ma_mean_prob),
          mean_ma_mean_prob_sd = sd(ma_mean_prob),
          mean_ma_cumulative_prob = mean(ma_cumulative_prob),
          mean_ma_cumulative_prob_sd = sd(ma_cumulative_prob),
          mean_ma_mean_logodds = mean(ma_mean_logodds),
          mean_ma_mean_logodds_sd = sd(ma_mean_logodds),
          mean_ma_mean_log_prob = mean(ma_mean_log_prob),
          mean_ma_mean_log_prob_sd = sd(ma_mean_log_prob),
          .groups = "drop"
        )

      ma_eta_summary <- ma_eta %>%
        t() %>%
        as.data.frame() %>%
        as_tibble() %>%
        bind_cols(this_sts_daily_preds %>% dplyr::select(trap_name_lon_lat, date)) %>%
        pivot_longer(cols = -c(trap_name_lon_lat, date)) %>%
        group_by(trap_name_lon_lat, name) %>%
        summarise(
          ma_mean_eta = mean(value),
          .groups = "drop"
        ) %>%
        group_by(trap_name_lon_lat) %>%
        summarise(
          mean_ma_mean_eta = mean(ma_mean_eta),
          mean_ma_mean_eta_sd = sd(ma_mean_eta),
          .groups = "drop"
        )

      ma_prob_summary %>%
        dplyr::left_join(ma_eta_summary, by = "trap_name_lon_lat") %>%
        mutate(date = this_end_date)
    }, error = function(e) {
      structure(
        list(i = i, trap = tryCatch(bg$trap_name_lon_lat[i], error = function(e2) NA_character_), msg = conditionMessage(e)),
        class = "ma_bg_preds_sds_error"
      )
    })
  }, mc.cores = if (is_inla) ncores else 1)  # brms epred fork-unsafe on macOS; INLA path is fork-safe

  is_err <- vapply(results_list, inherits, logical(1), "ma_bg_preds_sds_error")
  if (any(is_err)) {
    first <- results_list[[which(is_err)[1]]]
    stop(
      "make_ma_bg_preds_sds() failed for bg row ", first$i,
      " (trap_name_lon_lat=", first$trap, ") : ", first$msg
    )
  }

  dplyr::bind_rows(results_list)
}

# Predict BG trap time series ####

# Sampling Effort Predictions ####
#' Predict Mosquito Alert sampling effort on the lattice
#' @param trs_daily Daily training data for the ASDM model
#' @param these_pred_points Prediction lattice with socio-demographic features
#' @param asdm_main Fitted sampling effort model
#' @return Tibble of ASDM predictions for each lattice point and year
make_asdm_preds = function(trs_daily, these_pred_points, asdm_main){
  
  malert_se = trs_daily %>% mutate(year = year(date)) %>% group_by(TigacellID, year) %>% summarise(SE_expected = sum(SE_expected, na.rm=TRUE), SE = mean(SE, na.rm=TRUE))  # sum: the ASDM's training scale (see make_asdm_training_data_local())
  
  
  these_asdm_pred_points = these_pred_points %>% rename(p_singlehh = porcentaje_de_hogares_unipersonales, mean_age = average_age_of_the_population, mean_rent_consumption_unit = mediana_de_la_renta_por_unidad_de_consumo, popd = pop_density) %>% mutate(id_item = "X") %>% mutate(TigacellID = make_samplingcell_ids(lon, lat, .025)) %>% dplyr::select(-SE) 
  
  asdm_preds = bind_rows(lapply(unique(malert_se$year), function(this_year){
    print(this_year)
    this_year_asdm_pred_points = these_asdm_pred_points %>% mutate(year = this_year) %>% left_join(malert_se, by = c("TigacellID", "year")) 
    this_year_asdm_pred_points$SE[which(is.na(this_year_asdm_pred_points$SE))] = 0
    this_year_asdm_pred_points$SE_expected[which(is.na(this_year_asdm_pred_points$SE_expected))] = 0
    
    asdm_pred = apply(posterior_epred(asdm_main, newdata = this_year_asdm_pred_points, allow_new_levels = TRUE, re_formula = NA, ndraws = 500), 2, function(x) mean(x))
    
    this_year_asdm_pred_points = this_year_asdm_pred_points %>% mutate(asdm_pred = asdm_pred, asdm_sampling_effort = asdm_pred)
    
  }))
  
  return(asdm_preds)
  
}


# predict BG on 20m lattice ####

# yearly BG preds on lattice (integrate over every date within each year) ####

#' Predict yearly-integrated BG trap counts for one year, for every lattice point
#'
#' Predicts the BG (suction-trap) expected count on every date in `this_year`
#' for every lattice point and integrates over dates to obtain an annual total
#' (and mean-daily) expected count with posterior uncertainty.
#'
#' Runs serially (no `mclapply`/forking). A space-time brms MA model
#' (`t2(lon, lat, year)`) deadlocks under `fork()` on macOS (Accelerate BLAS is
#' not fork-safe), so heavy parallelism must be at the target level (branch this
#' over years with `tar_map` and run with a process-based backend such as
#' `future` multisession), not via in-process forking.
#'
#' @param this_year Integer year to predict (model trained on 2018:2025).
#' @param these_pred_points Prepared lattice points (one year's worth is enough;
#'   spatial covariates used here are year-invariant and `year` is overridden).
#' @param M10 The Mosquito Alert model fit on all data (`MA_MODEL_MAIN`).
#' @param bg_ma_model The BG trap model fit on all data (`BG_MODEL_MAIN`).
#' @param fixed_asdm_se Scalar ASDM sampling effort applied to all points.
#' @param sts_hourly_citywide_daily_preds_predictive Citywide daily ST covariates.
#' @param MA_daily_total Daily Mosquito Alert totals (for the 7-day rolling sum).
#' @param window_days Rolling window (days) for the MA total (default 7).
#' @param chunksize Points per posterior_epred call (memory control; default 500).
#' @param ndraws Posterior draws (default 200).
#' @param progress_dir Folder for a per-year progress log (NULL for none).
#' @return data.table with per-point yearly MA and BG summaries for `this_year`.
make_bg_year_preds_one_year = function(this_year,
                                       these_pred_points, M10, bg_ma_model, fixed_asdm_se,
                                       sts_hourly_citywide_daily_preds_predictive,
                                       MA_daily_total,
                                       window_days = 7,
                                       chunksize = 500, ndraws = 200,
                                       progress_dir = "scratch/bg_year_progress"){

  data.table::setDTthreads(1L)
  this_year <- as.integer(this_year)
  chunksize <- max(1L, as.integer(chunksize))
  ndraws <- as.integer(ndraws)

  prog_file <- NULL
  if (!is.null(progress_dir)) {
    dir.create(progress_dir, showWarnings = FALSE, recursive = TRUE)
    prog_file <- file.path(progress_dir, paste0("y", this_year, ".log"))
  }
  plog <- function(...) {
    line <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...))
    if (!is.null(prog_file)) cat(line, "\n", file = prog_file, append = TRUE, sep = "")
    message(line)
  }

  ## --- citywide daily covariates for this year (shared across all points on a date) ---
  st_daily <- extract_st_citywide_daily_covs(sts_hourly_citywide_daily_preds_predictive) %>%
    dplyr::mutate(date = lubridate::as_date(.data$date))
  if (!all(c("st_hr_total_pp", "st_hr_total_pp_sd") %in% names(st_daily))) {
    stop("make_bg_year_preds_one_year(): citywide ST covariates lack st_hr_total_pp/st_hr_total_pp_sd")
  }
  ma_covs <- MA_daily_total %>%
    dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
    dplyr::arrange(.data$date) %>%
    dplyr::mutate(MA_total = dplyr::coalesce(.data$MA_total, 0)) %>%
    dplyr::mutate(MA_total_7d = data.table::frollsum(.data$MA_total, n = window_days, align = "right")) %>%
    dplyr::transmute(date = .data$date, MA_total_7d = dplyr::coalesce(.data$MA_total_7d, 0))

  these_dates <- st_daily %>%
    dplyr::left_join(ma_covs, by = "date") %>%
    dplyr::mutate(MA_total_7d = dplyr::coalesce(.data$MA_total_7d, 0),
                  MA_total_7d_zero = .data$MA_total_7d == 0) %>%
    dplyr::filter(lubridate::year(.data$date) == this_year) %>%
    dplyr::select(date, st_hr_total_pp, st_hr_total_pp_sd, MA_total_7d, MA_total_7d_zero) %>%
    dplyr::arrange(.data$date)
  ndates <- nrow(these_dates)
  if (ndates == 0) {
    warning("make_bg_year_preds_one_year(): year=", this_year, " has no dates; returning empty")
    return(data.table::data.table())
  }

  ## --- spatial lattice (drop geometry; spatial covariates are year-invariant here) ---
  base_pts <- these_pred_points
  if (inherits(base_pts, "sf")) base_pts <- sf::st_drop_geometry(base_pts)
  base_pts <- data.table::as.data.table(data.table::copy(base_pts))
  if ("geometry" %in% names(base_pts)) base_pts[, geometry := NULL]
  base_pts[, asdm_sampling_effort := fixed_asdm_se]
  base_pts[, trapping_effort := 1]
  base_pts[, trap_year := "x"]
  base_pts[, point_id := .I]
  keep_cols <- intersect(
    c("point_id", "lon", "lat", "grid_ID", "code_2018", "BARRI", "SEC_CENS",
      "dist_nearest_private_green", "presence", "asdm_sampling_effort",
      "trapping_effort", "trap_year"),
    names(base_pts)
  )
  base_pts <- base_pts[, ..keep_cols]
  meta_cols <- intersect(c("point_id", "lon", "lat", "grid_ID", "code_2018", "BARRI"), names(base_pts))

  n <- nrow(base_pts)
  # Randomize point -> chunk assignment. The lattice arrives in raster scan
  # order, so contiguous chunks are spatial bands of rows; because each chunk
  # samples its own posterior draws independently, the chunk-level Monte-Carlo
  # differences otherwise imprint as artificial horizontal streaks in the maps.
  # Shuffling breaks the alignment so any residual MC noise is spatially white.
  set.seed(20260702L + this_year)
  base_pts <- base_pts[sample.int(n)]
  starts <- seq(1L, n, by = chunksize)

  q025 <- function(x) stats::quantile(x, 0.025, names = FALSE, na.rm = TRUE)
  q975 <- function(x) stats::quantile(x, 0.975, names = FALSE, na.rm = TRUE)
  q05  <- function(x) stats::quantile(x, 0.05,  names = FALSE, na.rm = TRUE)
  q95  <- function(x) stats::quantile(x, 0.95,  names = FALSE, na.rm = TRUE)

  message("make_bg_year_preds_one_year(): year=", this_year, " (", ndates, " dates, ", n, " points, ",
          length(starts), " chunks)")
  plog("START year=%d: %d dates, %d points, %d chunks (chunksize=%d, ndraws=%d)",
       this_year, ndates, n, length(starts), chunksize, ndraws)

  ## --- serial loop over point chunks (fork-free) ---
  # One seeded MA draw per year, shared by every chunk, so the same field does
  # not carry different noise from chunk to chunk.
  .ma_samples_year <- if (exists("is_inla_ma_model") && is_inla_ma_model(M10))
    inla_sample_seeded(M10$fit, ndraws, seed = 1L, verbose = FALSE) else NULL
  chunk_results <- lapply(seq_along(starts), function(k){
    i <- starts[k]
    idx <- i:min(n, i + chunksize - 1L)
    chunk <- base_pts[idx]
    npts <- nrow(chunk)
    if (k %% 20 == 0 || k <= 2) plog("year %d chunk %d/%d", this_year, k, length(starts))

    # point-major, date-minor expansion (each point block = all dates)
    nd <- tidyr::expand_grid(chunk, these_dates) %>% data.table::as.data.table()
    nd[, year := this_year]
    nd <- prepare_newdata_for_ma_model(M10, nd)

    ep <- if (exists("is_inla_ma_model") && is_inla_ma_model(M10)) {
      inla_ma_epred(M10, nd, ndraws = ndraws, .samples = .ma_samples_year)
    } else {
      posterior_epred(M10, newdata = nd, allow_new_levels = TRUE,
                      sample_new_levels = "gaussian", ndraws = ndraws)
    }
    # ep = invlogit(eta) per draw for the Bernoulli MA model, so the MA linear
    # predictor (eta) is recovered exactly via qlogis -- no second posterior call.
    eta_draws <- qlogis(pmin(pmax(ep, 1e-6), 1 - 1e-6))
    nd[, mean_ma_mean_prob := colMeans(ep)]
    nd[, mean_ma_mean_prob_sd := matrixStats::colSds(ep)]
    nd[, mean_ma_mean_eta := colMeans(eta_draws)]
    nd[, mean_ma_mean_eta_sd := matrixStats::colSds(eta_draws)]

    nd <- prepare_newdata_for_bg_model(bg_ma_model, nd)
    # Propagate the MA posterior we just drew (eta_draws, correlated across
    # points and dates) instead of letting brms re-sample the me() covariate as
    # independent per-row noise. The marginal per-point value is the same either
    # way; what independent noise destroys is the correlation, which makes sums
    # over dates about 3x too confident (for one point over 30 days, a
    # season-total sd of 62.6 instead of 177; SNR 4.35 instead of 1.55).
    # Draw d of the BG posterior is paired with row d of eta_draws.
    bg_draw_ids <- .bg_aligned_draw_ids(bg_ma_model, nrow(eta_draws))
    bg <- bg_epred_latent_eta(bg_ma_model, nd, eta_draws = eta_draws[seq_along(bg_draw_ids), , drop = FALSE],
                              draw_ids = bg_draw_ids, re_formula = NA, prepared = TRUE)

    # integrate over dates within the year, per posterior draw, per point.
    .rs <- attr(bg, "clamped_row_share", exact = TRUE); if (is.null(.rs)) .rs <- rep(0, ncol(bg))
    .rh <- attr(bg, "clamped_row_share_hi", exact = TRUE); if (is.null(.rh)) .rh <- rep(0, ncol(bg))
    .cbd <- data.table::data.table(date = nd$date, mean_count = colMeans(bg), share_clamped = .rs, share_clamped_hi = .rh)[
      , .(mean_count = mean(mean_count), share_clamped = mean(share_clamped), share_clamped_hi = mean(share_clamped_hi), n_points = .N), by = date]
    cols_for_pt <- function(p) ((p - 1L) * ndates + 1L):(p * ndates)
    bg_sum_draws <- vapply(seq_len(npts), function(p) rowSums(bg[, cols_for_pt(p), drop = FALSE]),
                           numeric(nrow(bg)))
    ma_mean_draws <- vapply(seq_len(npts), function(p) rowMeans(ep[, cols_for_pt(p), drop = FALSE]),
                            numeric(nrow(ep)))
    ma_eta_mean_draws <- vapply(seq_len(npts), function(p) rowMeans(eta_draws[, cols_for_pt(p), drop = FALSE]),
                                numeric(nrow(eta_draws)))
    if (is.null(dim(bg_sum_draws))) bg_sum_draws <- matrix(bg_sum_draws, nrow = nrow(bg))
    if (is.null(dim(ma_mean_draws))) ma_mean_draws <- matrix(ma_mean_draws, nrow = nrow(ep))
    if (is.null(dim(ma_eta_mean_draws))) ma_eta_mean_draws <- matrix(ma_eta_mean_draws, nrow = nrow(eta_draws))

    res <- chunk[, ..meta_cols]
    res[, year := this_year]
    res[, n_dates := ndates]
    res[, bg_count_year_sum := colMeans(bg_sum_draws)]
    res[, bg_count_year_sum_sd := matrixStats::colSds(bg_sum_draws)]
    res[, bg_count_year_sum_ci95ll := apply(bg_sum_draws, 2, q025)]
    res[, bg_count_year_sum_ci95ul := apply(bg_sum_draws, 2, q975)]
    res[, bg_count_year_sum_ci90ll := apply(bg_sum_draws, 2, q05)]
    res[, bg_count_year_sum_ci90ul := apply(bg_sum_draws, 2, q95)]
    res[, bg_count_day_mean := bg_count_year_sum / ndates]
    res[, ma_prob_year_mean := colMeans(ma_mean_draws)]
    res[, ma_prob_year_mean_sd := matrixStats::colSds(ma_mean_draws)]
    res[, ma_prob_year_mean_ci95ll := apply(ma_mean_draws, 2, q025)]
    res[, ma_prob_year_mean_ci95ul := apply(ma_mean_draws, 2, q975)]
    res[, ma_eta_year_mean := colMeans(ma_eta_mean_draws)]
    res[, ma_eta_year_mean_sd := matrixStats::colSds(ma_eta_mean_draws)]
    res[, share_clamped := vapply(seq_len(npts), function(p) mean(.rs[cols_for_pt(p)]), numeric(1))]
    res[, share_clamped_hi := vapply(seq_len(npts), function(p) mean(.rh[cols_for_pt(p)]), numeric(1))]
    attr(res, "clamp_by_date") <- .cbd
    res
  })

  plog("DONE year=%d: %d points predicted", this_year, n)
  out <- data.table::rbindlist(chunk_results)
  # per-date clamp shares and mean counts, pooled over chunks (weights = points per chunk)
  cbd <- data.table::rbindlist(lapply(chunk_results, attr, "clamp_by_date", exact = TRUE))
  if (nrow(cbd)) cbd <- cbd[, .(mean_count = stats::weighted.mean(mean_count, n_points),
                                 share_clamped = stats::weighted.mean(share_clamped, n_points),
                                 share_clamped_hi = stats::weighted.mean(share_clamped_hi, n_points), n_points = sum(n_points)), by = date][order(date)]
  attr(out, "clamp_by_date") <- cbd
  attr(out, "eta_clamp") <- .bg_eta_clamp_limits(bg_ma_model)
  out
}

# predict MA and BG on dates-barri combinations
#' Predict MA and BG trajectories for several barris on a single date
#' @param these_barris Character vector of barri IDs to summarise
#' @param this_date Date of interest
#' @param M10 The Mosquito Alert (presence) model.
#' @param bg_ma_model The BG trap (count) model.
#' @param these_pred_points Prediction points (of the lattice) with their covariates.
#' @param sts_hourly_citywide_daily_preds_predictive Daily citywide smart-trap signal, the covariate of
#'   both models, joined by date.
#' @param sts_daily_preds_agg An older daily smart-trap series (`st_imp`), used only when
#'   `sts_hourly_citywide_daily_preds_predictive` is NULL; with neither, the signal is set to 1.
#' @param MA_daily_total Daily totals of Mosquito Alert reports (date, MA_total); their sum over the
#'   window gives `MA_total_7d`, which is 0 when this is NULL.
#' @param ndraws Posterior draws.
#' @param ncores Cores for the chunked predictions.
#' @param window_days Length in days of the prediction window that ends on the date.
#' @param this_chunksize Prediction points per chunk (chunkified_predictions()).
#' @return Tibble with MA and BG summaries by barri for the specified window
predict_ma_bg_date_barris = function(M10,
                                     bg_ma_model,
                                     these_pred_points,
                                     these_barris,
                                     this_date,
                                     sts_daily_preds_agg = NULL,
                                     sts_hourly_citywide_daily_preds_predictive = NULL,
                                     MA_daily_total = NULL,
                                     ndraws = 1000,
                                     ncores = 16,
                                     window_days = 7,
                                     this_chunksize = 1000) {

  fixed_asdm_se <- NA_real_
  if (!is.null(M10$data) && "asdm_sampling_effort" %in% names(M10$data)) {
    fixed_asdm_se <- suppressWarnings(stats::median(as.numeric(M10$data$asdm_sampling_effort), na.rm = TRUE))
  }
  if (!is.finite(fixed_asdm_se)) fixed_asdm_se <- 0.5
  fixed_asdm_se <- min(max(fixed_asdm_se, 1e-6), 1 - 1e-6)
  these_pred_points$asdm_sampling_effort = fixed_asdm_se
  
  nrow_these_pred_points = nrow(these_pred_points)
  
  these_pred_points$trap_year = "x"
  these_pred_points$point_id = seq_len(nrow(these_pred_points))  # seq_len (not 1:n) is safe when 0 rows

  these_pred_points_selected_barris = these_pred_points %>% as_tibble() %>% filter(BARRI %in% these_barris)
  
    
    this_date_window = seq.Date(from = this_date - (window_days - 1),
                  to = this_date,
                  by = "day")

    this_dates_tbl <- tibble(date = this_date_window)

    if (!is.null(sts_hourly_citywide_daily_preds_predictive) && nrow(sts_hourly_citywide_daily_preds_predictive) > 0) {
      st_covs <- extract_st_citywide_daily_covs(sts_hourly_citywide_daily_preds_predictive) %>%
        dplyr::filter(.data$date %in% this_date_window) %>%
        dplyr::distinct(date, .keep_all = TRUE)
      this_dates_tbl <- left_join(this_dates_tbl, st_covs, by = "date")
    } else if (!is.null(sts_daily_preds_agg) && nrow(sts_daily_preds_agg) > 0) {
      legacy_covs <- sts_daily_preds_agg %>%
        dplyr::filter(.data$date %in% this_date_window & !is.na(.data$st_imp)) %>%
        dplyr::select(date, st_imp) %>%
        dplyr::distinct(date, .keep_all = TRUE)
      this_dates_tbl <- left_join(this_dates_tbl, legacy_covs, by = "date")
    } else {
      this_dates_tbl$st_imp <- 1
    }

    # Window days outside the signal record are dropped, never filled;
    # see .window_days_in_signal_record().
    this_dates_tbl <- .window_days_in_signal_record(this_dates_tbl, this_date, "predict_ma_bg_date_barris()")
    this_date_window <- this_dates_tbl$date
    if ("st_hr_total_pp_sd" %in% names(this_dates_tbl)) {
      this_dates_tbl$st_hr_total_pp_sd[!is.finite(this_dates_tbl$st_hr_total_pp_sd) | this_dates_tbl$st_hr_total_pp_sd <= 0] <- 0.01   # an sd, not a signal
    }

    if (!is.null(MA_daily_total) && nrow(MA_daily_total) > 0) {
      pre_start <- min(this_date_window) - (window_days - 1)

      ma_daily <- MA_daily_total %>%
        dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
        dplyr::mutate(MA_total = dplyr::coalesce(.data$MA_total, 0)) %>%
        dplyr::group_by(.data$date) %>%
        dplyr::summarise(MA_total = sum(.data$MA_total, na.rm = TRUE), .groups = "drop")

      date_grid <- tibble::tibble(date = seq(pre_start, max(this_date_window), by = "day"))

      ma_covs <- date_grid %>%
        dplyr::left_join(ma_daily, by = "date") %>%
        dplyr::mutate(MA_total = tidyr::replace_na(.data$MA_total, 0)) %>%
        dplyr::arrange(.data$date) %>%
        dplyr::mutate(MA_total_7d = roll_sum(.data$MA_total, n = window_days, fill = 0, align = "right")) %>%
        dplyr::select(date, MA_total_7d)

      this_dates_tbl <- left_join(this_dates_tbl, ma_covs, by = "date")
    }

    if (!"MA_total_7d" %in% names(this_dates_tbl)) this_dates_tbl$MA_total_7d <- 0
    this_dates_tbl <- this_dates_tbl %>%
      dplyr::mutate(
        MA_total_7d = dplyr::coalesce(.data$MA_total_7d, 0),
        MA_total_7d_zero = .data$MA_total_7d == 0
      )

    these_pred_points_this_date = these_pred_points_selected_barris %>%
      expand_grid(date = this_date_window) %>%
      left_join(this_dates_tbl, by = "date") %>%
      mutate(year = factor(year(date)), trapping_effort = 1) %>%
      as.data.table()

    these_pred_points_this_date <- prepare_newdata_for_ma_model(M10, these_pred_points_this_date)
    
    ma_preds = chunkified_predictions(
      pred_points = these_pred_points_this_date,
      model = M10,
      chunksize = this_chunksize,
      ndraws = ndraws,
      ncores = ncores,
      allow_new_levels = TRUE,
      message = TRUE,
      pass.message = paste0(this_date, " MA ")
    )
    
    ma_sd_needed <- bg_model_requires_ma_sd(bg_ma_model)
    # Recover MA eta = qlogis(P(presence)) so the BG me(eta) path has mean_ma_mean_eta (+ sd).
    ma_mat <- as.matrix(ma_preds)
    eta_mat <- qlogis(pmin(pmax(ma_mat, 1e-6), 1 - 1e-6))
    .eta_key <- paste(these_pred_points_this_date$point_id, these_pred_points_this_date$date)  # row order of eta_mat
    ma_preds_point_summary <- data.table::data.table(
      point_id = these_pred_points_this_date$point_id,
      date = these_pred_points_this_date$date,
      mean_ma_mean_prob = rowMeans(ma_mat, na.rm = TRUE),
      mean_ma_mean_prob_sd = if (ma_sd_needed) apply(ma_mat, 1, stats::sd, na.rm = TRUE) else NA_real_,
      mean_ma_mean_eta = rowMeans(eta_mat, na.rm = TRUE),
      mean_ma_mean_eta_sd = if (ma_sd_needed) apply(eta_mat, 1, stats::sd, na.rm = TRUE) else NA_real_
    )
    
    these_pred_points_this_date_bg = these_pred_points_this_date[ma_preds_point_summary, on = c("point_id", "date")]

    if (!"mean_ma_expected" %in% names(these_pred_points_this_date_bg)) {
      these_pred_points_this_date_bg$mean_ma_expected <- pmax(
        dplyr::coalesce(these_pred_points_this_date_bg$mean_ma_mean_prob, 0) * pmax(dplyr::coalesce(these_pred_points_this_date_bg$trapping_effort, 1), 1),
        0
      )
    }

    if (!"mean_ma_expected_sd" %in% names(these_pred_points_this_date_bg)) {
      these_pred_points_this_date_bg$mean_ma_expected_sd <- pmax(
        dplyr::coalesce(these_pred_points_this_date_bg$mean_ma_mean_prob_sd, 1e-3) * pmax(dplyr::coalesce(these_pred_points_this_date_bg$trapping_effort, 1), 1),
        1e-6
      )
    }

    these_pred_points_this_date_bg <- prepare_newdata_for_bg_model(bg_ma_model, these_pred_points_this_date_bg)
    eta_mat_bg <- eta_mat[match(paste(these_pred_points_this_date_bg$point_id, these_pred_points_this_date_bg$date), .eta_key), , drop = FALSE]
    
    ma_preds_barri_summary <- summarise_draws_by_group(
      draw_dt = ma_preds,
      group = these_pred_points_this_date$BARRI,
      probs = c(0.025, 0.975),
      prefix = "ma_prob",
      ci_label = 95
    ) %>% dplyr::rename(BARRI = .data$group)
    
    bg_preds = chunkified_predictions(
      pred_points = these_pred_points_this_date_bg,
      model = bg_ma_model,
      chunksize = this_chunksize,
      ndraws = ndraws,
      ncores = ncores,
      eta_draws = eta_mat_bg,   # latent eta + the MA draws, not brms re-sampling
      allow_new_levels = FALSE,
      re_formula = NA,
      message = TRUE,
      pass.message = paste0(this_date, " BG ")
    )
    
    # Aggregate only the posterior-draw columns; identity columns (point_id,
    # BARRI, date) would otherwise be coerced into the draw matrix.
    bg_draw_cols <- setdiff(names(bg_preds), c("point_id", "BARRI", "date"))
    
    rm(these_pred_points_this_date)
    
    bg_preds_barri_summary <- summarise_draws_by_group(
      draw_dt = bg_preds[, bg_draw_cols, with = FALSE],
      group = these_pred_points_this_date_bg$BARRI,
      probs = c(0.05, 0.95),
      prefix = "bg_count",
      ci_label = 90
    ) %>% dplyr::rename(BARRI = .data$group)
    
    this_result = bg_preds_barri_summary[ma_preds_barri_summary, on = 'BARRI']
    
    this_result$date = this_date
    
    return(this_result)
}

#' By-barri BG time series for a batch of dates (one target branch per period)
#'
#' Analogous to [predict_ma_bg_dates_citywide()]: loops over `these_dates`
#' calling [predict_ma_bg_date_barris()] once per day (each returns one small row
#' per barri) and row-binds them. Batching the ~2,900 dates into one branch per
#' period means the large inputs (INLA MA + brms BG models, 20m lattice) are
#' deserialised once per branch instead of once per day.
#'
#' Memory and parallelism: as in the citywide batcher, peak memory stays at one
#' day's footprint (per-day intermediates are local to each
#' predict_ma_bg_date_barris() call and freed on return; gc() forced after every
#' day), and each day runs single-core (ncores = 1, no mclapply fork of
#' Stan/INLA, which avoids the macOS Accelerate fork() crash). Parallelise
#' across period branches via tar_make_future() workers.
#'
#' @param these_dates Vector of dates (Date or coercible) for this batch.
#' @inheritParams predict_ma_bg_date_barris
#' @return data.table time series: one row per (date, barri) with BG summaries.
predict_ma_bg_dates_barris = function(these_dates,
                                      M10,
                                      bg_ma_model,
                                      these_pred_points,
                                      these_barris,
                                      sts_daily_preds_agg = NULL,
                                      sts_hourly_citywide_daily_preds_predictive = NULL,
                                      MA_daily_total = NULL,
                                      ndraws = 250,
                                      ncores = 1,
                                      window_days = 7,
                                      this_chunksize = 30000) {

  these_dates = sort(unique(as.Date(these_dates, origin = "1970-01-01")))

  results = vector("list", length(these_dates))
  for (i in seq_along(these_dates)) {
    results[[i]] = predict_ma_bg_date_barris(
      M10 = M10,
      bg_ma_model = bg_ma_model,
      these_pred_points = these_pred_points,
      these_barris = these_barris,
      this_date = these_dates[i],
      sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive,
      MA_daily_total = MA_daily_total,
      ndraws = ndraws,
      ncores = ncores,
      window_days = window_days,
      this_chunksize = this_chunksize
    )
    # Free this day's large prediction intermediates before the next day so peak
    # memory stays at one-day scale across the whole batch.
    gc(verbose = FALSE)
  }

  data.table::rbindlist(results, fill = TRUE)
}

# rolling window 2 - citywide ####

#' Predict citywide MA and BG trajectories using a rolling window
#' @param subsample_size Number of lattice points to sample for speed
#' @inheritParams predict_ma_bg_date_barris
#' @return Tibble with citywide MA/BG mean, SD, and quantile summaries
predict_ma_bg_date_citywide = function(M10,
                                       bg_ma_model,
                                       these_pred_points,
                                       subsample_size = 20000,
                                       this_date,
                                       sts_daily_preds_agg = NULL,
                                       sts_hourly_citywide_daily_preds_predictive = NULL,
                                       MA_daily_total = NULL,
                                       ndraws = 10,
                                       window_days = 7
                                       ){
  


  ncores <- as.numeric(Sys.getenv("TARGETS_CORES", unset = parallel::detectCores()))
  this_chunksize = as.numeric(Sys.getenv("TARGETS_CHUNKSIZE", unset = 2000))

if ("st_imp" %in% names(these_pred_points)) these_pred_points$st_imp = NULL
fixed_asdm_se <- NA_real_
if (!is.null(M10$data) && "asdm_sampling_effort" %in% names(M10$data)) {
  fixed_asdm_se <- suppressWarnings(stats::median(as.numeric(M10$data$asdm_sampling_effort), na.rm = TRUE))
}
if (!is.finite(fixed_asdm_se)) fixed_asdm_se <- 0.5
fixed_asdm_se <- min(max(fixed_asdm_se, 1e-6), 1 - 1e-6)
these_pred_points$asdm_sampling_effort = fixed_asdm_se
nrow_these_pred_points = nrow(these_pred_points)
these_pred_points$trap_year = "x"
these_pred_points$point_id = 1:nrow(these_pred_points)

  this_date_window = seq.Date(from = this_date-(window_days-1), to = this_date, by = "day")
  
  this_dates_tbl <- tibble(date = this_date_window)

  if (!is.null(sts_hourly_citywide_daily_preds_predictive) && nrow(sts_hourly_citywide_daily_preds_predictive) > 0) {
    st_covs <- extract_st_citywide_daily_covs(sts_hourly_citywide_daily_preds_predictive) %>%
      dplyr::filter(.data$date %in% this_date_window) %>%
      dplyr::distinct(date, .keep_all = TRUE)
    this_dates_tbl <- left_join(this_dates_tbl, st_covs, by = "date")
    # window days outside the signal record are dropped, never filled (.window_days_in_signal_record())
    this_dates_tbl <- .window_days_in_signal_record(this_dates_tbl, this_date, "predict_ma_bg_date_citywide()")
    this_date_window <- this_dates_tbl$date
  } else if (!is.null(sts_daily_preds_agg) && nrow(sts_daily_preds_agg) > 0) {
    legacy_covs <- sts_daily_preds_agg %>%
      dplyr::filter(.data$date %in% this_date_window & !is.na(.data$st_imp)) %>%
      dplyr::select(date, st_imp) %>%
      dplyr::distinct(date, .keep_all = TRUE)
    this_dates_tbl <- left_join(this_dates_tbl, legacy_covs, by = "date")
  } else {
    this_dates_tbl$st_imp <- 1
  }

  if (!is.null(MA_daily_total) && nrow(MA_daily_total) > 0) {
    pre_start <- min(this_date_window) - (window_days - 1)
    ma_covs <- MA_daily_total %>%
      dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
      dplyr::filter(.data$date >= pre_start & .data$date <= max(this_date_window)) %>%
      dplyr::arrange(.data$date) %>%
      dplyr::mutate(MA_total = dplyr::coalesce(.data$MA_total, 0)) %>%
      dplyr::mutate(MA_total_7d = roll_sum(.data$MA_total, n = window_days, fill = NA, align = "right")) %>%
      dplyr::select(date, MA_total_7d)
    this_dates_tbl <- left_join(this_dates_tbl, ma_covs, by = "date")
  }

  this_dates_tbl <- this_dates_tbl %>% mutate(MA_total_7d_zero = MA_total_7d == 0)
  
  # Fail loudly if the pred-point filter selected 0 rows. `sample(1:0, ...)`
  # counts down (yields c(1, 0)), so an empty table would silently produce
  # NA-keyed rows that later join combinatorially (a cartesian blowup of
  # hundreds of millions of rows). seq_len(0) is empty, so this stops cleanly
  # instead. A filter on a year outside prepared_prediction_points_20m (which
  # only has years 2019-2023) gives such an empty table.
  if (nrow_these_pred_points == 0L) {
    stop("predict_ma_bg_date_citywide(): these_pred_points has 0 rows -- check the year filter on prepared_prediction_points_20m (it only has 2019-2023).")
  }
  this_sample = sample(x = seq_len(nrow_these_pred_points), size = subsample_size, replace = TRUE)
  
  these_pred_points_this_date = these_pred_points[this_sample, .(point_id, presence, dist_nearest_private_green, grid_ID, code_2018, BARRI, asdm_sampling_effort, trap_year)] %>%
    expand_grid(date = this_date_window) %>%
    left_join(this_dates_tbl, by = "date") %>%
    mutate(year = factor(year(date)), trapping_effort = 1) %>%
    as.data.table()

  these_pred_points_this_date <- prepare_newdata_for_ma_model(M10, these_pred_points_this_date)
  
  ma_preds = chunkified_predictions(pred_points = these_pred_points_this_date, model = M10, chunksize = this_chunksize, ndraws = ndraws, allow_new_levels = TRUE, message = TRUE, ncores = ncores, pass.message = paste0("ma ", this_date))
  
  ma_sd_needed <- bg_model_requires_ma_sd(bg_ma_model)
  # MA draws are P(presence); recover the MA linear predictor (eta = qlogis(p))
  # so the BG model's me(eta) path has mean_ma_mean_eta (+ sd) available, as in
  # make_ma_bg_preds_sds().
  ma_mat <- as.matrix(ma_preds)
  eta_mat <- qlogis(pmin(pmax(ma_mat, 1e-6), 1 - 1e-6))
  .eta_key <- paste(these_pred_points_this_date$point_id, these_pred_points_this_date$date)  # row order of eta_mat
  ma_preds_point_summary <- data.table::data.table(
    point_id = these_pred_points_this_date$point_id,
    date = these_pred_points_this_date$date,
    mean_ma_mean_prob = rowMeans(ma_mat, na.rm = TRUE),
    mean_ma_mean_prob_sd = if (ma_sd_needed) apply(ma_mat, 1, stats::sd, na.rm = TRUE) else NA_real_,
    mean_ma_mean_eta = rowMeans(eta_mat, na.rm = TRUE),
    mean_ma_mean_eta_sd = if (ma_sd_needed) apply(eta_mat, 1, stats::sd, na.rm = TRUE) else NA_real_
  )
  
  these_pred_points_this_date =  these_pred_points_this_date[, .(point_id, BARRI, date, trapping_effort, MA_total_7d, MA_total_7d_zero, trap_year)][ma_preds_point_summary, on = c('point_id', 'date')]

  if (!"mean_ma_expected" %in% names(these_pred_points_this_date)) {
    these_pred_points_this_date$mean_ma_expected <- pmax(
      dplyr::coalesce(these_pred_points_this_date$mean_ma_mean_prob, 0) * pmax(dplyr::coalesce(these_pred_points_this_date$trapping_effort, 1), 1),
      0
    )
  }

  if (!"mean_ma_expected_sd" %in% names(these_pred_points_this_date)) {
    these_pred_points_this_date$mean_ma_expected_sd <- pmax(
      dplyr::coalesce(these_pred_points_this_date$mean_ma_mean_prob_sd, 1e-3) * pmax(dplyr::coalesce(these_pred_points_this_date$trapping_effort, 1), 1),
      1e-6
    )
  }

  these_pred_points_this_date <- prepare_newdata_for_bg_model(bg_ma_model, these_pred_points_this_date)
  # the MA eta draws, re-aligned to the post-join row order, go through the BG
  # model at the latent value (bg_epred_latent_eta via chunkified_predictions)
  eta_mat_bg <- eta_mat[match(paste(these_pred_points_this_date$point_id, these_pred_points_this_date$date), .eta_key), , drop = FALSE]
  
  bg_preds = chunkified_predictions(pred_points = these_pred_points_this_date, model = bg_ma_model, chunksize = this_chunksize, ndraws = ndraws, eta_draws = eta_mat_bg, allow_new_levels = FALSE, re_formula = NA, message = TRUE, ncores = ncores, pass.message = paste0("bg ", this_date))
  
  rm(these_pred_points_this_date)
  
  # Aggregate only the posterior-draw columns (each column is one draw); take
  # the per-draw mean across the subsampled points to combine posteriors.
  bg_draw_mat <- as.matrix(bg_preds)
  bg_count_mean_reps <- colMeans(bg_draw_mat, na.rm = TRUE)
  bg_preds_city_summary <- data.table::data.table(
    bg_count_mean = mean(bg_count_mean_reps, na.rm = TRUE),
    bg_count_sd = stats::sd(bg_count_mean_reps, na.rm = TRUE),
    bg_count_ci90ll = as.numeric(stats::quantile(bg_count_mean_reps, 0.05, na.rm = TRUE)),
    bg_count_ci90ul = as.numeric(stats::quantile(bg_count_mean_reps, 0.95, na.rm = TRUE))
  )
  
  
  bg_preds_city_summary$date = this_date

  return(bg_preds_city_summary)

}

#' The days of a prediction window for which the citywide smart-trap signal exists.
#'
#' The per-date series (citywide and neighbourhood) average a 7-day window ending on the date. The
#' signal record starts on 2018-01-01 and ends at the as-of date, so the first six windows of the
#' series reach back before it. Such a window is shortened to the days inside the record, the rule
#' the count model's training covariate follows (bg_deployment_mean_signal() averages over the
#' deployment days inside the record); nothing is filled in. A date with no window day inside the
#' record cannot be predicted and is an error: the targets cap their dates at the record's end.
#' The citywide and the neighbourhood series follow the same rule: a day without a signal is never
#' averaged over silently and never set to zero, which would drive the zero-inflation part of the
#' count model to one.
#' @param dates_tbl tibble(date, st_hr_total_pp, ...) for the window, signal left-joined by date.
#' @param this_date The date predicted (named in the error message).
#' @param what What is predicted (named in the error message).
#' @return `dates_tbl` restricted to the days with a finite signal.
.window_days_in_signal_record <- function(dates_tbl, this_date, what = "prediction") {
  if (!"st_hr_total_pp" %in% names(dates_tbl)) return(dates_tbl)          # inputs without a signal table
  ok <- is.finite(dates_tbl$st_hr_total_pp)
  if (!any(ok)) stop(sprintf(paste0("%s for %s: no day of the window %s .. %s lies inside the citywide smart-trap signal record. ",
                                    "Cap the prediction dates at the record's last day; nothing is filled in."),
                             what, format(as.Date(this_date)), format(min(dates_tbl$date)), format(max(dates_tbl$date))), call. = FALSE)
  dates_tbl[ok, , drop = FALSE]
}

#' Citywide BG time series for a batch of dates (one target branch per period)
#'
#' Loops over `these_dates`, calling [predict_ma_bg_date_citywide()] once per day
#' and row-binding the one-row daily summaries into a time series. Batching the
#' ~2,900 dates into one branch per period means the large inputs (INLA MA model
#' ~147MB, brms BG model ~165MB, 20m lattice ~53MB) are deserialised once per
#' branch instead of once per day; with one branch per day, that loading
#' dominates the cost (the compute per day is the same either way).
#'
#' Memory: peak stays at a single day's footprint regardless of how many dates
#' the batch spans or how large `subsample_size` is. Each day's large
#' intermediates (the subsample x window prediction matrices) are local to the
#' predict_ma_bg_date_citywide() call and freed on return; only the one-row daily
#' summaries accumulate; and gc() is forced after every day. So a whole-year
#' batch is as safe to run at high `subsample_size` (up to the full 20m grid) as
#' a single day.
#'
#' Parallelism: keep this serial within the branch (set TARGETS_CORES=1 in the
#' calling target so predict_ma_bg_date_citywide does not mclapply-fork
#' Stan/INLA, which avoids the macOS Accelerate fork() crash). Parallelise
#' across period branches via tar_make_future() workers.
#'
#' @param these_dates Vector of dates (Date or coercible) for this batch.
#' @inheritParams predict_ma_bg_date_citywide
#' @return data.table time series: one row per date with citywide BG summaries.
predict_ma_bg_dates_citywide = function(these_dates,
                                        M10,
                                        bg_ma_model,
                                        these_pred_points,
                                        subsample_size = 20000,
                                        sts_daily_preds_agg = NULL,
                                        sts_hourly_citywide_daily_preds_predictive = NULL,
                                        MA_daily_total = NULL,
                                        ndraws = 10,
                                        window_days = 7) {

  these_dates = sort(unique(as.Date(these_dates, origin = "1970-01-01")))

  results = vector("list", length(these_dates))
  for (i in seq_along(these_dates)) {
    d = these_dates[i]
    results[[i]] = predict_ma_bg_date_citywide(
      M10 = M10,
      bg_ma_model = bg_ma_model,
      these_pred_points = these_pred_points,
      subsample_size = subsample_size,
      this_date = d,
      sts_daily_preds_agg = sts_daily_preds_agg,
      sts_hourly_citywide_daily_preds_predictive = sts_hourly_citywide_daily_preds_predictive,
      MA_daily_total = MA_daily_total,
      ndraws = ndraws,
      window_days = window_days
    )
    # Free this day's large prediction intermediates before the next day so peak
    # memory stays at one-day scale across the whole batch (see the memory note above).
    gc(verbose = FALSE)
  }

  data.table::rbindlist(results, fill = TRUE)
}


#' City-wide daily smart-trap signal from observed ERA5 weather.
#'
#' The one recipe used everywhere the pipeline needs "the ST covariate for
#' these dates from these observed hours": build the hourly city grid, add the
#' daily humidity features, predict with the ST model, collapse to the daily
#' city-wide total. Written once so the leave-future-out evaluations, the
#' seasonal sweep and the backtest all compute it the same way.
#'
#' `level_year` is the honesty knob. The ST model carries a random-walk level
#' per year; predicting year t with year t's own fitted node uses information a
#' forecast issued before or during t did not have. Passing `level_year = t - 1`
#' holds the level at the last year that was fully known, which is what a
#' leave-future-out score or an "as issued" outlook should use.
#'
#' @return data.table(date, st_hr_total_pp, st_hr_total_pp_sd).
st_citywide_daily_signal <- function(st_model, era5_bcn_hourly, tp_ref, start_date, end_date,
                                     level_year = NULL, ndraws = 100, chunk_days = 14L) {
  e <- data.table::as.data.table(era5_bcn_hourly)
  # the monthly RH feature needs 30 days of run-up; keep the grid builder's own
  # backward extension comfortably covered without scanning the whole record
  e <- e[as.Date(time_utc) >= as.Date(start_date) - 45L & as.Date(time_utc) <= as.Date(end_date) + 1L]
  grid <- data.table::as.data.table(make_sts_hourly_pred_grid_from_era5(
    e[, .(time_utc, t2m, d2m, u10, v10, tp)],
    start_date = as.Date(start_date), end_date = as.Date(end_date), trap_ids = "ASPB_1to5_CITY"))
  if (!nrow(grid)) return(data.table::data.table(date = as.Date(character()), st_hr_total_pp = numeric(), st_hr_total_pp_sd = numeric()))
  grid[, test_pulse := tp_ref]
  grid <- .seasonal_grid_add_rh(grid, e, st_model)
  if (isTRUE(st_model$meta$as_issued)) {                     # slim as-issued model: meta-only path
    out <- st_daily_signal_as_issued(st_model, grid, level_year = level_year)
    out[, st_hr_total_pp_sd := NA_real_]
    return(out[])
  }
  stp <- make_sts_hourly_daily_preds_from_hourly_fit(
    st_model, hourly_data = grid, ndraws = ndraws, chunk_days = chunk_days, re_formula = NA,
    level_year = level_year)
  out <- data.table::as.data.table(extract_st_citywide_daily_covs(stp))
  out[, date := as.Date(date)]
  out[]
}


#' Clamp the reference eta column of a prepared newdata frame on the fit's clamp
#' (for paths that must call brms::posterior_predict() directly, e.g. the LFO's
#' predictive draws); bg_epred_latent_eta() does this internally.
bg_clamp_newdata <- function(bg_ma_model, nd, eta_clamp_prob = NULL) {
  cl <- .bg_eta_clamp_limits(bg_ma_model, eta_clamp_prob)
  if (is.null(cl) || !"mean_ma_eta_z" %in% names(nd)) return(nd)
  nd$mean_ma_eta_z <- pmin(pmax(as.numeric(nd$mean_ma_eta_z), cl$lo_z), cl$hi_z)
  nd
}
