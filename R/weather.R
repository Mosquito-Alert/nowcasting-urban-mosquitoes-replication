# weather.R
#
# Weather covariates from ERA5-Land: the hourly files written by scripts/wrangle_era5.py are
# averaged over Barcelona, summarised by local day, and turned into the rolling and lagged
# tables the models use.

# tidy evaluation / pipe helpers (avoid NOTE-level static diagnostics)
`%>%` <- magrittr::`%>%`
utils::globalVariables(c(".data", "time_str"))

# ERA5 hourly helpers ####

#' Convert Kelvin to Celsius
#'
#' @param temp Numeric vector of temperatures in Kelvin.
#' @return Numeric vector of temperatures in degrees Celsius.
K2C <- function(temp) {
	temp - 273.15
}

#' Relative humidity via Magnus approximation
#'
#' Computes relative humidity from dew point and air temperature using the
#' Magnus formula, valid for temperatures between -20 and 50 degrees Celsius.
#'
#' @param m Magnus constant, defaults to 7.591398.
#' @param tn Magnus temperature constant, defaults to 240.726.
#' @param dewpoint_2m_c Dew point temperature in Celsius.
#' @param temp_2m_c Air temperature in Celsius.
#' @return Relative humidity in percent.
rh_magnus <- function(m = 7.591398, tn = 240.726, dewpoint_2m_c, temp_2m_c) {
	100 * 10^(m * ((dewpoint_2m_c / (dewpoint_2m_c + tn)) - (temp_2m_c / (temp_2m_c + tn))))
}

#' Wind speed from vector components
#'
#' @param u Zonal (east-west) wind component.
#' @param v Meridional (north-south) wind component.
#' @return Magnitude of the resulting wind vector.
windspeed_from_components <- function(u, v) {
	sqrt(u^2 + v^2)
}

#' Read processed ERA5 monthly CSVs (gzipped) into a single long table
#'
#' The processed files are produced by scripts/wrangle_era5.py and follow the schema:
#' latitude, longitude, time, variable_name, grib_variable_name, value, year, month
#'
#' @param era5_hourly_processed_files character vector of file paths
#' @return tibble in long format
read_era5_hourly_processed <- function(era5_hourly_processed_files) {
	stopifnot(is.character(era5_hourly_processed_files))

	files <- sort(unique(era5_hourly_processed_files))
	if (!length(files)) {
		return(tibble::tibble())
	}

	purrr::map_dfr(
		files,
		~ readr::read_csv(
			.x,
			show_col_types = FALSE,
			progress = FALSE
		)
	)
}

#' Aggregate ERA5 hourly long table to a Barcelona-wide hourly time series
#'
#' Averages values over all grid points in the Barcelona bbox, then pivots
#' to wide format with one row per hour.
#'
#' @param era5_long tibble from read_era5_hourly_processed()
#' @return tibble with POSIXct time_utc and one column per grib variable
make_era5_bcn_hourly <- function(era5_long) {
	if (!nrow(era5_long)) {
		return(tibble::tibble())
	}

	era5_long %>%
		dplyr::mutate(
			time_str = trimws(sub(" UTC$", "", as.character(.data$time))),
			time_utc = suppressWarnings(
				lubridate::parse_date_time(
					.data$time_str,
					orders = c("ymd HMS", "ymd"),
					tz = "UTC"
				)
			)
		) %>%
		dplyr::select(-time_str) %>%
		dplyr::filter(!is.na(.data$time_utc)) %>%
		dplyr::group_by(.data$time_utc, .data$grib_variable_name) %>%
		dplyr::summarise(value = mean(.data$value, na.rm = TRUE), .groups = "drop") %>%
		tidyr::pivot_wider(names_from = "grib_variable_name", values_from = "value") %>%
		dplyr::arrange(.data$time_utc)
}

# ERA5 -> daily and lag tables ####

#' Barcelona daily weather table derived from ERA5 hourly
#'
#' Produces the `bcn_weather_daily` table from the Barcelona-wide ERA5 hourly
#' series, using local time (Europe/Madrid) to define days.
#'
#' The columns are daily summaries of temperature, relative humidity and
#' precipitation, under the column names the rest of the pipeline expects
#' (the models use `maxTX` and the 14-day rolling `meanHRM`). `maxTX` duplicates `maxTM`, `minTN` duplicates `minTM`, and
#' `meanPPT24H` and `maxPPT24H` both hold the day's total precipitation.
#'
#' @param era5_bcn_hourly output of make_era5_bcn_hourly()
#' @param tz_local character local timezone for day boundaries
#' @return tibble keyed by `date`
make_bcn_weather_daily_from_era5 <- function(era5_bcn_hourly, tz_local = "Europe/Madrid") {
	if (!nrow(era5_bcn_hourly)) {
		return(tibble::tibble())
	}
	need <- c("time_utc", "t2m", "d2m")
	miss <- setdiff(need, names(era5_bcn_hourly))
	if (length(miss)) {
		stop("ERA5 hourly is missing required columns: ", paste(miss, collapse = ", "))
	}

	hourly <- era5_bcn_hourly %>%
		dplyr::mutate(
			time_local = lubridate::with_tz(.data$time_utc, tzone = tz_local),
			date = lubridate::as_date(.data$time_local),
			t2m_c = K2C(.data$t2m),
			d2m_c = K2C(.data$d2m),
			rh = rh_magnus(dewpoint_2m_c = .data$d2m_c, temp_2m_c = .data$t2m_c),
			rh = pmin(100, pmax(0, .data$rh)),
			ppt_mm = if ("tp" %in% names(era5_bcn_hourly)) .data$tp * 1000 else NA_real_
		)

	hourly %>%
		dplyr::group_by(.data$date) %>%
		dplyr::summarise(
			meanTM = mean(.data$t2m_c, na.rm = TRUE),
			minTM = min(.data$t2m_c, na.rm = TRUE),
			maxTM = max(.data$t2m_c, na.rm = TRUE),
			maxTX = max(.data$t2m_c, na.rm = TRUE),
			minTN = min(.data$t2m_c, na.rm = TRUE),
			meanHRM = mean(.data$rh, na.rm = TRUE),
			minHRM = min(.data$rh, na.rm = TRUE),
			maxHRX = max(.data$rh, na.rm = TRUE),
			meanPPT24H = if (all(is.na(.data$ppt_mm))) NA_real_ else sum(.data$ppt_mm, na.rm = TRUE),
			maxPPT24H = if (all(is.na(.data$ppt_mm))) NA_real_ else sum(.data$ppt_mm, na.rm = TRUE),
			.groups = "drop"
		) %>%
		dplyr::arrange(.data$date)
}


#' Rolling weather covariates from daily table
#'
#' @param bcn_weather_daily output of make_bcn_weather_daily_from_era5()
#' @param window_days integer window length (e.g. 7, 14, 30)
#' @param lag_days integer lag applied before rolling (e.g. 7 for 21d_lag7)
#' @return tibble with `date`, rolling `meanTM`, `meanHRM`, and `PPT{window}`
make_bcn_weather_lags_from_daily <- function(bcn_weather_daily, window_days, lag_days = 0L) {
	stopifnot(is.numeric(window_days), length(window_days) == 1)
	stopifnot(is.numeric(lag_days), length(lag_days) == 1)

	if (!nrow(bcn_weather_daily)) {
		return(tibble::tibble())
	}
	need <- c("date", "meanTM", "meanHRM", "maxPPT24H")
	miss <- setdiff(need, names(bcn_weather_daily))
	if (length(miss)) {
		stop("Daily weather is missing required columns: ", paste(miss, collapse = ", "))
	}

	d <- bcn_weather_daily %>%
		dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
		dplyr::arrange(.data$date)

	mt <- dplyr::lag(d$meanTM, n = as.integer(lag_days))
	rh <- dplyr::lag(d$meanHRM, n = as.integer(lag_days))
	ppt <- dplyr::lag(d$maxPPT24H, n = as.integer(lag_days))

	ppt_col <- paste0("PPT", as.integer(window_days))

	tibble::tibble(
		date = d$date,
		meanTM = RcppRoll::roll_meanr(mt, n = as.integer(window_days), fill = NA_real_, na.rm = TRUE),
		meanHRM = RcppRoll::roll_meanr(rh, n = as.integer(window_days), fill = NA_real_, na.rm = TRUE),
		!!ppt_col := RcppRoll::roll_sumr(ppt, n = as.integer(window_days), fill = NA_real_, na.rm = TRUE)
	)
}


#' Precipitation lag table from ERA5 daily
#'
#' @param bcn_weather_daily output of make_bcn_weather_daily_from_era5()
#' @return tibble with the columns of `bcn_weather_ppt_lags` (`bcn_max` and `bcn_min` both hold the daily
#'   total, as there is one series for the city)
make_bcn_weather_ppt_lags_from_daily <- function(bcn_weather_daily) {
	if (!nrow(bcn_weather_daily)) {
		return(tibble::tibble())
	}
	need <- c("date", "maxPPT24H")
	miss <- setdiff(need, names(bcn_weather_daily))
	if (length(miss)) {
		stop("Daily weather is missing required columns: ", paste(miss, collapse = ", "))
	}

	d <- bcn_weather_daily %>%
		dplyr::mutate(date = lubridate::as_date(.data$date)) %>%
		dplyr::arrange(.data$date)

	ppt <- d$maxPPT24H

	tibble::tibble(
		date = d$date,
		weather_type = "PPT24H",
		bcn_max = ppt,
		bcn_min = ppt,
		PPT_7d = RcppRoll::roll_sumr(ppt, n = 7L, fill = NA_real_, na.rm = TRUE),
		PPT_30d = RcppRoll::roll_sumr(ppt, n = 30L, fill = NA_real_, na.rm = TRUE),
		PPT_7d_8daysago = RcppRoll::roll_sumr(dplyr::lag(ppt, 8L), n = 7L, fill = NA_real_, na.rm = TRUE)
	)
}


# Diagnostics ####

