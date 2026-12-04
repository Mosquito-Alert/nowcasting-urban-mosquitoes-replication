#' Read the curated smart-trap location table (Senscape browser export).
#'
#' A small, hand-maintained CSV of real trap coordinates. It is needed because the
#' newer (2025+) smart traps report a placeholder position (the manufacturer's office)
#' in their events, so their true locations cannot be derived from the event stream. Columns:
#' name, description, lat, lon, created, source.
#' @param file Path to the CSV.
#' @return Tibble with numeric lat/lon (invalid rows dropped).
read_smart_trap_locations <- function(file) {
  if (is.null(file) || !file.exists(file)) return(tibble::tibble())
  loc <- utils::read.csv(file, stringsAsFactors = FALSE, check.names = TRUE)
  loc$lat <- suppressWarnings(as.numeric(loc$lat))
  loc$lon <- suppressWarnings(as.numeric(loc$lon))
  loc <- loc[is.finite(loc$lat) & is.finite(loc$lon) & loc$lat != 0 & loc$lon != 0, , drop = FALSE]
  tibble::as_tibble(loc)
}

render_bcn_map_all_sources_used_in_models <- function(
  bcn_map_perimeter,
  bcn_map = NULL,
  mosquito_alert_data,
  bg_trap_data,
  bg_model_data,
  smart_trap_events,
  sts_daily_D,
  start_date,
  end_date,
  path_to_article_plots,
  bg_wrangled = NULL,
  smart_trap_locations = NULL,
  model_trap_ids = NULL,
  outfile = file.path(path_to_article_plots, "bcn_map_all_sources_used_in_models.png")
) {
  stopifnot(!is.null(bcn_map_perimeter) && inherits(bcn_map_perimeter, "sf"))

  dir.create(path_to_article_plots, recursive = TRUE, showWarnings = FALSE)

  map_crs <- sf::st_crs(bcn_map_perimeter)

  # --- Mosquito Alert reports (presences only, if available)
  ma <- mosquito_alert_data
  ma_sf <- NULL
  if (!is.null(ma) && nrow(ma)) {
    date_vec <- NULL
    if ("date" %in% names(ma)) {
      date_vec <- lubridate::as_date(ma$date)
    } else if ("creation_date" %in% names(ma)) {
      date_vec <- lubridate::as_date(ma$creation_date)
    }

    if (!is.null(date_vec)) {
      keep <- !is.na(date_vec) & date_vec >= start_date & date_vec <= end_date
      ma <- ma[keep, , drop = FALSE]
    }

    if (all(c("lon", "lat") %in% names(ma))) {
      ma$lon <- suppressWarnings(as.numeric(ma$lon))
      ma$lat <- suppressWarnings(as.numeric(ma$lat))
      ma <- ma[!is.na(ma$lon) & !is.na(ma$lat), , drop = FALSE]
    }

    if (nrow(ma) && all(c("lon", "lat") %in% names(ma))) {
      ma_xy <- unique(ma[, c("lon", "lat"), drop = FALSE])
      ma_sf <- sf::st_as_sf(ma_xy, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
      ma_sf <- sf::st_transform(ma_sf, map_crs)
    }
  }

  # --- BG trap sites actually used in BG model
  # bg_wrangled is used when given (real, non-pseudo collections, all years of
  # traps), so the map shows every trap the model uses. Without it, the traps are
  # taken from bg_trap_data, filtered to those in bg_model_data.
  bg_sites_sf <- NULL
  if (!is.null(bg_wrangled) && nrow(bg_wrangled)) {
    bgw <- tibble::as_tibble(bg_wrangled)
    if ("pseudo" %in% names(bgw)) bgw <- bgw[!(bgw$pseudo %in% TRUE), , drop = FALSE]
    # Real trap coordinates are encoded in the trap key as "<name>_<lon>_<lat>"
    # (e.g. "A_SP_BCN_21_2.1674_41.3772"). masked_lon/masked_lat are not used: they
    # are snapped to a coarse grid for privacy (a handful of unique values, hence a
    # regular-grid artifact and points off the coast), and longitude/latitude are
    # all NA. Parse the two trailing decimal tokens (lon, then lat) from the key.
    keycol <- intersect(c("trap_name_lon_lat", "trap_name"), names(bgw))[1]
    if (!is.na(keycol)) {
      key <- as.character(bgw[[keycol]])
      m <- regmatches(key, regexpr("(-?[0-9]+[.][0-9]+)_(-?[0-9]+[.][0-9]+)$", key))
      ok <- nzchar(m)
      bgw$.lon <- NA_real_
      bgw$.lat <- NA_real_
      if (any(ok)) {
        parts <- strsplit(m[ok], "_", fixed = TRUE)
        bgw$.lon[ok] <- vapply(parts, function(p) suppressWarnings(as.numeric(p[[1]])), numeric(1))
        bgw$.lat[ok] <- vapply(parts, function(p) suppressWarnings(as.numeric(p[[2]])), numeric(1))
      }
      bgw <- bgw[is.finite(bgw$.lon) & is.finite(bgw$.lat) & bgw$.lon != 0 & bgw$.lat != 0, , drop = FALSE]
      bgw <- bgw[!duplicated(bgw[[keycol]]), , drop = FALSE]
      if (nrow(bgw)) {
        bg_sites_sf <- sf::st_as_sf(bgw, coords = c(".lon", ".lat"), crs = 4326, remove = FALSE)
        bg_sites_sf <- sf::st_transform(bg_sites_sf, map_crs)
      }
    }
  } else if (!is.null(bg_trap_data) && inherits(bg_trap_data, "sf") && nrow(bg_trap_data) && !is.null(bg_model_data) && nrow(bg_model_data)) {
    key <- NULL
    if ("trap_name_lon_lat" %in% names(bg_model_data)) {
      key <- unique(as.character(bg_model_data$trap_name_lon_lat))
    } else if ("trap_name" %in% names(bg_model_data)) {
      key <- unique(as.character(bg_model_data$trap_name))
    }

    bg_sites_sf <- bg_trap_data
    if (!is.null(key) && length(key)) {
      if ("trap_name_lon_lat" %in% names(bg_sites_sf)) {
        bg_sites_sf <- bg_sites_sf[bg_sites_sf$trap_name_lon_lat %in% key, , drop = FALSE]
      } else if ("trap_name" %in% names(bg_sites_sf)) {
        bg_sites_sf <- bg_sites_sf[bg_sites_sf$trap_name %in% key, , drop = FALSE]
      }
    }

    if (nrow(bg_sites_sf)) {
      if ("trap_name_lon_lat" %in% names(bg_sites_sf)) {
        bg_sites_sf <- bg_sites_sf[!duplicated(bg_sites_sf$trap_name_lon_lat), , drop = FALSE]
      } else if ("trap_name" %in% names(bg_sites_sf)) {
        bg_sites_sf <- bg_sites_sf[!duplicated(bg_sites_sf$trap_name), , drop = FALSE]
      }
      bg_sites_sf <- sf::st_transform(bg_sites_sf, map_crs)
    }
  }

  # --- Smart trap sites used in ST model.
  # The locations of the first five traps come from the event stream (real, GPS-jittered ->
  # modal point per trap). Newer traps (2025+) report a placeholder position, so
  # their true locations come from the curated smart_trap_locations table
  # (Senscape browser export). The two are combined and de-duplicated.
  # When model_trap_ids is supplied, only traps present in the fitted ST model
  # are shown; events-based coordinates are filtered to that set, and
  # smart_trap_locations rows are kept only when their name exactly matches a
  # model trap ID or starts with one followed by a space (a trap ID and a site label).
  st_xy <- NULL
  if (!is.null(smart_trap_events) && nrow(smart_trap_events)) {
    st <- smart_trap_events
    if (all(c("trap_ID", "lat", "lng") %in% names(st))) {
      trap_filter <- if (!is.null(model_trap_ids)) model_trap_ids else unique(as.character(st$trap_ID))
      st <- st[st$trap_ID %in% trap_filter, c("trap_ID", "lat", "lng"), drop = FALSE]
      st$lat <- suppressWarnings(as.numeric(st$lat))
      st$lng <- suppressWarnings(as.numeric(st$lng))
      st <- st[!is.na(st$lng) & st$lng != 0 & !is.na(st$lat) & st$lat != 0, , drop = FALSE]
      if (nrow(st)) {
        st_sites <- st |>
          dplyr::group_by(.data$trap_ID, .data$lng, .data$lat) |>
          dplyr::summarise(n = dplyr::n(), .groups = "drop") |>
          dplyr::group_by(.data$trap_ID) |>
          dplyr::slice_max(.data$n, n = 1, with_ties = FALSE) |>
          dplyr::ungroup()
        st_xy <- data.frame(lng = st_sites$lng, lat = st_sites$lat)
      }
    }
  }
  if (!is.null(smart_trap_locations) && nrow(smart_trap_locations) &&
      all(c("lat", "lon") %in% names(smart_trap_locations))) {
    loc <- smart_trap_locations
    if (!is.null(model_trap_ids) && "name" %in% names(loc)) {
      keep <- vapply(loc$name, function(nm) {
        any(nm == model_trap_ids) ||
          any(startsWith(nm, paste0(model_trap_ids, " ")))
      }, logical(1))
      loc <- loc[keep, , drop = FALSE]
    }
    loc$lat <- suppressWarnings(as.numeric(loc$lat))
    loc$lon <- suppressWarnings(as.numeric(loc$lon))
    loc <- loc[is.finite(loc$lat) & is.finite(loc$lon) & loc$lat != 0 & loc$lon != 0, , drop = FALSE]
    if (nrow(loc)) st_xy <- rbind(st_xy, data.frame(lng = loc$lon, lat = loc$lat))
  }
  st_sites_sf <- NULL
  if (!is.null(st_xy) && nrow(st_xy)) {
    st_xy <- st_xy[!duplicated(round(st_xy[, c("lng", "lat")], 5)), , drop = FALSE]
    st_sites_sf <- sf::st_as_sf(st_xy, coords = c("lng", "lat"), crs = 4326, remove = FALSE)
    st_sites_sf <- sf::st_transform(st_sites_sf, map_crs)
  }

  # --- Plot (tmap static mode with ESRI basemap)
  tmap::tmap_mode("plot")

  tm <- tmap::tm_basemap("Esri.WorldImagery") +
    tmap::tm_shape(bcn_map_perimeter) + tmap::tm_borders(col = "lightblue", lwd = 2)

  if (!is.null(ma_sf) && nrow(ma_sf)) {
    tm <- tm + tmap::tm_shape(ma_sf) +
  tmap::tm_dots(fill="yellow", size=.5, fill_alpha=.5) 
  }

  if (!is.null(bg_sites_sf) && nrow(bg_sites_sf)) {
    tm <- tm + tmap::tm_shape(bg_sites_sf) +
      tmap::tm_symbols(fill = "#c51b8a", size=1, fill_alpha=1, col = "white")
  }

  if (!is.null(st_sites_sf) && nrow(st_sites_sf)) {
    tm <- tm + tmap::tm_shape(st_sites_sf) +
      tmap::tm_symbols(fill = "#88CCFF", size=1.4, fill_alpha=1, shape = 24, col = "black")
  }
  
 tm <- tm + tm_add_legend(type = "symbols", labels = c("BG", "MA", "ST"), fill=c("#c51b8a", "yellow",  "#88CCFF"), shape = c(21, 21, 24), col=c("white", "#00000000", "black"), bg.color = "#00000022") + tm_layout(legend.position = c(.8, 0.2), legend.text.color = "white", legend.text.size = 1)

  tmap::tmap_save(tm, filename = outfile, width = 7.5, height = 7.5,
                  units = "in", dpi = 300)
  outfile
}
