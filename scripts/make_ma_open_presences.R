#!/usr/bin/env Rscript
# Open-data release of the Mosquito Alert presence records the models use (Frictionless Data Package).
# The public Mosquito Alert dataset (concept DOI 10.5281/zenodo.597466) last released on 24 Feb 2026
# (v1.055.2026, record 18751762) and covers 967 of the 1,106 records; the 2026 reports and the recent
# AI-classified reports postdate it. No participant identifiers. MA_OPEN_LOCATION = both (default) | cell | exact.
#   Rscript scripts/make_ma_open_presences.R [version]
suppressMessages({ library(targets); library(data.table) }); invisible(lapply(list.files("R", "[.]R$", full.names = TRUE), source))
version <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "1.0.0"
# Location columns: exact coordinates (as in the public Mosquito Alert dataset) plus cell, hexagon and neighbourhood.
loc <- Sys.getenv("MA_OPEN_LOCATION", "both")
x <- make_ma_open_presences(tar_read(mosquito_alert_data), location = loc)
n_public <- sum(x$report_id %in% tar_read(malert_reports_zenodo)$version_UUID)
loc_txt <- c(both = "Each record carries its coordinates and the sampling cell, 400 m grid cell and neighbourhood that contain it. The coordinates are those of the public Mosquito Alert dataset (exact, unmasked).",
             cell = "Each record carries the sampling cell, 400 m grid cell and neighbourhood that contain it; coordinates are not released.",
             exact = "Each record carries its coordinates, those of the public Mosquito Alert dataset (exact, unmasked).")[[loc]]
f <- .frictionless_field
fields <- list(
  f("report_id", "string", "Mosquito Alert report identifier (version_uuid), the key of the public Mosquito Alert dataset.", constraints = list(required = TRUE, unique = TRUE)),
  f("date", "date", "Local date of the report (Europe/Madrid).", constraints = list(required = TRUE)),
  f("creation_time_utc", "datetime", "Report time, UTC."),
  f("validation", "string", "How the report was classified as Ae. albopictus: 'expert' (Mosquito Alert's entomology team) or 'ai_high_confidence' (the AI image classifier, high confidence; the recent reports not yet reviewed by the team).", constraints = list(required = TRUE, enum = list("expert", "ai_high_confidence"))),
  f("cell_025deg", "string", "0.025-degree sampling cell (lon_lat of the lower-left corner)."),
  f("grid_id_400m", "string", "400 m hexagonal grid cell of the Mosquito Alert model."),
  f("neighbourhood", "string", "Barcelona neighbourhood (barri) code."),
  f("landcover_ua_code", "string", "Urban Atlas land-cover code at the report location (edition by date)."),
  f("dist_private_green_m", "number", "Distance (m) from the report location to the nearest private green space, rounded to 1 m, as used by the model. The private green layer (NDVI-derived private vegetation patches) was provided by the Agencia de Salut Publica de Barcelona and is not redistributed."),
  f("lon", "number", "Longitude (WGS84)."), f("lat", "number", "Latitude (WGS84)."))
fields <- Filter(function(z) z$name %in% names(x), fields)
readme <- c("# Mosquito Alert Ae. albopictus presence records used in the article, Barcelona 2018-2026", "",
  "One row per validated Ae. albopictus report inside Barcelona municipality that enters the Mosquito Alert model as a presence,",
  "with the model's covariates at the report location. No participant identifiers.",
  loc_txt,
  "The private green layer behind dist_private_green_m was provided by the Agencia de Salut Publica de Barcelona and is not redistributed; only the per-report distance is released.",
  "The full public Mosquito Alert report dataset is at https://doi.org/10.5281/zenodo.597466 (daily versions; v1.055.2026 of 24 Feb 2026",
  sprintf("was current when this analysis was prepared and holds %s of these %s records by report_id; the rest postdate it).", format(n_public, big.mark = ","), format(nrow(x), big.mark = ",")),
  "", sprintf("Version %s. Built by `scripts/make_ma_open_presences.R` of the replication code (https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication).", version), "Licence: CC BY 4.0. Cite the article ('Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making') and this package.", "",
  frictionless_loading_section(c(presences = "mosquito_alert_presences")))
dir <- sprintf("data/open/mosquito_alert_presences_v%s", version)
write_frictionless_package(list(mosquito_alert_presences = x), list(mosquito_alert_presences = fields), dir,
  name = "mosquito-alert-presences-barcelona", title = "Mosquito Alert Ae. albopictus presence records, Barcelona 2018-2026 (as used in the article)",
  description = "Validated Aedes albopictus reports from Mosquito Alert inside Barcelona municipality that the models of the article 'Nowcasting, Hindcasting, and Forecasting Urban Vector Mosquitoes for Public Health Decision-Making' treat as presences, with model covariates.",
  version = version, readme = paste(readme, collapse = "\n"), provenance = list(generated_by = "scripts/make_ma_open_presences.R", code_repository = "https://github.com/Mosquito-Alert/nowcasting-urban-mosquitoes-replication", public_dataset_version = "10.5281/zenodo.18751762"))
cat(sprintf("wrote %s: %d presences; validation: %s\n", dir, nrow(x), paste(names(table(x$validation)), table(x$validation), collapse = ", ")))
