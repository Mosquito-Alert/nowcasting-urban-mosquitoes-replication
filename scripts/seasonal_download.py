#!/usr/bin/env python3
"""
CDS Seasonal forecast download (Barcelona) — for real *forecasts* of the driving
weather, as opposed to the LFO-CV back-tests.

Downloads the "seasonal-original-single-levels" product (ECMWF SEAS5 by default)
for one forecast initialisation month, over the Barcelona bbox, at 6-hourly lead
times and for the full ensemble. The same six variables as ERA5, and the daily
extremes of temperature, so that the smart-trap model's covariates can be reconstructed (temperature, dewpoint -> RH, u/v wind ->
speed, surface pressure, total precipitation).

How the pipeline uses the files (R/seasonal_functions.R):
  - The smart-trap model is hourly with a circadian smooth, so the 6-hourly values
    are interpolated to hours, through the forecast's own values and its daily
    extremes, and the trained hourly model is applied to them.
  - The smart-trap signal is computed for each ensemble member, then averaged.
  - The forecast is used as it comes, without bias correction to ERA5-Land.

Auth: ~/.cdsapirc (same as ERA5).
Config via env (all optional):
  SEASONAL_INIT_YEAR / SEASONAL_INIT_MONTH  (default: current year/month)
  SEASONAL_ORIGIN (default "ecmwf")  SEASONAL_SYSTEM (default "51" = SEAS5)
  SEASONAL_MAX_LEAD_H (default 4320 = 180 days)   SEASONAL_STEP_H (default 6)
  SEASONAL_OUT (default data/seasonal/seasonal_<origin><system>_<year>_<month>.grib)
"""
import os
import sys
from datetime import datetime
from pathlib import Path

import cdsapi

PROJECT_ROOT = Path(__file__).resolve().parents[1]

# Barcelona bbox [North, West, South, East]. The seasonal (SEAS5) grid is coarse (~1 deg), so a
# tight city bbox contains zero grid points and MARS errors with "non-empty area
# crop/mask". Use a ~2 deg box around Barcelona (41.39 N, 2.15 E); wrangle_seasonal.py
# takes the spatial mean over the few cells as the Barcelona-area point estimate.
AREA_BCN = [42.4, 1.1, 40.4, 3.2]

VARIABLES = [
    "2m_temperature",
    "maximum_2m_temperature_in_the_last_24_hours",
    "minimum_2m_temperature_in_the_last_24_hours",
    "2m_dewpoint_temperature",
    "10m_u_component_of_wind",
    "10m_v_component_of_wind",
    "surface_pressure",
    "total_precipitation",
]


def _env(name, default):
    v = os.getenv(name)
    return v if v not in (None, "") else default


def main():
    now = datetime.now()  # noqa: DTZ005 (init month only)
    init_year = int(_env("SEASONAL_INIT_YEAR", now.year))
    init_month = int(_env("SEASONAL_INIT_MONTH", now.month))
    origin = _env("SEASONAL_ORIGIN", "ecmwf")
    system = _env("SEASONAL_SYSTEM", "51")
    max_lead_h = int(_env("SEASONAL_MAX_LEAD_H", "4320"))
    step_h = int(_env("SEASONAL_STEP_H", "6"))

    out_dir = PROJECT_ROOT / "data" / "seasonal"
    out_dir.mkdir(parents=True, exist_ok=True)
    default_out = out_dir / f"seasonal_{origin}{system}_{init_year}_{init_month:02d}.grib"
    out_path = Path(_env("SEASONAL_OUT", str(default_out)))

    # 6-hourly lead times from 0 to max_lead_h.
    leadtimes = [str(h) for h in range(0, max_lead_h + 1, step_h)]

    print(f"Seasonal download: {origin} system {system}, init {init_year}-{init_month:02d}, "
          f"{len(leadtimes)} lead times to {max_lead_h}h -> {out_path}", flush=True)

    c = cdsapi.Client()
    try:
        c.retrieve(
            "seasonal-original-single-levels",
            {
                "originating_centre": origin,
                "system": system,
                "variable": VARIABLES,
                "year": [str(init_year)],
                "month": [f"{init_month:02d}"],
                "day": ["01"],
                "leadtime_hour": leadtimes,
                "area": AREA_BCN,
                "data_format": "grib",
            },
            str(out_path),
        )
    except Exception as e:  # pragma: no cover
        sys.exit(f"Seasonal download failed: {e}")

    size = out_path.stat().st_size if out_path.exists() else 0
    print(f"Wrote {out_path} ({size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
