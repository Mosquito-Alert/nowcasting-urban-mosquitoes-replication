#!/usr/bin/env python3
"""
Wrangle a CDS seasonal-forecast GRIB (from seasonal_download.py) into a tidy long
CSV the R prediction step can consume.

Output columns: number (ensemble member), valid_time (UTC), variable, value.
Values are the Barcelona-bbox spatial mean (the bbox is small; a mean over its few
grid cells is a reasonable point estimate). Variables use ERA5-comparable names so
the smart-trap covariates can be reconstructed the same way as for ERA5:
  t2m -> temp_2m_k (K), d2m -> dewpoint_2m_k (K), u10, v10 (m/s),
  sp -> surface_pressure (Pa), tp -> total_precipitation (m, accumulated).

Requires cfgrib + eccodes. Because tp is accumulated and the others are
instantaneous, we read with cfgrib.open_datasets (which splits heterogeneous
messages) and concatenate.

Config via env:
  SEASONAL_GRIB (input path; default: newest data/seasonal/*.grib)
  SEASONAL_CSV  (output; default: <grib>.csv.gz)
"""
import os
import sys
from pathlib import Path

import cfgrib
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]

# GRIB shortName -> friendly, ERA5-comparable variable name.
VAR_MAP = {
    "t2m": "temp_2m_k",
    "mx2t24": "temp_2m_max_k",   # daily max 2m temp (last 24h) -- diurnal anchor
    "mn2t24": "temp_2m_min_k",   # daily min 2m temp (last 24h) -- diurnal anchor
    "d2m": "dewpoint_2m_k",
    "u10": "wind_u10",
    "v10": "wind_v10",
    "sp": "surface_pressure",
    "tp": "total_precipitation",
}


def _newest_grib():
    d = PROJECT_ROOT / "data" / "seasonal"
    gribs = sorted(d.glob("*.grib"), key=lambda p: p.stat().st_mtime, reverse=True)
    return gribs[0] if gribs else None


def main():
    grib = os.getenv("SEASONAL_GRIB") or (_newest_grib() and str(_newest_grib()))
    if not grib or not Path(grib).exists():
        sys.exit(f"No seasonal GRIB found (SEASONAL_GRIB={grib}).")
    grib = Path(grib)
    out = Path(os.getenv("SEASONAL_CSV", str(grib.with_suffix(".csv.gz"))))

    print(f"Reading {grib}", flush=True)
    datasets = cfgrib.open_datasets(str(grib), backend_kwargs={"indexpath": ""})

    frames = []
    for ds in datasets:
        latlon = [d for d in ("latitude", "longitude") if d in ds.dims]
        dsm = ds.mean(dim=latlon) if latlon else ds            # Barcelona spatial mean
        df = dsm.to_dataframe().reset_index()
        keep = [c for c in ("number", "valid_time", "step", "time") if c in df.columns]
        val_cols = [c for c in df.columns if c in VAR_MAP]
        if not val_cols:
            continue
        long = df.melt(id_vars=keep, value_vars=val_cols, var_name="grib_var", value_name="value")
        frames.append(long)

    if not frames:
        sys.exit("No recognized variables found in the seasonal GRIB.")

    out_df = pd.concat(frames, ignore_index=True)
    out_df["variable"] = out_df["grib_var"].map(VAR_MAP)
    # normalise the valid time column
    if "valid_time" not in out_df.columns and "time" in out_df.columns:
        out_df = out_df.rename(columns={"time": "valid_time"})
    if "number" not in out_df.columns:
        out_df["number"] = 0  # single-member fallback
    out_df = out_df.dropna(subset=["value"])
    keep_cols = [c for c in ["number", "valid_time", "step", "variable", "value"] if c in out_df.columns]
    out_df = out_df[keep_cols].sort_values(["variable", "number", "valid_time"])

    out.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out, index=False, compression="gzip")
    print(f"Wrote {len(out_df):,} rows, {out_df['number'].nunique()} members, "
          f"{out_df['variable'].nunique()} variables -> {out}", flush=True)


if __name__ == "__main__":
    main()
