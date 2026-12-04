#!/usr/bin/env python3
"""
ERA5 Data Wrangling Script - Monthly Files (Barcelona)

Converts hourly ERA5-Land GRIB files into compressed monthly CSVs in long
format. Input GRIBs are expected under data/era5_hourly (see era5_download.py).
Outputs are written to data/era5_hourly_processed, including a rolling
3-month summary.

Requires:
- the GRIB files written by era5_download.py
- cfgrib + eccodes backend available for reading GRIB
"""

from datetime import datetime
from pathlib import Path
import json
import multiprocessing
import warnings
import gc
import sys

import pandas as pd
import xarray as xr

# Suppress xarray future warnings about timedelta decoding
warnings.filterwarnings("ignore", message=".*timedelta64.*", category=FutureWarning)

# Time bounds
CURRENT_MONTH = datetime.now().month
CURRENT_YEAR = datetime.now().year

# Paths
PROJECT_ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = PROJECT_ROOT / "data" / "era5_hourly"
PROCESSED_DIR = PROJECT_ROOT / "data" / "era5_hourly_processed"
PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
METADATA_FILE = PROCESSED_DIR / "processing_metadata.json"

# An output smaller than this is taken as truncated and the month is processed
# again. A processed month for Barcelona is a small extract, about 20-31 KB
# gzipped, and a partial current month can be a few KB, so the threshold stays
# well below both. Set above the size of complete months, it would have them
# rewritten on every run: the new gzip bytes change the hash of
# era5_hourly_processed and invalidate every target downstream of it (hours of
# rebuilding).
MIN_PROCESSED_BYTES = 5_000

# Performance tuning
MAX_WORKERS = min(6, multiprocessing.cpu_count())

# Static configuration
DAYS_ALL = [
    "01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12",
    "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24",
    "25", "26", "27", "28", "29", "30", "31",
]


def load_metadata():
    if METADATA_FILE.exists():
        return json.loads(METADATA_FILE.read_text())
    return {"processed_months": [], "last_updated": None}


def save_metadata(metadata):
    metadata["last_updated"] = datetime.now().isoformat()
    METADATA_FILE.write_text(json.dumps(metadata, indent=2))


def discover_available_data():
    print("🔍 Scanning data/era5_hourly for GRIB files...")
    if not INPUT_DIR.exists():
        print(f"✗ Error: Input directory does not exist: {INPUT_DIR}")
        return {}

    data_by_month = {}
    file_count = 0

    for filepath in INPUT_DIR.glob("era5_*.grib"):
        parts = filepath.stem.split("_")
        if len(parts) < 3 or parts[0] != "era5":
            continue
        try:
            year = int(parts[1])
            month = int(parts[2])
            # A file name with a variable name (one file per variable) keeps it; an allvars file has a single key
            variable = "_".join(parts[3:]) if len(parts) > 3 else "allvars"
        except ValueError:
            continue

        if not (1900 <= year <= CURRENT_YEAR and 1 <= month <= 12):
            continue

        month_key = f"{year}_{month:02d}"
        bucket = data_by_month.setdefault(month_key, {"year": year, "month": month, "variables": {}})
        bucket["variables"][variable] = filepath
        file_count += 1

    print(f"✓ Found {file_count} GRIB files across {len(data_by_month)} months")
    return data_by_month


def check_file_exists(filepath: Path) -> bool:
    return filepath.exists() and filepath.stat().st_size > 1024


def load_grib_to_long_format(filepath: Path, variable_name: str, year: int, month: int) -> pd.DataFrame:
    try:
        try:
            with xr.open_dataset(filepath, engine="cfgrib", chunks={"time": 100}) as ds:
                df = ds.to_dataframe()
        except Exception:
            with xr.open_dataset(filepath, engine="cfgrib") as ds:
                df = ds.to_dataframe()

        df = df.reset_index()
        potential_coord_cols = [
            "latitude",
            "longitude",
            "time",
            "step",
            "valid_time",
            "number",
            "surface",
            "heightAboveGround",
            "isobaricInhPa",
        ]
        coord_cols = [c for c in potential_coord_cols if c in df.columns]
        value_cols = [c for c in df.columns if c not in coord_cols]
        if not value_cols:
            return pd.DataFrame()

        time_col = "valid_time" if "valid_time" in df.columns else "time"
        id_vars = [c for c in ["latitude", "longitude", time_col] if c in df.columns]
        df_long = pd.melt(df, id_vars=id_vars, value_vars=value_cols, var_name="grib_variable_name", value_name="value")
        if time_col != "time":
            df_long = df_long.rename(columns={time_col: "time"})

        df_long = df_long.assign(variable_name=variable_name, year=year, month=month)
        df_long["latitude"] = pd.to_numeric(df_long["latitude"], errors="coerce").astype("float32")
        df_long["longitude"] = pd.to_numeric(df_long["longitude"], errors="coerce").astype("float32")

        if df_long["value"].dtype == "object":
            def convert_value(x):
                if pd.isna(x):
                    return x
                if hasattr(x, "total_seconds"):
                    return float(x.total_seconds())
                return x
            df_long["value"] = df_long["value"].apply(convert_value)

        df_long["value"] = pd.to_numeric(df_long["value"], errors="coerce")
        before = len(df_long)
        df_long = df_long.dropna(subset=["value"])
        if len(df_long) < before:
            print(f"  ⚠ Dropped {before - len(df_long)} rows with invalid values from {filepath.name}")

        if len(df_long) == 0:
            return pd.DataFrame()

        df_long["value"] = df_long["value"].astype("float32")
        df_long["year"] = df_long["year"].astype("int16")
        df_long["month"] = df_long["month"].astype("int8")

        df_long = df_long[["latitude", "longitude", "time", "variable_name", "grib_variable_name", "value", "year", "month"]]
        return df_long
    except Exception as e:  # pragma: no cover
        print(f"✗ Error loading {filepath.name}: {e}")
        return pd.DataFrame()


def process_month(year: int, month: int, variables_dict: dict, force: bool = False):
    month_key = f"{year}_{month:02d}"
    print(f"\n📅 Processing {year}-{month:02d}")
    year_dir = PROCESSED_DIR / str(year)
    year_dir.mkdir(parents=True, exist_ok=True)
    output_file = year_dir / f"era5_{year}_{month:02d}_all_variables.csv.gz"

    # `force` carries the caller's decision to redo the month (GRIB newer than the
    # CSV, or CSV missing or too small). Without it, this guard would see a CSV of
    # sufficient size and return success with nothing written, and a growing
    # current month would keep the days of its first processing.
    if not force and output_file.exists() and output_file.stat().st_size > MIN_PROCESSED_BYTES:
        print(f"✓ Already processed: {output_file.name} ({output_file.stat().st_size / 1024 / 1024:.1f} MB)")
        return True, month_key, 0
    elif output_file.exists():
        size_mb = output_file.stat().st_size / 1024 / 1024
        print(f"⚠ Reprocessing {output_file.name}: existing file is small ({size_mb:.2f} MB)")

    monthly_data = []
    files_processed = 0

    for variable_name, filepath in variables_dict.items():
        if not check_file_exists(filepath):
            print(f"⚠ Missing file: {filepath.name}")
            continue
        print(f"  ✓ Processing: {variable_name}")
        df_var = load_grib_to_long_format(filepath, variable_name, year, month)
        if not df_var.empty:
            monthly_data.append(df_var)
            files_processed += 1
        else:
            print(f"  ⚠ No data from: {variable_name}")

    if not monthly_data:
        print(f"  ✗ No data processed for {year}-{month:02d}")
        return False, month_key, 0

    print(f"  📊 Combining {len(monthly_data)} variables...")
    df_month = pd.concat(monthly_data, ignore_index=True)
    print(f"  💾 Saving to: {output_file.name}")
    df_month.to_csv(output_file, index=False, compression="gzip")
    size_mb = output_file.stat().st_size / (1024 * 1024)
    print(f"  ✓ Saved: {len(df_month):,} rows, {size_mb:.1f} MB")

    del df_month, monthly_data
    gc.collect()
    return True, month_key, files_processed


def create_recent_combined_file():
    print("\n📋 Creating recent data summary...")
    recent_files = []
    for year_dir in sorted(PROCESSED_DIR.glob("*"), reverse=True):
        if year_dir.is_dir():
            for monthly_file in sorted(year_dir.glob("era5_*.csv.gz"), reverse=True):
                recent_files.append(monthly_file)
                if len(recent_files) >= 3:
                    break
            if len(recent_files) >= 3:
                break

    if not recent_files:
        print("  ⚠ No recent files to combine.")
        return None

    combined_file = PROCESSED_DIR / "era5_recent_3months.csv.gz"
    print(f"  📊 Combining {len(recent_files)} recent files...")

    recent_data = []
    for file in recent_files:
        df = pd.read_csv(file)
        recent_data.append(df)
        print(f"  ✓ Loaded: {file.name} ({len(df):,} rows)")

    df_combined = pd.concat(recent_data, ignore_index=True)
    df_combined.to_csv(combined_file, index=False, compression="gzip")
    size_mb = combined_file.stat().st_size / (1024 * 1024)
    print(f"  💾 Saved recent summary: {len(df_combined):,} rows, {size_mb:.1f} MB")
    return combined_file


def main():
    print("ERA5 Data Wrangling - Monthly File Organization")
    print("=" * 60)
    print(f"Run time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    metadata = load_metadata()
    processed_months = set(metadata.get("processed_months", []))

    data_by_month = discover_available_data()
    if not data_by_month:
        print("✗ No valid ERA5 GRIB files found.")
        sys.exit(1)

    print(f"📊 Found data for {len(data_by_month)} months")
    print(f"📋 Previously processed: {len(processed_months)} months")

    total_processed = 0
    total_files = 0
    size_flagged = 0  # complete months flagged "too small" (see guard note below)

    for month_key in sorted(data_by_month.keys()):
        # Skip a month only if it was processed, its output is complete and no
        # GRIB input is newer than the output. The rule on modification times
        # makes the current partial month re-wrangle as new days arrive: its
        # GRIB is re-downloaded and grows, so it is always newer than the CSV.
        if month_key in processed_months:
            year = data_by_month[month_key]["year"]
            month = data_by_month[month_key]["month"]
            output_file = PROCESSED_DIR / str(year) / f"era5_{year}_{month:02d}_all_variables.csv.gz"
            output_ok = output_file.exists() and output_file.stat().st_size > MIN_PROCESSED_BYTES
            gribs_newer = output_ok and any(
                fp.stat().st_mtime > output_file.stat().st_mtime
                for fp in data_by_month[month_key]["variables"].values()
                if fp.exists()
            )
            if output_ok and not gribs_newer:
                print(f"⏭ Skipping {month_key} (already processed, inputs unchanged)")
                continue
            elif gribs_newer:
                print(f"⚠ Will reprocess {month_key}: GRIB input is newer than the processed CSV")
            else:
                size_flagged += 1
                print(f"⚠ Will reprocess {month_key}: processed output missing or too small")
        month_info = data_by_month[month_key]
        # force=True whenever the outer loop decided this month must be redone
        # (GRIB newer than CSV, or CSV missing/too small); see process_month().
        success, processed_key, files_count = process_month(
            month_info["year"], month_info["month"], month_info["variables"],
            force=(month_key in processed_months)
        )
        if success:
            processed_months.add(processed_key)
            total_processed += 1
            total_files += files_count

    # Check of the size threshold: one or two undersized months are a truncated
    # file (the guard doing its job) or the partial current month; a large batch
    # means MIN_PROCESSED_BYTES does not match what real files look like, and
    # every flagged month would be rewritten on each run, whose changed bytes
    # invalidate the whole downstream targets chain (hours of rebuilding).
    if size_flagged > 3:
        print(f"🚨 WARNING: {size_flagged} previously processed months flagged as "
              f"'too small' in one run. MIN_PROCESSED_BYTES ({MIN_PROCESSED_BYTES}) "
              f"is probably miscalibrated against real file sizes -- check "
              f"min/max sizes of known-good monthly files before trusting this run.")

    metadata["processed_months"] = list(processed_months)
    save_metadata(metadata)

    create_recent_combined_file()

    print("\n" + "=" * 60)
    print("FINAL SUMMARY")
    print("=" * 60)
    print(f"Months processed this run: {total_processed}")
    print(f"Files processed this run: {total_files}")
    print(f"Total months available: {len(data_by_month)}")
    print(f"Output directory: {PROCESSED_DIR}")
    print("=" * 60)
    print("✓ ERA5 monthly processing completed!")


if __name__ == "__main__":
    main()
