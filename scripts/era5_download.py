#!/usr/bin/env python3
"""
ERA5 Weather Data Download Script (Barcelona)

Downloads hourly ERA5-Land weather data for Barcelona municipality from 2018
through the latest available month. Outputs one GRIB file per month to
data/era5_hourly. Requires cdsapi, an account at the Copernicus Climate Data
Store with its key in ~/.cdsapirc, and eccodes to test the files already on
disk (without it, a rule on file size is used).

Environment variables (all optional):
  ERA5_START_DATE, ERA5_END_DATE   download only this window (YYYY-mm-dd)
  ERA5_START_YEAR, ERA5_END_YEAR   otherwise these years (default 2018 to the current year)
  ERA5_FREEZE=1                    keep every month already on disk; fetch only missing months
  ERA5_FORCE_ALL=1                 re-fetch every month
"""

import cdsapi
from datetime import timedelta, datetime, date
import calendar
from pathlib import Path
import os

# Time range (defaults)
current_month = datetime.now().month
current_year = datetime.now().year


def _parse_date_env(varname: str):
    val = os.getenv(varname)
    if not val:
        return None
    return datetime.strptime(val, "%Y-%m-%d").date()


# Optional date-bounded download (preferred).
# Use this to download only the needed analysis window.
start_date = _parse_date_env("ERA5_START_DATE")
end_date = _parse_date_env("ERA5_END_DATE")


def _parse_int_env(varname: str):
    val = os.getenv(varname)
    return int(val) if val else None


# Fallback year-bounded download.
start_year = _parse_int_env("ERA5_START_YEAR")
end_year = _parse_int_env("ERA5_END_YEAR")

if start_date and end_date and start_date > end_date:
    raise ValueError("ERA5_START_DATE must be <= ERA5_END_DATE")

if start_year is None:
    # Default to the project's main analysis window.
    start_year = 2018
if end_year is None:
    end_year = current_year

# If explicit dates are provided, ensure the year loop spans those dates.
# This allows downloading small lag buffers that begin in the prior year
# (e.g., 2017-12 for a 2018-01 analysis start).
if start_date and end_date:
    start_year = start_date.year
    end_year = end_date.year

def grib_coverage(path):
    """Content-based completeness of one monthly ERA5-Land GRIB.

    Returns (n_messages, last_valid_time, has_era5t, grid) or None if eccodes is
    not importable. `grid` is (Ni, Nj, lat1, lon1, lat2, lon2): the CDS service
    has subset the same bounding box in two ways (2x2 cells at 41.409/41.308 x
    2.048/2.148, three valid; and, from late 2025, 2x1 at 41.4 x 2.1/2.2, one
    valid). A record that mixes the two grids makes the city series jump where
    they meet. Any month whose grid differs from the newest file's is
    re-fetched, which keeps the whole record on one grid. Valid time = dataDate + dataTime + step (ERA5-Land hourly values
    are forecast steps from a 00 UTC analysis). expver 0005 marks ERA5T, the
    preliminary product that ECMWF later replaces with final ERA5 (expver 0001);
    a month that still carries ERA5T long after it closed should be re-fetched.
    File size cannot tell any of this: a month with three weeks of data is well
    over 400 KB, the threshold of the size rule, and would be kept as complete.
    """
    try:
        import eccodes
    except ImportError:
        return None
    # A file killed mid-download is a truncated GRIB: treat any read failure as
    # "incomplete" so the month is simply re-fetched, never as a crash.
    try:
        return _grib_coverage_inner(path, eccodes)
    except Exception as exc:                       # noqa: BLE001
        print(f"  (unreadable GRIB {path.name if hasattr(path,'name') else path}: {exc})")
        return 0, None, False, None


def _grib_coverage_inner(path, eccodes):
    n = 0
    last = None
    era5t = False
    grid = None
    with open(path, "rb") as fh:
        while True:
            gid = eccodes.codes_grib_new_from_file(fh)
            if gid is None:
                break
            n += 1
            try:
                if grid is None:
                    grid = tuple(round(float(eccodes.codes_get(gid, k)), 3) for k in (
                        "Ni", "Nj", "latitudeOfFirstGridPointInDegrees", "longitudeOfFirstGridPointInDegrees",
                        "latitudeOfLastGridPointInDegrees", "longitudeOfLastGridPointInDegrees"))
                d = int(eccodes.codes_get(gid, "dataDate"))
                t = int(eccodes.codes_get(gid, "dataTime"))
                step = int(eccodes.codes_get(gid, "step")) if eccodes.codes_is_defined(gid, "step") else 0
                ev = str(eccodes.codes_get(gid, "expver")).strip() if eccodes.codes_is_defined(gid, "expver") else ""
                if ev in ("5", "0005"):
                    era5t = True
                vt = datetime.strptime(f"{d:08d}{t:04d}", "%Y%m%d%H%M") + timedelta(hours=step)
                if last is None or vt > last:
                    last = vt
            finally:
                eccodes.codes_release(gid)
    return n, last, era5t, grid

# Output directory
project_root = Path(__file__).resolve().parents[1]
output_dir = project_root / "data" / "era5_hourly"
output_dir.mkdir(parents=True, exist_ok=True)

# CDS client
a = cdsapi.Client()

# Counters
stats = {"needed": 0, "exists": 0, "downloaded": 0, "failed": 0, "regrid": 0}

# Reference grid: whatever the CDS service returns today for this request, read
# off the newest month on disk. Every other month must match it (see
# grib_coverage). ERA5_FORCE_ALL=1 re-fetches everything regardless.
_existing = sorted(output_dir.glob("era5_*_allvars.grib"))
REF_GRID = None
if _existing and not os.getenv("ERA5_FORCE_ALL"):
    _cov = grib_coverage(_existing[-1])
    if _cov is not None:
        REF_GRID = _cov[3]
        print(f"reference grid from {_existing[-1].name}: {REF_GRID}")

if start_date and end_date:
    print(f"Starting ERA5 download for {start_date} to {end_date} into {output_dir}")
else:
    print(f"Starting ERA5 download for years {start_year}-{end_year} into {output_dir}")

# Number of recently completed months to refresh, against partial-month files
# written when the script ran mid-month. Not used below: the test of each
# month's content (grib_coverage) finds partial months.
REFRESH_RECENT_MONTHS = 2

variables = [
    "2m_dewpoint_temperature",
    "2m_temperature",
    "10m_u_component_of_wind",
    "10m_v_component_of_wind",
    "surface_pressure",
    "total_precipitation",
]

days_all = [
    "01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12",
    "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24",
    "25", "26", "27", "28", "29", "30", "31",
]

hours = [
    "00:00", "01:00", "02:00", "03:00", "04:00", "05:00", "06:00", "07:00", "08:00", "09:00", "10:00", "11:00",
    "12:00", "13:00", "14:00", "15:00", "16:00", "17:00", "18:00", "19:00", "20:00", "21:00", "22:00", "23:00",
]

# Barcelona bbox from st_bbox(bcn_map) %>% st_transform(4326)
area_bcn = [41.471439, 2.048001, 41.308666, 2.238978]  # [North, West, South, East]

for year in range(start_year, end_year + 1):
    if start_date and end_date:
        # When bounded by explicit dates, iterate full months but skip months outside the range.
        months = list(range(1, 13))
    else:
        months = list(range(1, current_month + 1)) if year == current_year else list(range(1, 13))
    for month in months:
        # Skip months outside the requested date window.
        if start_date and end_date:
            month_start = date(year, month, 1)
            month_end = date(year, month, calendar.monthrange(year, month)[1])
            if month_end < start_date or month_start > end_date:
                continue

        fname = f"era5_{year}_{month:02d}_allvars.grib"
        fpath = output_dir / fname
        stats["needed"] += 1

        # Decide which days to request.
        # - If date-bounded: only the intersection of this month with [start_date, end_date].
        # - Else: full month, except current month (only up to today's day-of-month).
        if start_date and end_date:
            lo = start_date.day if (year == start_date.year and month == start_date.month) else 1
            hi = end_date.day if (year == end_date.year and month == end_date.month) else calendar.monthrange(year, month)[1]
            days = [f"{d:02d}" for d in range(lo, hi + 1)]
        else:
            if year == current_year and month == current_month:
                last_day = datetime.now().day
            else:
                last_day = calendar.monthrange(year, month)[1]
            days = [f"{d:02d}" for d in range(1, last_day + 1)]

        # Decide by content, not size. A month is complete when its last valid
        # hour reaches the last requested day at 23:00 -- or, for a month that is
        # still accruing (ERA5T lags real time by ~5 days), reaches the latest
        # hour ECMWF can have published. A closed month still carrying ERA5T
        # (expver 0005) is re-fetched once it is old enough for final ERA5.
        # Size alone would let a truncated month pass.
        last_wanted_day = int(days[-1])
        wanted_last = datetime(year, month, last_wanted_day, 23, 0)
        publish_edge = datetime.now() - timedelta(days=6)   # ERA5T availability
        month_end = date(year, month, calendar.monthrange(year, month)[1])
        closed_long_ago = (date.today() - month_end).days > 90
        # ERA5_FREEZE=1: a rebuild on the same inputs as an earlier build (the models
        # change, the data do not). Every month already on disk is kept exactly as it is
        # (no refresh of open months, no replacement of ERA5T by final ERA5, no queue
        # waits); only a month that is missing altogether is fetched.
        if fpath.exists() and os.getenv("ERA5_FREEZE"):
            print(f"= Frozen: {fname} kept as is (ERA5_FREEZE set)")
            stats["exists"] += 1
            continue
        if fpath.exists():
            cov = grib_coverage(fpath)
            if cov is None:
                # eccodes unavailable: fall back to the size rule, but never trust
                # it for a month that is still open
                is_open = (year == current_year and month == current_month) or (
                    start_date and end_date and year == end_date.year and month == end_date.month)
                complete = (not is_open) and fpath.stat().st_size > 400_000
                why = "size only (eccodes not importable)"
            else:
                n_msgs, last_valid, has_era5t, grid = cov
                reaches = last_valid is not None and last_valid >= min(wanted_last, publish_edge)
                same_grid = (REF_GRID is None) or (grid == REF_GRID)
                complete = reaches and same_grid and not (has_era5t and closed_long_ago) and not os.getenv("ERA5_FORCE_ALL")
                if not same_grid:
                    stats["regrid"] += 1
                why = (f"{n_msgs} msgs, last {last_valid:%Y-%m-%d %H:%M}, "
                       f"{'ERA5T' if has_era5t else 'final'}, grid {grid}"
                       + ("" if same_grid else f" != reference {REF_GRID}"))
            if complete:
                print(f"✓ Complete: {fname} ({why})")
                stats["exists"] += 1
                continue
            print(f"↻ Refreshing {fname}: {why}")

        print(f"⬇ Downloading: {fname} (all variables)")
        try:
            a.retrieve(
                "reanalysis-era5-land",
                {
                    "variable": variables,
                    "year": f"{year}",
                    "month": f"{month:02d}",
                    "day": days,
                    "time": hours,
                    "area": area_bcn,
                    "data_format": "grib",
                    "download_format": "unarchived",
                },
                str(fpath),
            )
            stats["downloaded"] += 1
            size = fpath.stat().st_size if fpath.exists() else 0
            print(f"✓ Downloaded: {fname} ({size:,} bytes)")
        except Exception as e:  # pragma: no cover
            stats["failed"] += 1
            print(f"✗ Failed: {fname}: {e}")

print("\n" + "=" * 60)
print("DOWNLOAD SUMMARY")
print("=" * 60)
print(f"Total needed:     {stats['needed']}")
print(f"Already existed:  {stats['exists']}")
print(f"Downloaded:       {stats['downloaded']}")
print(f"Failed:           {stats['failed']}")
success_rate = (stats["exists"] + stats["downloaded"]) / stats["needed"] * 100 if stats["needed"] else 0
print(f"Success rate:     {success_rate:.1f}%")
print("=" * 60)
