#!/usr/bin/env python3
"""Scan the assembled ERA5 hourly record for missing hours and wrong grids.

Per-file checks cannot see a hole that straddles two files, and the monthly
files are only a filing convention: what the pipeline consumes is the union of
their valid times. This walks every GRIB in data/era5_hourly, takes the union
of the hours present for one variable, and reports (a) any hour missing between
the first and last hour of the requested window and (b) any file whose grid
differs from the reference (the newest file's). Exit status 1 if anything is
wrong, so that a launcher can stop before the pipeline is built.

Usage: python scripts/verify_era5_hours.py <first day> <last day>
       e.g. 2017-12-01 2026-11-28, the window that scripts/pipeline_run_checks.R checks
       --months   also print the months needing a re-fetch, one per line
"""
import sys, collections, calendar
from pathlib import Path
from datetime import datetime, timedelta
import eccodes

ROOT = Path(__file__).resolve().parents[1]
GRIBS = ROOT / "data" / "era5_hourly"


def file_census(path, shortname="2t"):
    """(valid times of `shortname`, grid signature, messages per variable) for one GRIB."""
    vts, grid, per_var = set(), None, collections.Counter()
    with open(path, "rb") as fh:
        while True:
            gid = eccodes.codes_grib_new_from_file(fh)
            if gid is None: break
            try:
                if grid is None:
                    grid = tuple(round(float(eccodes.codes_get(gid, k)), 3) for k in (
                        "Ni", "Nj", "latitudeOfFirstGridPointInDegrees", "longitudeOfFirstGridPointInDegrees",
                        "latitudeOfLastGridPointInDegrees", "longitudeOfLastGridPointInDegrees"))
                sn = eccodes.codes_get(gid, "shortName"); per_var[sn] += 1
                if sn != shortname: continue
                d = int(eccodes.codes_get(gid, "dataDate")); t = int(eccodes.codes_get(gid, "dataTime"))
                s = int(eccodes.codes_get(gid, "step")) if eccodes.codes_is_defined(gid, "step") else 0
                vts.add(datetime.strptime(f"{d:08d}{t:04d}", "%Y%m%d%H%M") + timedelta(hours=s))
            finally:
                eccodes.codes_release(gid)
    return vts, grid, per_var


def main(start, end, want_months=False):
    lo = datetime.strptime(start, "%Y-%m-%d"); hi = datetime.strptime(end, "%Y-%m-%d") + timedelta(hours=23)
    files = sorted(GRIBS.glob("era5_*_allvars.grib"))
    if not files: sys.exit("no GRIB files")
    ref = file_census(files[-1])[1]
    have, wrong_grid = set(), []
    for f in files:
        try:
            vts, grid, per_var = file_census(f)
        except Exception as exc:                                  # noqa: BLE001
            wrong_grid.append((f.name, f"unreadable: {exc}")); continue
        if grid != ref: wrong_grid.append((f.name, f"grid {grid} != {ref}"))
        # The layout of each file, not only the union. A file whose span is
        # shifted (it starts at 01:00, or ends at 00:00 of the next month) can
        # hide a hole in its neighbour: the union looks complete until the
        # neighbour is re-fetched, and the hole then appears a month later.
        # Every such file is reported at once.
        y, m = int(f.name[5:9]), int(f.name[10:12])
        if vts and (y, m) >= (lo.year, lo.month):
            want_lo = max(datetime(y, m, 1), lo)
            want_hi = min(datetime(y, m, calendar.monthrange(y, m)[1], 23), hi)
            if min(vts) != want_lo or max(vts) != want_hi:
                wrong_grid.append((f.name, f"span {min(vts):%m-%d %H:%M}..{max(vts):%m-%d %H:%M}, want {want_lo:%m-%d %H:%M}..{want_hi:%m-%d %H:%M}"))
        # every variable must be present for every hour the file covers
        if per_var and len(set(per_var.values())) > 1:
            wrong_grid.append((f.name, f"unequal variable counts {dict(per_var)}"))
        have |= vts
    want = {lo + timedelta(hours=i) for i in range(int((hi - lo).total_seconds() // 3600) + 1)}
    missing = sorted(want - have)
    print(f"reference grid {ref}")
    print(f"window {lo:%Y-%m-%d %H:%M} .. {hi:%Y-%m-%d %H:%M}: {len(want)} hours wanted, {len(missing)} missing")
    if wrong_grid:
        print(f"{len(wrong_grid)} file(s) on the wrong grid, mis-laid-out, or unreadable:")
        for n, why in wrong_grid[:10]: print("  ", n, why)
    months = sorted({(m.year, m.month) for m in missing} | {tuple(int(x) for x in n[5:12].split("_")) for n, _ in wrong_grid})
    if missing:
        runs, cur = [], [missing[0]]
        for t in missing[1:]:
            if t - cur[-1] == timedelta(hours=1): cur.append(t)
            else: runs.append(cur); cur = [t]
        runs.append(cur)
        print(f"{len(runs)} gap(s); longest {max(len(r) for r in runs)} h:")
        for r in runs[:12]:
            print(f"   {r[0]:%Y-%m-%d %H:%M} .. {r[-1]:%Y-%m-%d %H:%M}  ({len(r)} h)")
    if want_months:
        for y, m in months: print(f"MONTH {y}-{m:02d}")
    return 1 if (missing or wrong_grid) else 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit(main(args[0], args[1], "--months" in sys.argv))
