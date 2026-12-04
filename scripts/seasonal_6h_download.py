#!/usr/bin/env python3
"""Download the SEAS5 seasonal forecast at 6-hourly steps for the issue months
the evaluation uses (January to September of 2018-2025) and for the most recent
issue month (the current outlook), to data/seasonal/6h/. Six-hourly steps give
the forecast's own course of temperature within the day; with the daily minimum
and maximum, the hourly series is reconstructed through the forecast's own
values rather than from a climatological diurnal shape
(reconstruct_seasonal_hourly_6h() in R/seasonal_functions.R).

Calls scripts/seasonal_download.py once per issue month, with the Python of
.venv, one month at a time; skips months already on disk and continues past a
failed month (as seasonal_hindcast_download.py does).
"""
import os
import subprocess
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "data" / "seasonal" / "6h"


def current_init():
    """The most recent SEAS5 init expected to be available from CDS.

    SEAS5 is initialised on the 1st of each month and released a day or two
    later, so from the 2nd onward the current month is taken, and before that
    the previous month. Override with SEASONAL_INIT_YEAR/MONTH (e.g. if
    the CDS release slips, or to backfill a specific init).
    """
    y = os.environ.get("SEASONAL_INIT_YEAR")
    mo = os.environ.get("SEASONAL_INIT_MONTH")
    if y and mo:
        return int(y), int(mo)
    today = date.today()
    if today.day >= 2:
        return today.year, today.month
    prev = date(today.year, today.month, 1) - __import__("datetime").timedelta(days=1)
    return prev.year, prev.month


def targets():
    for y in range(2018, 2026):        # 2018..2025
        for mo in range(1, 10):        # Jan..Sep
            yield y, mo
    cy, cmo = current_init()
    print(f"current outlook init target: {cy}-{cmo:02d}", flush=True)
    yield cy, cmo                       # rolling current outlook init


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    todo = list(targets())
    print(f"6-hourly download: {len(todo)} inits -> {OUTDIR}", flush=True)
    ok = skip = fail = 0
    for y, mo in todo:
        out = OUTDIR / f"seasonal_ecmwf51_{y}_{mo:02d}.grib"
        if out.exists() and out.stat().st_size > 1_000_000:
            skip += 1
            print(f"  skip {y}-{mo:02d} (exists)", flush=True)
            continue
        env = dict(os.environ,
                   SEASONAL_INIT_YEAR=str(y), SEASONAL_INIT_MONTH=str(mo),
                   SEASONAL_STEP_H="6", SEASONAL_MAX_LEAD_H="4320",
                   SEASONAL_OUT=str(out))
        print(f"  downloading {y}-{mo:02d} (6-hourly) ...", flush=True)
        r = subprocess.run([str(ROOT / ".venv/bin/python3"),
                            str(ROOT / "scripts/seasonal_download.py")],
                           env=env, capture_output=True, text=True)
        if r.returncode == 0 and out.exists() and out.stat().st_size > 1_000_000:
            ok += 1
            print(f"    OK {y}-{mo:02d} ({out.stat().st_size:,} b)", flush=True)
        else:
            fail += 1
            print(f"    FAIL {y}-{mo:02d}: {(r.stdout + r.stderr).strip()[-250:]}", flush=True)
    print(f"Done. ok={ok} skip={skip} fail={fail} of {len(todo)}", flush=True)


if __name__ == "__main__":
    main()
