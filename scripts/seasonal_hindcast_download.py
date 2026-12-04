#!/usr/bin/env python3
"""Download the ECMWF SEAS5 seasonal forecast for a range of initialisation
months (the hindcast evaluation set), over the Barcelona bbox, at daily steps
to 180 days, including daily min/max 2 m temperature (for diurnal downscaling).

One CDS request per init month, through scripts/seasonal_download.py with the
Python of .venv, run sequentially (CDS limits concurrency). Skips init months
already downloaded, logs each, and continues past a failed month so that a
single bad request does not stop the rest.

Env:
  HC_START_YM / HC_END_YM   inclusive init-month range, "YYYY-MM"
                            (default 2018-01 .. 2026-06)
"""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "data" / "seasonal"


def _parse_ym(s, default):
    if not s:
        return default
    y, m = s.split("-")
    return (int(y), int(m))


def months(start, end):
    y, m = start
    while (y, m) <= end:
        yield y, m
        m += 1
        if m > 12:
            y += 1
            m = 1


def main():
    start = _parse_ym(os.getenv("HC_START_YM"), (2018, 1))
    end = _parse_ym(os.getenv("HC_END_YM"), (2026, 6))
    OUTDIR.mkdir(parents=True, exist_ok=True)
    todo = list(months(start, end))
    print(f"Hindcast download: {len(todo)} init months {start[0]}-{start[1]:02d} .. "
          f"{end[0]}-{end[1]:02d}", flush=True)
    ok = skip = fail = 0
    for y, m in todo:
        out = OUTDIR / f"seasonal_ecmwf51_{y}_{m:02d}.grib"
        if out.exists() and out.stat().st_size > 100_000:
            skip += 1
            print(f"  skip {y}-{m:02d} (exists, {out.stat().st_size:,} b)", flush=True)
            continue
        env = dict(os.environ,
                   SEASONAL_INIT_YEAR=str(y), SEASONAL_INIT_MONTH=str(m),
                   SEASONAL_STEP_H="24", SEASONAL_MAX_LEAD_H="4320",
                   SEASONAL_OUT=str(out))
        print(f"  downloading {y}-{m:02d} ...", flush=True)
        r = subprocess.run([str(ROOT / ".venv/bin/python3"),
                            str(ROOT / "scripts/seasonal_download.py")],
                           env=env, capture_output=True, text=True)
        if r.returncode == 0 and out.exists() and out.stat().st_size > 100_000:
            ok += 1
            print(f"    OK {y}-{m:02d} ({out.stat().st_size:,} b)", flush=True)
        else:
            fail += 1
            msg = (r.stdout.strip()[-250:] + " | " + r.stderr.strip()[-250:])
            print(f"    FAIL {y}-{m:02d}: {msg}", flush=True)
    print(f"Done. ok={ok} skip={skip} fail={fail} of {len(todo)}", flush=True)


if __name__ == "__main__":
    main()
