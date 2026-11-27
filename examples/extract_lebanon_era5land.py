"""Convert the three recorded ERA5-Land grid cells into Lebanon's daily UTC precipitation."""

from __future__ import annotations

import argparse
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile, is_zipfile

from netCDF4 import Dataset, num2date
import numpy as np
import pandas as pd

CELLS = {
    "TRIPOLI": (34.5, 35.9),
    "RAFIC_HARIRI_INTL": (33.8, 35.5),
    "HOUCHE_AL_OUMARA": (33.8, 35.8),
}
START = "1997-01-01"
END = "2020-12-31"
VARIABLE = "tp"
TIME_REFERENCE = "https://confluence.ecmwf.int/pages/viewpage.action?pageId=488056524"


def nc_payloads(path):
    if is_zipfile(path):
        with ZipFile(path) as z:
            files = [n for n in z.namelist() if n.lower().endswith((".nc", ".nc4"))]
            if not files:
                raise ValueError(f"{path.name} contains no NetCDF files.")
            for name in sorted(files):
                yield name, z.read(name)
    else:
        yield path.name, path.read_bytes()


def exact_cell(axis, coord):
    indexes = np.flatnonzero(np.isclose(axis, coord, rtol=0, atol=1e-5))
    if len(indexes) != 1:
        raise ValueError(f"Requested grid coordinate {coord} was not uniquely found.")
    return int(indexes[0])


def read_cells(name, payload):
    with Dataset(name, memory=payload) as ds:
        time_key = "valid_time" if "valid_time" in ds.variables else "time"
        clock = ds[time_key]
        selected = ds[VARIABLE]
        if selected.units not in {"m", "metre", "meters"}:
            raise ValueError(f"{name}: expected meters of total precipitation.")
        if getattr(selected, "GRIB_stepType", "accum") != "accum":
            raise ValueError(f"{name}: expected raw ERA5-Land accumulated precipitation.")
        if selected.dimensions != (time_key, "latitude", "longitude"):
            raise ValueError(f"{name}: unrecognized precipitation dimensions {selected.dimensions}.")
        stamps = num2date(clock[:], clock.units, getattr(clock, "calendar", "standard"),
                         only_use_cftime_datetimes=False)
        if any(t.hour or t.minute or t.second for t in stamps):
            raise ValueError(f"{name}: expected only 00 UTC validity times.")
        idx = pd.DatetimeIndex([datetime(t.year, t.month, t.day) for t in stamps])
        latitudes, longitudes = ds["latitude"][:], ds["longitude"][:]
        values = {}
        for station, (lat, lon) in CELLS.items():
            y, x = exact_cell(latitudes, lat), exact_cell(longitudes, lon)
            values[station] = np.asarray(np.ma.filled(selected[:, y, x], np.nan), dtype=float) * 1000
        return pd.DataFrame(values, index=idx)


def summarize(corrected, prior):
    delta = corrected - prior
    checks = {}
    for station in CELLS:
        lhs, rhs, changes = prior[station], corrected[station], delta[station]
        checks[station] = {
            "n_days": int(rhs.count()),
            "days_with_changed_rounded_value": int(changes.ne(0).sum()),
            "original_total_mm": float(lhs.sum()),
            "corrected_total_mm": float(rhs.sum()),
            "total_change_percent": float((rhs.sum() / lhs.sum() - 1) * 100),
            "days_changed_from_below_to_at_least_1_mm": int(((lhs < 1) & (rhs >= 1)).sum()),
            "days_changed_from_at_least_1_to_below_1_mm": int(((lhs >= 1) & (rhs < 1)).sum()),
            "min_daily_difference_mm": float(changes.min()),
            "max_daily_difference_mm": float(changes.max()),
        }
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="Directory with CDS midnight NetCDF or ZIP files and cds_requests.json")
    parser.add_argument("output", type=Path)
    parser.add_argument("--previous-workbook", type=Path, help="Compare to the exact archived workbook")
    args = parser.parse_args()
    provenance = json.loads((args.raw / "cds_requests.json").read_text(encoding="utf-8"))
    sources = provenance.get("downloaded_files", [])
    if len(sources) != len(provenance["requests"]):
        raise ValueError("The CDS manifest does not record a file for each requested time window.")
    frames = []
    for source in sources:
        path = args.raw / source["file"]
        if sha256(path.read_bytes()).hexdigest() != source["sha256"]:
            raise ValueError(f"The download hash does not match for {path.name}.")
        frames.extend(read_cells(name, payload) for name, payload in nc_payloads(path))

    calendar = pd.date_range(START, END, freq="D", name="Date")
    data = pd.concat(frames).sort_index()
    if not data.index.is_unique:
        raise ValueError("The source files have overlapping validity dates.")
    midnight = data.reindex(calendar + pd.Timedelta(days=1))
    if not np.isfinite(midnight.to_numpy()).all():
        raise ValueError("Some study dates or grid-cell values lack the following day's 00 UTC record.")
    midnight.index = calendar
    # Match the archived workbook's 0.001 mm reporting precision.
    daily = midnight.round(3)
    if (daily < 0).any().any():
        raise ValueError("The acquired daily values include negative totals at workbook precision.")
    extra = {
        **provenance,
        "time_convention_reference": TIME_REFERENCE,
        "daily_time_convention": "00 UTC on the preceding date through 00 UTC on the validity date",
        "validity_date_to_output_date_offset_days": -1,
        "lat_lon_grid_cells": CELLS,
        "daily_units": "mm",
        "first_date": START,
        "last_date": END,
        "n_dates": len(calendar),
        "n_station_days": int(daily.size),
    }
    if args.previous_workbook:
        earlier = pd.read_excel(args.previous_workbook, sheet_name="PCP_ERA5-Land", parse_dates=["Date"])
        earlier = earlier.set_index("Date").reindex(index=calendar, columns=list(CELLS))
        if not np.isfinite(earlier.to_numpy()).all():
            raise ValueError("The archived workbook does not cover the same date and station combinations.")
        extra["previous_input_sha256"] = sha256(args.previous_workbook.read_bytes()).hexdigest()
        extra["daily_difference_statistics"] = summarize(daily, earlier)
        delta = daily - earlier
        report = pd.concat([earlier.add_suffix("_23UTC"), daily.add_suffix("_24h_UTC"),
                            delta.add_suffix("_difference_mm")], axis=1)
    args.output.mkdir(parents=True, exist_ok=True)
    daily.to_csv(args.output / "ERA5-Land_daily_precipitation_UTC_mm.csv", float_format="%.3f")
    (args.output / "ERA5-Land_precipitation_provenance.json").write_text(
        json.dumps(extra, indent=2) + "\n", encoding="utf-8"
    )
    if args.previous_workbook:
        report.to_csv(args.output / "ERA5-Land_precipitation_comparison.csv", float_format="%.3f")
    print(f"Verified {len(calendar)} UTC dates and {daily.size} station-day totals.")


if __name__ == "__main__":
    main()

