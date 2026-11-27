"""Retrieve ERA5-Land 00 UTC total precipitation around the Lebanon case-study cells."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
import time
from zipfile import is_zipfile

DATASET = "reanalysis-era5-land"
BBOX = [34.5, 35.5, 33.8, 35.9]
SOURCE = "https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land"
BASE = {
    "variable": ["total_precipitation"],
    "time": ["00:00"],
    "area": BBOX,
    "data_format": "netcdf",
    "download_format": "unarchived",
}
REQUESTS = {
    f"era5land_tp_00utc_{first}_{first + 1}": {
        **BASE,
        "year": [str(first), str(first + 1)],
        "month": [f"{month:02d}" for month in range(1, 13)],
        "day": [f"{day:02d}" for day in range(1, 32)],
    }
    for first in range(1997, 2021, 2)
}
REQUESTS["era5land_tp_00utc_2021_01_01"] = {
    **BASE,
    "year": ["2021"],
    "month": ["01"],
    "day": ["01"],
}


def is_netcdf(path):
    with path.open("rb") as f:
        magic = f.read(8)
    return magic.startswith(b"CDF") or magic == b"\x89HDF\r\n\x1a\n"


def retrieve(name, request, directory):
    import cdsapi

    tmp = directory / (name + ".partial")
    for suffix, check in ((".nc", is_netcdf), (".zip", is_zipfile)):
        saved = directory / (name + suffix)
        if saved.is_file() and check(saved):
            print(f"Using verified local file {saved.name}.", flush=True)
            return saved
    print(f"Submitting {name} to CDS.", flush=True)
    t0 = time.monotonic()
    try:
        client = cdsapi.Client(url="https://cds.climate.copernicus.eu/api", quiet=True, timeout=80,
                               retry_max=2, sleep_max=15, delete=False)
        result = client.retrieve(DATASET, request)
        result.download(str(tmp))
    except Exception as exc:
        # CDS may include signed file URLs in exception messages. Log only safe status details.
        response = getattr(exc, "response", None)
        status = getattr(response, "status_code", None)
        description = str(exc).lower()
        flags = [phrase for phrase in ("licence", "license", "unauthorised", "unauthorized", "forbidden",
                                      "invalid", "credential", "too large", "not accepted", "no data")
                 if phrase in description]
        hint = ", ".join(flags) or "see CDS request history"
        raise RuntimeError(f"{name}: {type(exc).__name__}, HTTP {status}, {hint}") from None
    if is_netcdf(tmp):
        suffix = ".nc"
    elif is_zipfile(tmp):
        suffix = ".zip"
    else:
        raise RuntimeError(f"{name}: response did not contain NetCDF or a ZIP archive.")
    final = directory / (name + suffix)
    tmp.replace(final)
    print(f"Saved {final.name} ({final.stat().st_size:,} bytes, {time.monotonic()-t0:.0f} s).", flush=True)
    return final


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    manifest_path = args.directory / "cds_requests.json"
    manifest = {
        "dataset": DATASET,
        "source": SOURCE,
        "doi": "10.24381/cds.e2161bac",
        "requests": REQUESTS,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    with ThreadPoolExecutor(max_workers=3) as pool:
        pending = [pool.submit(retrieve, name, request, args.directory) for name, request in REQUESTS.items()]
        files = []
        failed = False
        for future in pending:
            try:
                saved = future.result()
                files.append({"file": saved.name, "sha256": sha256(saved.read_bytes()).hexdigest()})
            except RuntimeError as error:
                failed = True
                print(error, file=sys.stderr, flush=True)
    manifest["downloaded_files"] = files
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())

