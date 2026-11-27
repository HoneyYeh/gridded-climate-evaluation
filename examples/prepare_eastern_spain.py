"""Prepare the eastern Spain evaluation from GHCN-Daily and Open-Meteo archives."""
from argparse import ArgumentParser
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen
import hashlib
import io
import json
from tempfile import NamedTemporaryFile
import time

import pandas as pd
import yaml


STATIONS = {
    "SP000009981": "Tortosa Observatory",
    "SPE00120062": "Cuenca",
    "SPE00120332": "Murcia Alcantarilla",
    "SPE00120557": "Teruel",
}
CONVENTIONS = {"PCP": ("PRCP", "precipitation_sum", "mm"),
               "Tmax": ("TMAX", "temperature_2m_max", "°C"),
               "Tmin": ("TMIN", "temperature_2m_min", "°C")}
PRODUCTS = {"ERA5": "era5", "CERRA": "cerra"}
DATES = pd.date_range("1991-01-01", "2020-12-31", freq="D", name="Date")
GHCN_URL = "https://www.ncei.noaa.gov/data/global-historical-climatology-network-daily/access/"
GRID_URL = "https://archive-api.open-meteo.com/v1/archive"


def retrieve(url, cache, offline=False):
    if cache.exists():
        return cache.read_bytes()
    if offline:
        raise FileNotFoundError(f"Offline source file is missing: {cache}")
    print(f"Downloading {cache.name}", flush=True)
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as response:
                payload = response.read()
            with NamedTemporaryFile(dir=cache.parent, prefix=cache.name, suffix=".part", delete=False) as file:
                file.write(payload)
                path = Path(file.name)
            path.replace(cache)
            return payload
        except HTTPError as error:
            retry_after = error.headers.get("Retry-After", "")
            detail = error.read().decode("utf-8", errors="replace")
            if error.code not in {429, 500, 502, 503, 504} or attempt == 2:
                raise RuntimeError(f"Download failed for {cache.name}. HTTP {error.code}. {detail}") from error
            if retry_after.isdigit() and int(retry_after) > 55:
                raise RuntimeError(f"The data provider requested a {retry_after}-second retry delay for {cache.name}. {detail}") from error
            delay = max(1, int(retry_after)) if retry_after.isdigit() else (30 if error.code == 429 else 5 * (attempt + 1))
            print(f"Provider returned HTTP {error.code}. Retrying in {delay} s.", flush=True)
            time.sleep(delay)


def prepare(root, offline=False):
    root.mkdir(parents=True, exist_ok=True)
    cache = root / "sources"
    cache.mkdir(exist_ok=True)
    catalog = root / "stations.csv"
    metadata = pd.read_csv(catalog).set_index("station_id") if catalog.exists() else None
    stations = metadata["station_name"].to_dict() if metadata is not None else STATIONS
    if metadata is not None and (not metadata.index.is_unique or not metadata["code"].is_unique):
        raise ValueError("Each listed station and station code must be unique.")
    frames = {(var, source): pd.DataFrame(index=DATES) for var in CONVENTIONS for source in ["Obs", *PRODUCTS]}
    station_info, provenance, coverage, annual_coverage, grid_coverage = [], [], [], [], []
    seasons = DATES.month.isin(range(5, 11))
    for number, (station, name) in enumerate(stations.items(), 1):
        station_url = f"{GHCN_URL}{station}.csv"
        columns = ["DATE", "LATITUDE", "LONGITUDE"]
        columns += [col for _, (obs, _, _) in CONVENTIONS.items() for col in (obs, f"{obs}_ATTRIBUTES")]
        observed_file = cache / f"{station}.csv"
        observed_snapshot = retrieve(station_url, observed_file, offline)
        source = pd.read_csv(io.BytesIO(observed_snapshot), usecols=columns, low_memory=False)
        source_lon, source_lat = float(source.LONGITUDE.iloc[0]), float(source.LATITUDE.iloc[0])
        if metadata is None:
            code, lat, lon, authority, coordinate_source = chr(64 + number), source_lat, source_lon, "GHCN-Daily", station_url
        else:
            row = metadata.loc[station]
            code, lat, lon = str(row.code), float(row.latitude), float(row.longitude)
            authority, coordinate_source = row.coordinate_authority, row.coordinate_source
        station_info.append({"id": station, "code": code, "name": name, "lon": lon, "lat": lat})
        source = source.set_index(pd.to_datetime(source.DATE, format="%Y-%m-%d"))
        if not source.index.is_unique:
            raise ValueError(f"The daily observation file contains duplicate dates for {station}.")
        obs = source.reindex(DATES)
        for var, (element, _, _) in CONVENTIONS.items():
            flags = obs[f"{element}_ATTRIBUTES"].fillna("").str.split(",")
            qflag = flags.str[1].fillna("").str.strip()
            values = pd.to_numeric(obs[element], errors="coerce")
            valid = values.notna() & (values != -9999) & (qflag == "")
            frames[var, "Obs"][station] = values.where(valid) / 10
            annual = valid.groupby(valid.index.year).agg(["sum", "size"])
            annual_fractions = annual["sum"] / annual["size"]
            coverage.append({"station_id": station, "code": code, "variable": var, "calendar_days": len(valid),
                             "valid_days": int(valid.sum()), "valid_fraction": valid.mean(),
                             "valid_fraction_May_Oct": valid.loc[seasons].mean(),
                             "years_at_least_95pct": int(annual_fractions.ge(0.95).sum()),
                             "valid_records_with_report_time": int((valid & flags.str[3].fillna("").str.strip().ne("")).sum())})
            annual_coverage.extend({"station_id": station, "code": code, "variable": var, "year": int(year),
                                    "calendar_days": int(count["size"]), "valid_days": int(count["sum"]),
                                    "valid_fraction": annual_fractions.loc[year]} for year, count in annual.iterrows())
            if metadata is not None and valid.mean() < 0.95:
                raise ValueError(f"{code} {var} fails the catalog's 95% whole-period coverage screen.")

        params = {"latitude": lat, "longitude": lon, "start_date": str(DATES[0].date()), "end_date": str(DATES[-1].date()),
                  "daily": ",".join(meteo for _, meteo, _ in CONVENTIONS.values()), "models": ",".join(PRODUCTS.values()),
                  "timezone": "GMT", "elevation": "nan", "cell_selection": "land"}
        grid_url = f"{GRID_URL}?{urlencode(params)}"
        grid_file = cache / f"{station}_grid.json"
        grid_snapshot = retrieve(grid_url, grid_file, offline)
        grid = json.loads(grid_snapshot)
        if "daily" not in grid:
            raise ValueError(f"The grid archive returned an error for {station}: {grid.get('reason', grid)}")
        values = pd.DataFrame(grid["daily"]).set_index("time")
        values.index = pd.to_datetime(values.index, format="%Y-%m-%d")
        if not values.index.equals(DATES) or grid.get("utc_offset_seconds") != 0:
            raise ValueError(f"The expected complete GMT date axis is missing for {station}.")
        for var, (_, meteo, unit) in CONVENTIONS.items():
            for product, mode in PRODUCTS.items():
                key = f"{meteo}_{mode}"
                if grid["daily_units"][key] != unit:
                    raise ValueError(f"Unexpected units for {key} at {station}.")
                series = pd.to_numeric(values[key], errors="coerce")
                if not series.notna().any():
                    raise ValueError(f"No {product} data for {station} and {var}.")
                frames[var, product][station] = series.reindex(DATES)
                grid_coverage.append({"station_id": station, "code": code, "variable": var, "source": product,
                                      "calendar_days": len(series), "valid_days": int(series.count()),
                                      "valid_fraction": series.notna().mean()})
        provenance.append({"station": station, "code": code, "observation_url": station_url,
                           "observation_snapshot": f"sources/{observed_file.name}",
                           "observation_sha256": hashlib.sha256(observed_snapshot).hexdigest(),
                           "archived_latitude": source_lat, "archived_longitude": source_lon,
                           "coordinate_authority": authority, "coordinate_source": coordinate_source,
                           "requested_latitude": lat, "requested_longitude": lon, "grid_request": grid_url,
                           "grid_snapshot": f"sources/{grid_file.name}", "grid_sha256": hashlib.sha256(grid_snapshot).hexdigest(),
                           "response_latitude": grid["latitude"], "response_longitude": grid["longitude"]})

    with pd.ExcelWriter(root / "input.xlsx", engine="xlsxwriter") as writer:
        for (var, name), frame in frames.items():
            frame.to_excel(writer, sheet_name=f"{var}_{name}")
    vars_ = {var: {"obs_sheet": f"{var}_Obs", "datasets": {p: f"{var}_{p}" for p in PRODUCTS}} for var in CONVENTIONS}
    cfg = {"project": "Eastern Spain regional demonstration", "input_workbook": "input.xlsx", "output_dir": "outputs",
           "stations": station_info, "variables": vars_, "periods": {var: ["1991-01-01", "2020-12-31"] for var in CONVENTIONS},
           "step1_validation": {"bootstrap_reps": 1000},
           "step2_etccdi": {"station_series": "mean", "support": "common", "min_annual_fraction": 0.95},
           "missing_experiment": {"enabled": True, "fractions": [0.05, 0.15], "patterns": ["random", "blocks", "dry_days"],
                                  "repetitions": 3, "block_days": 30, "seed": 71},
           "figures": {"dpi": 300, "station_layout": "wide", "omit_uninformative_panels": True}}
    if metadata is not None:
        cfg["project"] = "Eastern and southeastern Spain eight-station study"
        del cfg["missing_experiment"]
    (root / "config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
    (root / "source_requests.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    pd.DataFrame(coverage).to_csv(root / "station_coverage.csv", index=False, float_format="%.8f")
    pd.DataFrame(annual_coverage).to_csv(root / "station_year_coverage.csv", index=False, float_format="%.8f")
    pd.DataFrame(grid_coverage).to_csv(root / "grid_coverage.csv", index=False, float_format="%.8f")
    print(f"Prepared {root / 'config.yaml'}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--offline", action="store_true", help="Use the supplied source snapshots")
    args = parser.parse_args()
    prepare(args.directory.resolve(), args.offline)
