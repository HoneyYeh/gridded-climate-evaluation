"""Annual climate indices using the workflow's documented CDT conventions."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from pyproj import CRS, Transformer
from shapely.geometry import MultiPoint, Point, shape
from shapely.ops import transform, unary_union, voronoi_diagram

from .io import Study, check_extreme_options, date_range, write_table


PCP_INDICES = {
    "PRCPTOT": ("mm", "Annual sum of all precipitation"), "R10mm": ("days", "Days with at least 10 mm"),
    "R20mm": ("days", "Days with at least 20 mm"), "R25mm": ("days", "Days with at least 25 mm"),
    "Rx1day": ("mm", "Maximum daily precipitation"), "SDII": ("mm/day", "Mean wet-day precipitation"),
    "CDD": ("days", "Longest dry spell"), "CWD": ("days", "Longest wet spell"),
    "R95pTOT": ("mm", "Precipitation on days at or above the wet-day 95th percentile"),
    "R99pTOT": ("mm", "Precipitation on days at or above the wet-day 99th percentile"),
}
TX_INDICES = {
    "SU": ("days", "Days with Tmax above 25 °C"), "ID": ("days", "Days with Tmax below 0 °C"),
    "TXx": ("°C", "Maximum Tmax"), "TXn": ("°C", "Minimum Tmax"),
    "TX10p": ("%", "Cool days"), "TX90p": ("%", "Warm days"), "WSDI": ("days", "Warm spell duration"),
}
TN_INDICES = {
    "FD": ("days", "Days with Tmin below 0 °C"), "TR": ("days", "Days with Tmin above 20 °C"),
    "TNn": ("°C", "Minimum Tmin"), "TNx": ("°C", "Maximum Tmin"),
    "TN10p": ("%", "Cool nights"), "TN90p": ("%", "Warm nights"), "CSDI": ("days", "Cold spell duration"),
}
DTR_INDEX = {"DTR": ("°C", "Mean station-matched daily difference Tmax minus Tmin")}
ALL_INDICES = {**PCP_INDICES, **TX_INDICES, **TN_INDICES, **DTR_INDEX}
INDEX_GROUPS = {"PCP": PCP_INDICES, "Tmax": TX_INDICES, "Tmin": TN_INDICES, "DTR": DTR_INDEX}


def _years(dates: pd.DatetimeIndex):
    for year in dates.year.unique():
        positions = np.flatnonzero(dates.year == year)
        calendar_days = 366 if pd.Timestamp(year, 1, 1).is_leap_year else 365
        yield int(year), positions, calendar_days


def _runs(flags: np.ndarray) -> np.ndarray:
    edges = np.diff(np.r_[False, flags, False].astype(np.int8))
    return np.flatnonzero(edges == -1) - np.flatnonzero(edges == 1)


def _aggregate(col, method, threshold, comparator):
    finite = np.isfinite(col)
    if comparator is not None:
        flags = comparator(col, threshold) & finite
        if method == "count":
            return flags.sum()
        lengths = _runs(flags)
        if method == "max_run":
            return lengths.max(initial=0)
        long_runs = lengths[lengths >= 6]
        return long_runs.sum() if method == "spell_days" else len(long_runs)
    values = col[finite]
    if len(values) == 0:
        return np.nan
    return getattr(values, method)()


def _annual(df, method, minimum, threshold=None, comparator=None, rate=False):
    matrix = df.to_numpy(dtype=float)
    rows, years = [], []
    for year, positions, calendar_days in _years(df.index):
        values = matrix[positions, :]
        eligible = np.isfinite(values).sum(axis=0) >= minimum * calendar_days
        result = np.full(matrix.shape[1], np.nan)
        for column in np.flatnonzero(eligible):
            result[column] = _aggregate(values[:, column], method, threshold, comparator)
        rows.append(result * 100 / calendar_days if rate else result)
        years.append(year)
    return pd.DataFrame(rows, columns=df.columns, index=pd.Index(years, name="year"))


def _calendar_day(dates: pd.DatetimeIndex):
    day = dates.dayofyear.to_numpy(copy=True)
    leap = dates.is_leap_year
    day[leap & (day > 60)] -= 1
    day[leap & (dates.month == 2) & (dates.day == 29)] = 59
    return day


def _temperature_thresholds(df, base_period, window, min_year):
    day = _calendar_day(df.index)
    matrix = df.to_numpy(dtype=float)
    base = np.ones(len(day), dtype=bool)
    if base_period is not None:
        base = (df.index >= base_period[0]) & (df.index <= base_period[1])
    low = np.full((366, matrix.shape[1]), np.nan)
    high = low.copy()
    width = 2 * window + 1
    for date in np.unique(day):
        centers = np.flatnonzero(day == date)
        positions = (centers[:, None] + np.arange(-window, window + 1)).ravel()
        positions = positions[(positions >= 0) & (positions < len(day))]
        values = matrix[positions[base[positions]], :]
        for column in range(matrix.shape[1]):
            available = values[np.isfinite(values[:, column]), column]
            if len(available) >= min_year * width:
                low[date, column], high[date, column] = np.quantile(available, [0.1, 0.9], method="median_unbiased")
    return (pd.DataFrame(low[day] - 1e-5, index=df.index, columns=df.columns),
            pd.DataFrame(high[day] + 1e-5, index=df.index, columns=df.columns))


def pcp_indices(df, min_year=15, minimum=0.95, base_period=None):
    result = {"PRCPTOT": _annual(df, "sum", minimum), "Rx1day": _annual(df, "max", minimum)}
    result["SDII"] = _annual(df.where(df >= 1), "mean", 0.01).where(result["PRCPTOT"].notna())
    for threshold in (10, 20, 25):
        result[f"R{threshold}mm"] = _annual(df, "count", minimum, threshold, np.greater_equal)
    result["CDD"] = _annual(df, "max_run", minimum, 1, np.less)
    result["CWD"] = _annual(df, "max_run", minimum, 1, np.greater_equal)
    reference = df if base_period is None else df.loc[base_period[0]:base_period[1]]
    for name, percentile in (("R95pTOT", 0.95), ("R99pTOT", 0.99)):
        transformed = df.copy()
        for column in df:
            aref = reference[column].dropna().to_numpy()
            wet = aref[aref >= 1]
            if len(aref) < 365 * min_year or len(wet) == 0:
                transformed[column] = np.nan
            else:
                threshold = np.quantile(wet, percentile, method="median_unbiased")
                transformed[column] = df[column].mask(df[column] < threshold, 0)
        result[name] = _annual(transformed, "sum", minimum)
    return result


def _temperature_indices(df, var, min_year, window, spells, minimum, base_period):
    hot = var == "Tmax"
    prefix = "TX" if hot else "TN"
    result = {f"{prefix}x": _annual(df, "max", minimum), f"{prefix}n": _annual(df, "min", minimum)}
    result["SU" if hot else "TR"] = _annual(df, "count", minimum, (25 if hot else 20), np.greater)
    result["ID" if hot else "FD"] = _annual(df, "count", minimum, 0, np.less)
    low, high = _temperature_thresholds(df, base_period, window, min_year)
    result[f"{prefix}10p"] = _annual(df - low, "count", minimum, 0, np.less, rate=True)
    result[f"{prefix}90p"] = _annual(df - high, "count", minimum, 0, np.greater, rate=True)
    spell_op = "spell_days" if spells == "days" else "spell_count"
    result["WSDI" if hot else "CSDI"] = _annual(df - (high if hot else low), spell_op, minimum, 0, np.greater if hot else np.less)
    return result


def temp_indices(tx, tn, min_year=15, win=2, spells="days"):
    return {**_temperature_indices(tx, "Tmax", min_year, win, spells, 0.95, None),
            **_temperature_indices(tn, "Tmin", min_year, win, spells, 0.95, None),
            "DTR": _annual(tx - tn, "mean", 0.95)}


def _load_boundary(study, options):
    position = study.root / options["region_boundary"]
    geojson = json.loads(position.read_text(encoding="utf-8-sig"))
    if geojson["type"] == "FeatureCollection":
        pieces = [shape(feature["geometry"]) for feature in geojson["features"]]
        boundary = unary_union(pieces)
    else:
        boundary = shape(geojson["geometry"] if geojson["type"] == "Feature" else geojson)
    if boundary.is_empty or not boundary.is_valid or boundary.geom_type not in {"Polygon", "MultiPolygon"}:
        raise ValueError(f"{position.name}: provide a valid polygon or multipolygon in WGS84 longitude/latitude.")
    return boundary


def _project(boundary, coords):
    center = boundary.representative_point()
    projection = CRS.from_proj4(f"+proj=laea +lat_0={center.y} +lon_0={center.x} +datum=WGS84 +units=m")
    convert = Transformer.from_crs("EPSG:4326", projection, always_xy=True).transform
    projected = transform(convert, boundary)
    if not projected.is_valid or not np.isfinite(projected.area) or projected.area <= 0:
        raise ValueError("The region boundary could not be projected to a valid regional equal-area polygon.")
    return projected, {station: convert(*location) for station, location in coords.items()}


def thiessen_weights(coords: dict, boundary) -> dict:
    names = list(coords)
    if len(names) == 1:
        return {names[0]: 1.0}
    if len(set(coords.values())) != len(names):
        raise ValueError("Thiessen aggregation requires distinct mapped coordinates for the contributing stations.")
    points = {name: Point(*coords[name]) for name in names}
    areas = {}
    for cell in voronoi_diagram(MultiPoint(list(points.values())), envelope=boundary.envelope).geoms:
        owner = next(name for name, point in points.items() if cell.covers(point))
        areas[owner] = cell.intersection(boundary).area
    total = sum(areas.values())
    if total <= 0:
        raise ValueError("Station Thiessen cells have no overlap with the region boundary.")
    return {name: areas[name] / total for name in names}


def _combine(df, method, minimum, coords, boundary, order, cache):
    present = df.notna()
    counts = present.sum(axis=1)
    combinations = pd.Series([tuple(df.columns[row]) for row in present.to_numpy()], index=df.index, dtype=object)
    result = pd.Series(np.nan, index=df.index)
    details = []
    if method in {"mean", "median"}:
        result = getattr(df, method)(axis=1).where(counts >= minimum)
    elif method == "first":
        order = list(dict.fromkeys([name for name in order if name in df.columns] + list(df.columns)))
        if order:
            result = df[order].bfill(axis=1).iloc[:, 0].where(counts >= minimum)
            combinations = pd.Series([(name,) if valid else () for name, valid in zip(df[order].notna().idxmax(axis=1), result.notna())], index=df.index)
            counts = result.notna().astype(int)
    else:
        for key, idx in combinations.groupby(combinations, sort=False).groups.items():
            if len(key) < minimum:
                continue
            if key not in cache:
                cache[key] = thiessen_weights({name: coords[name] for name in key}, boundary)
            weights = pd.Series(cache[key])
            result.loc[idx] = df.loc[idx, list(key)].dot(weights)
            details.append({"stations": " | ".join(key), "days": len(idx), **weights.to_dict()})
    used = pd.Series([" | ".join(key) if use else "" for key, use in zip(combinations, result.notna())], index=df.index)
    return result, counts, used, details


def _daily_groups(study):
    groups = {var: sources for var, sources in study.data.items()}
    if {"Tmax", "Tmin"}.issubset(groups):
        tx, tn = groups["Tmax"], groups["Tmin"]
        stations = tx["Obs"].columns.intersection(tn["Obs"].columns, sort=False)
        dates = tx["Obs"].index.intersection(tn["Obs"].index)
        if len(stations) and len(dates):
            groups["DTR"] = {src: tx[src].loc[dates, stations] - tn[src].loc[dates, stations] for src in tx if src in tn}
    return groups


def _indices(var, daily, options, base):
    minimum = options["min_annual_fraction"]
    if var == "PCP":
        return pcp_indices(daily, options["min_year"], minimum, base)
    if var == "DTR":
        return {"DTR": _annual(daily, "mean", minimum)}
    return _temperature_indices(daily, var, options["min_year"], options["window"], options["spell_indices"], minimum, base)


def _comparisons(long: pd.DataFrame, group: str, products: list[str]):
    rows = []
    for (index, station), records in long.groupby(["index", "station"], sort=False):
        annual = records.pivot(index="year", columns="source", values="value")
        for source in products:
            pair = annual[["Obs", source]].dropna()
            diff = pair[source] - pair["Obs"]
            corr = pair["Obs"].corr(pair[source]) if len(pair) >= 3 and pair.nunique().min() > 1 else np.nan
            rows.append({"variable": group, "index": index, "station": station, "dataset": source,
                         "unit": ALL_INDICES[index][0], "n_years": len(pair),
                         "years": ", ".join(map(str, pair.index)), "obs_mean": pair["Obs"].mean(),
                         "dataset_mean": pair[source].mean(), "bias": diff.mean(), "MAE": diff.abs().mean(), "corr": corr})
    columns = ["variable", "index", "station", "dataset", "unit", "n_years", "years", "obs_mean", "dataset_mean", "bias", "MAE", "corr"]
    return pd.DataFrame(rows, columns=columns)


def evaluate(study: Study, options: dict):
    check_extreme_options(options, len(study.cfg["stations"]))
    method = options["station_series"]
    coords = {s: (row.lon, row.lat) for s, row in study.stations.iterrows()}
    boundary = None
    if method == "thiessen":
        boundary, coords = _project(_load_boundary(study, options), coords)
    weight_cache = {}
    values, compared, support_rows, coverage, weights = [], [], [], [], []
    for var, sources in _daily_groups(study).items():
        cfg_order = options["obs_station_order"].get("Tmax" if var == "DTR" else var, [])
        base = options["base_period"].get(var)
        if base is not None:
            base = date_range(base, f"base_period.{var}")
        if options["support"] == "common":
            common = np.logical_and.reduce([df.notna().to_numpy() for df in sources.values()])
            sources = {src: df.where(common) for src, df in sources.items()}
        regional = []
        for source, daily in sources.items():
            combined, count, used, combinations = _combine(daily, method, options["min_stations"], coords, boundary, cfg_order, weight_cache)
            calc = daily.assign(combined=combined)
            if source == "Obs":
                weights.extend({"variable": var, **row} for row in combinations)
                support_rows.append(pd.DataFrame({"date": calc.index, "variable": var, "n_stations": count.to_numpy(),
                                                   "stations_used": used.to_numpy(), "value": combined.to_numpy()}))
            for year, positions, expected in _years(calc.index):
                samples = calc.iloc[positions].count()
                coverage.extend({"variable": var, "station": st, "source": source, "year": year,
                                 "valid_days": n, "calendar_days": expected, "coverage": n / expected}
                                for st, n in samples.items())
            for index, results in _indices(var, calc, options, base).items():
                table = results.rename_axis(columns="station").melt(ignore_index=False, value_name="value").reset_index()
                regional.append(table.assign(variable=var, index=index, source=source))
        data = pd.concat(regional, ignore_index=True)
        values.append(data)
        compared.append(_comparisons(data, var, [src for src in sources if src != "Obs"]))
    long = pd.concat(values, ignore_index=True)
    wide = long.loc[long.station == "combined"].pivot(index=["index", "year"], columns="source", values="value")
    obs_years = wide[wide["Obs"].notna()]
    return {"values": long, "obs_years": obs_years, "skill": pd.concat(compared, ignore_index=True),
            "coverage": pd.DataFrame(coverage), "obs_daily": pd.concat(support_rows, ignore_index=True), "weights": pd.DataFrame(weights)}


def run(study: Study) -> dict:
    result = evaluate(study, study.cfg["step2_etccdi"])
    for key, name in {"values": "etccdi_annual_values", "coverage": "etccdi_annual_coverage", "skill": "etccdi_comparison",
                      "obs_daily": "etccdi_obs_merged_daily", "weights": "etccdi_thiessen_weights"}.items():
        if len(result[key]):
            write_table(result[key], study, name, index=False)
    write_table(result["obs_years"], study, "etccdi_annual_obs_years")
    return result
