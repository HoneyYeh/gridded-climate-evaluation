"""Configuration and standard daily Excel inputs."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


VARIABLES = {"PCP": "mm", "Tmax": "°C", "Tmin": "°C"}
STATION_METHODS = {"thiessen", "mean", "median", "first"}


@dataclass
class Study:
    cfg: dict
    root: Path
    data: dict
    raw: dict

    @property
    def out(self) -> Path:
        return self.root / self.cfg["output_dir"]

    @property
    def stations(self) -> pd.DataFrame:
        return pd.DataFrame(self.cfg["stations"]).set_index("id")

    def period(self, var: str) -> tuple[pd.Timestamp, pd.Timestamp]:
        return date_range(self.cfg["periods"][var], f"periods.{var}")

    def datasets(self, var: str) -> list[str]:
        return list(self.cfg["variables"][var]["datasets"])

    def var_stations(self, var: str) -> list[str]:
        return list(self.data[var]["Obs"].columns)

    def code(self, station: str) -> str:
        return self.stations.loc[station, "code"]


def _daily_date(value) -> pd.Timestamp:
    if isinstance(value, (int, float, np.number)) and not isinstance(value, bool):
        if not np.isfinite(value) or value != int(value):
            raise ValueError("expected an Excel date or YYYY-MM-DD")
        value = str(int(value))
    if isinstance(value, str):
        value = value.strip()
        if len(value) == 8 and value.isascii() and value.isdigit():
            value = f"{value[:4]}-{value[4:6]}-{value[6:]}"
        if len(value) != 10 or value[4] != "-" or value[7] != "-":
            raise ValueError("expected an Excel date or YYYY-MM-DD")
    if value is None or isinstance(value, bool):
        raise ValueError("expected an Excel date or YYYY-MM-DD")
    timestamp = pd.Timestamp(value)
    if pd.isna(timestamp) or timestamp.tzinfo is not None or timestamp != timestamp.normalize():
        raise ValueError("expected a calendar date without a time or timezone")
    return timestamp


def date_range(values, label: str) -> tuple[pd.Timestamp, pd.Timestamp]:
    if not isinstance(values, (list, tuple)) or len(values) != 2:
        raise ValueError(f"{label} requires a start and an end date")
    start, end = map(_daily_date, values)
    if start > end:
        raise ValueError(f"{label} ends before it starts")
    return start, end


def _check_config(cfg: dict) -> None:
    if not isinstance(cfg, dict):
        raise ValueError("The configuration must be a YAML mapping.")
    for required in ("input_workbook", "stations", "variables", "periods"):
        if required not in cfg:
            raise ValueError(f"The configuration requires {required}.")
    cfg.setdefault("project", "Regional gridded climate evaluation")
    cfg.setdefault("output_dir", "outputs")
    if not isinstance(cfg["input_workbook"], str) or not isinstance(cfg["output_dir"], str):
        raise ValueError("input_workbook and output_dir must be paths.")
    if not cfg["stations"] or not cfg["variables"]:
        raise ValueError("Register at least one station and one variable.")
    for station in cfg["stations"]:
        station["id"] = str(station["id"]).strip()
        if not station["id"] or station["id"].casefold() in {"date", "combined", "obs"}:
            raise ValueError(f"Invalid station ID {station['id']!r}.")
        station.setdefault("code", station["id"])
        station.setdefault("name", station["id"])
        station["lon"], station["lat"] = float(station["lon"]), float(station["lat"])
        if not (-180 <= station["lon"] <= 180 and -90 <= station["lat"] <= 90):
            raise ValueError(f"Coordinates for {station['id']} must be longitude and latitude in degrees.")
    ids = [station["id"] for station in cfg["stations"]]
    if len(ids) != len(set(ids)):
        raise ValueError("Station IDs must be unique.")

    qc = cfg.setdefault("step0_qc", {})
    qc.setdefault("missing_codes", [-99, -999, -9999])
    qc.setdefault("wet_day_mm", 1.0)
    qc.setdefault("plausibility_ranges", {})
    qc.setdefault("inland_stations", [])
    qc.setdefault("tmin_inland_dtr_min", 5.0)
    qc.setdefault("warn_coverage_below", 0.30)

    validation = cfg.setdefault("step1_validation", {})
    validation.setdefault("hss_threshold", {"PCP": 1.0, "Tmax": 20.0, "Tmin": 20.0})
    validation.setdefault("selection_metrics", ["CORR", "MAE", "ABS_BIAS"])
    validation.setdefault("monthly_min_fractions", {"PCP": [1.0, 0.90], "Tmax": [0.90], "Tmin": [0.90]})
    validation.setdefault("min_pairs", 3)
    validation.setdefault("monthly_min_pairs", 12)
    validation.setdefault("bootstrap_reps", 500)
    validation.setdefault("bootstrap_min_years", 8)
    validation.setdefault("bootstrap_seed", 42)

    extremes = cfg.setdefault("step2_etccdi", {})
    extremes.setdefault("station_series", "mean")
    extremes.setdefault("support", "common")
    extremes.setdefault("min_annual_fraction", 0.95)
    extremes.setdefault("min_stations", 1)
    extremes.setdefault("min_year", 15)
    extremes.setdefault("window", 2)
    extremes.setdefault("spell_indices", "days")
    extremes.setdefault("base_period", {})
    extremes.setdefault("obs_station_order", {})
    if extremes["spell_indices"] not in {"days", "spells"}:
        raise ValueError("step2_etccdi.spell_indices must be days or spells.")

    trends = cfg.setdefault("step3_trends", {})
    trends.setdefault("trend_period", {})
    trends.setdefault("ipta_halves", {})
    trends.setdefault("monthly_min_fraction", {"PCP": 1.0, "Tmax": 0.90, "Tmin": 0.90})
    trends.setdefault("min_trend_years", 8)
    trends.setdefault("ipta_min_paired_months", 24)
    trends.setdefault("ipta_min_years_per_month", 2)
    figures = cfg.setdefault("figures", {})
    figures.setdefault("enabled", True)
    figures.setdefault("dpi", 300)
    figures.setdefault("font_family", ["Arial", "Liberation Sans", "DejaVu Sans"])
    figures.setdefault("font_size", 8)
    figures.setdefault("width_mm", {"single": 84, "double": 174})
    for group, names in ((extremes, {"min_year": 1, "window": 0}),
                         (trends, {"min_trend_years": 2, "ipta_min_paired_months": 2, "ipta_min_years_per_month": 1})):
        for name, floor in names.items():
            value = group[name]
            if not isinstance(value, int) or isinstance(value, bool) or value < floor:
                raise ValueError(f"{name} must be an integer of at least {floor}.")

    sheet_names = []
    for var, spec in cfg["variables"].items():
        if var not in VARIABLES:
            raise ValueError(f"Unsupported variable {var!r}. Use PCP, Tmax or Tmin.")
        spec.setdefault("units", VARIABLES[var])
        if spec["units"] != VARIABLES[var]:
            raise ValueError(f"{var} input must use {VARIABLES[var]}.")
        if not isinstance(spec.get("datasets"), dict) or not spec["datasets"]:
            raise ValueError(f"Map at least one gridded product to a worksheet for {var}.")
        if any(not isinstance(name, str) or not name.strip() or name.casefold() == "obs" for name in spec["datasets"]):
            raise ValueError(f"Invalid product name for {var}. Obs is reserved for observations.")
        sheet_names.extend([spec["obs_sheet"], *spec["datasets"].values()])
        start, end = date_range(cfg["periods"][var], f"periods.{var}")
        start_trend, end_trend = date_range(trends["trend_period"].setdefault(var, cfg["periods"][var]), f"trend_period.{var}")
        if start_trend < start or end_trend > end:
            raise ValueError(f"Trend period for {var} must be within the study period.")
        midpoint = (end_trend.year - start_trend.year + 1) // 2
        automatically = None
        if midpoint:
            year = start_trend.year
            automatically = {"first": [year, year + midpoint - 1], "second": [year + midpoint, year + 2 * midpoint - 1]}
        windows = trends["ipta_halves"].setdefault(var, automatically)
        if windows is not None:
            a, b = windows["first"]
            c, d = windows["second"]
            if not start_trend.year <= a <= b < c <= d <= end_trend.year:
                raise ValueError(f"IPTA windows for {var} must be ordered, non-overlapping and within the trend period.")
        if var in extremes["base_period"]:
            base0, base1 = date_range(extremes["base_period"][var], f"base_period.{var}")
            if base0 < start or base1 > end:
                raise ValueError(f"The percentile reference period for {var} must be within the study period.")
        for fraction in validation["monthly_min_fractions"].get(var, []):
            _check_fraction(fraction, f"monthly_min_fractions.{var}")
        _check_fraction(trends["monthly_min_fraction"].get(var, 1.0), f"monthly_min_fraction.{var}")

    if any(not isinstance(sheet, str) or not sheet for sheet in sheet_names) or len(set(sheet_names)) != len(sheet_names):
        raise ValueError("Each observation or product series must map to its own worksheet.")

    check_extreme_options(extremes, len(ids))


def _check_fraction(value, label: str) -> None:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not 0 < value <= 1:
        raise ValueError(f"{label} must be a fraction greater than zero and at most 1.")


def check_extreme_options(options: dict, n_stations: int) -> None:
    if options["station_series"] not in STATION_METHODS:
        raise ValueError("station_series must be thiessen, mean, median or first.")
    if options["station_series"] == "thiessen" and not options.get("region_boundary"):
        raise ValueError("Thiessen aggregation requires the path to a WGS84 GeoJSON region_boundary.")
    if options["support"] not in {"common", "independent"}:
        raise ValueError("Station support must be common or independent.")
    _check_fraction(options["min_annual_fraction"], "min_annual_fraction")
    n = options["min_stations"]
    if not isinstance(n, int) or isinstance(n, bool) or not 1 <= n <= n_stations:
        raise ValueError("min_stations must be a positive integer no larger than the station list.")


def _read_sheet(reader: pd.ExcelFile, sheet: str, station_ids: list[str]) -> pd.DataFrame:
    if sheet not in reader.sheet_names:
        raise ValueError(f"Input workbook has no worksheet named {sheet!r}.")
    cells = reader.parse(sheet, header=None, dtype=object, keep_default_na=False)
    if cells.empty or len(cells.columns) < 2:
        raise ValueError(f"{sheet}: add a Date column and at least one station column.")
    header = [str(v).strip() for v in cells.iloc[0]]
    if header[0].casefold() != "date" or len(set(header)) != len(header) or not all(header):
        raise ValueError(f"{sheet}: the first header must be Date, followed by unique nonempty station IDs.")
    unknown = set(header[1:]) - set(station_ids)
    if unknown:
        raise ValueError(f"{sheet}: unregistered station IDs: {', '.join(sorted(unknown))}.")
    values = cells.iloc[1:].copy()
    values.columns = header
    values = values.loc[values.ne("").any(axis=1)]
    dates = []
    for row, value in values.iloc[:, 0].items():
        try:
            dates.append(_daily_date(value))
        except (ValueError, TypeError, OverflowError) as error:
            raise ValueError(f"{sheet}, Excel row {row + 1}: invalid daily date {value!r}.") from error
    data = values.iloc[:, 1:].replace({"": np.nan, "NA": np.nan, "NaN": np.nan})
    numbers = data.apply(pd.to_numeric, errors="coerce")
    invalid = (data.notna() & numbers.isna()) | np.isinf(numbers)
    if invalid.to_numpy().any():
        row, col = np.argwhere(invalid.to_numpy())[0]
        raise ValueError(f"{sheet}, Excel row {data.index[row] + 1}, station {data.columns[col]}: expected a number or an empty cell.")
    numbers.index = pd.DatetimeIndex(dates, name="Date")
    if numbers.index.has_duplicates:
        date = numbers.index[numbers.index.duplicated()][0]
        raise ValueError(f"{sheet}: duplicate date {date.date()}.")
    return numbers


def load(config_path: str | Path) -> Study:
    config_path = Path(config_path).resolve()
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8-sig"))
    _check_config(cfg)
    root = config_path.parent
    station_ids = [s["id"] for s in cfg["stations"]]
    missing_codes = cfg["step0_qc"]["missing_codes"]
    data, raw = {}, {}
    with pd.ExcelFile(root / cfg["input_workbook"], engine="openpyxl") as reader:
        for var, spec in cfg["variables"].items():
            raw[var] = {name: _read_sheet(reader, sheet, station_ids) for name, sheet in {"Obs": spec["obs_sheet"], **spec["datasets"]}.items()}
            station_columns = [station for station in station_ids if station in raw[var]["Obs"].columns]
            dates = pd.date_range(*date_range(cfg["periods"][var], f"periods.{var}"), freq="D", name="Date")
            data[var] = {name: df.mask(df.isin(missing_codes)).reindex(index=dates, columns=station_columns) for name, df in raw[var].items()}
    return Study(cfg, root, data, raw)


def write_table(df: pd.DataFrame, study: Study, name: str, index: bool = True, *, float_format: str = "%.8g") -> Path:
    path = study.out / "tables" / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=index, encoding="utf-8-sig", float_format=float_format)
    return path
