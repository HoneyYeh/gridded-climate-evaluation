"""Matched daily and monthly evaluation with paired calendar-year bootstrap."""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

from .io import Study, write_table


DIRECTION = {"CORR": "max", "BR2": "max", "BIAS": "one", "PBIAS": "abs", "ME": "abs",
             "ABS_BIAS": "min", "MAE": "min", "RMSE": "min", "NSE": "max", "HSS": "max"}


def common_daily(sources: dict, station: str) -> pd.DataFrame:
    frame = pd.DataFrame({name: df[station] for name, df in sources.items()})
    return frame.where(frame.notna().all(axis=1), axis=0)


def monthly_values(daily: pd.DataFrame, var: str, minimum: float) -> pd.DataFrame:
    groups = daily.resample("MS")
    count = groups.count()
    value = groups.sum(min_count=1) if var == "PCP" else groups.mean()
    return value.where(count.div(count.index.days_in_month, axis=0) >= minimum)


def _contributions(sim, obs, threshold):
    error = sim - obs
    sim_event, obs_event = sim >= threshold, obs >= threshold
    return np.column_stack((np.ones(len(obs)), obs, sim, obs ** 2, sim ** 2, obs * sim,
                            np.abs(error), error ** 2, sim_event & obs_event, sim_event & ~obs_event,
                            ~sim_event & obs_event, ~sim_event & ~obs_event))


def _ratio(numerator, denominator):
    with np.errstate(invalid="ignore", divide="ignore"):
        value = np.divide(numerator, denominator)
    return np.where(np.isfinite(value), value, np.nan)


def _score_totals(totals, var, min_pairs, daily):
    n, obs, sim, obs2, sim2, cross, absolute, sq_error, hit, false, miss, correct = np.moveaxis(totals, -1, 0)
    ovar = np.maximum(obs2 - _ratio(obs ** 2, n), 0)
    svar = np.maximum(sim2 - _ratio(sim ** 2, n), 0)
    corr = np.clip(_ratio(cross - _ratio(obs * sim, n), np.sqrt(ovar * svar)), -1, 1)
    slope = np.abs(_ratio(cross, obs2))
    pbias = _ratio(100 * (sim - obs), obs)
    me = _ratio(sim - obs, n)
    hss = _ratio(2 * (hit * correct - false * miss), (hit + miss) * (miss + correct) + (hit + false) * (false + correct))
    result = {"CORR": corr, "BR2": corr ** 2 * np.where(slope <= 1, slope, _ratio(1, slope)),
              "BIAS": _ratio(sim, obs), "PBIAS": pbias, "ME": me,
              "ABS_BIAS": np.abs(pbias if var == "PCP" else me),
              "MAE": _ratio(absolute, n), "RMSE": np.sqrt(_ratio(sq_error, n)),
              "NSE": 1 - _ratio(sq_error, ovar), "HSS": hss if daily else np.full_like(n, np.nan)}
    return {metric: np.where(n >= min_pairs, values, np.nan) for metric, values in result.items()}


def scores(sim: np.ndarray, obs: np.ndarray, threshold: float) -> dict:
    """Daily metrics for two already aligned arrays."""
    outputs = _score_totals(_contributions(sim, obs, threshold).sum(axis=0), "PCP", 2, True)
    return {"n_days": len(obs), **{key: float(value) for key, value in outputs.items()}}


def _rank(values: pd.DataFrame, metrics: list[str]) -> pd.DataFrame:
    ranks = {}
    for metric in metrics:
        vals = values.loc[metric]
        direction = DIRECTION[metric]
        key = {"max": -vals, "min": vals, "abs": vals.abs(), "one": (vals - 1).abs()}[direction]
        ranks[metric] = key.rank(method="average")
    table = pd.DataFrame(ranks, index=values.columns)
    table["mean_rank"] = table[metrics].mean(axis=1, skipna=False)
    return table


def _ci(value, minimum):
    finite = np.asarray(value)[np.isfinite(value)]
    if len(finite) < minimum:
        return np.nan, np.nan, len(finite)
    low, high = np.quantile(finite, [0.025, 0.975])
    return float(low), float(high), len(finite)


def _analyze(study, var, daily, monthly_fraction):
    options = study.cfg["step1_validation"]
    scale = "daily" if monthly_fraction is None else "monthly"
    min_pairs = options["min_pairs"] if scale == "daily" else options["monthly_min_pairs"]
    context = {"variable": var, "scale": scale, "monthly_min_fraction": monthly_fraction}
    station_series = {st: (monthly_values(frame, var, monthly_fraction) if monthly_fraction is not None else frame).dropna()
                      for st, frame in daily.items()}
    all_years = pd.Index(sorted({year for pair in station_series.values() for year in pair.index.year}))
    reps = options["bootstrap_reps"]
    rng = np.random.default_rng(options["bootstrap_seed"])
    # Identical calendar-year counts for every product and station in each replicate.
    weights = rng.multinomial(len(all_years), np.full(len(all_years), 1 / len(all_years)), size=reps) if len(all_years) else np.zeros((reps, 0))
    min_results = max(1, int(np.ceil(0.8 * reps)))
    min_years = options["bootstrap_min_years"]
    products = study.datasets(var)
    rows, station_points, station_draws, station_years, intervals, differences = [], {}, {}, {}, [], []
    for station, pair in station_series.items():
        years = pd.Index(pair.index.year.unique())
        station_years[station] = years
        for product in products:
            terms = _contributions(pair[product].to_numpy(), pair["Obs"].to_numpy(), options["hss_threshold"].get(var, 20.0))
            annual = pd.DataFrame(terms, index=pair.index.year).groupby(level=0).sum().reindex(all_years, fill_value=0).to_numpy()
            scores_ = _score_totals(annual.sum(axis=0), var, min_pairs, scale == "daily")
            point = {k: float(x) for k, x in scores_.items()}
            draws = _score_totals(weights @ annual, var, min_pairs, scale == "daily")
            station_points[station, product] = point
            station_draws[station, product] = draws
            location = {**context, "station": station, "code": study.code(station), "dataset": product}
            rows.append({**location, "n_pairs": len(pair), "n_years": len(years),
                         "first": pair.index.min(), "last": pair.index.max(), **point})
            for metric, estimate in point.items():
                eligible = np.isfinite(estimate) and len(years) >= min_years and reps > 0
                lo, hi, count = _ci(draws[metric], min_results) if eligible else (np.nan, np.nan, 0)
                intervals.append({**location, "metric": metric, "estimate": estimate, "lower_95": lo,
                                  "upper_95": hi, "n_years": len(years), "draws_valid": count})

    results = pd.DataFrame(index=DIRECTION, columns=products, dtype=float)
    cohorts = {}
    for metric in results.index:
        # Every product uses the same contributing station cohort within a metric.
        cohort = [st for st in daily if all(np.isfinite(station_points[st, p][metric]) for p in products)]
        cohorts[metric] = len(cohort)
        years = {y for st in cohort for y in station_years[st]}
        estimates, draws = {}, {}
        for product in products:
            estimates[product] = np.mean([station_points[st, product][metric] for st in cohort]) if cohort else np.nan
            results.loc[metric, product] = estimates[product]
            draws[product] = np.full(reps, np.nan)
            if cohort and len(years) >= min_years and reps:
                draws[product] = np.mean([station_draws[st, product][metric] for st in cohort], axis=0)
            lo, hi, count = _ci(draws[product], min_results)
            intervals.append({**context, "station": "station_mean", "code": "", "dataset": product, "metric": metric,
                              "estimate": estimates[product], "lower_95": lo, "upper_95": hi, "n_years": len(years), "draws_valid": count})
        for a, b in combinations(products, 2):
            lo, hi, count = _ci(draws[a] - draws[b], min_results)
            differences.append({**context, "metric": metric, "dataset_a": a, "dataset_b": b,
                                "a_minus_b": estimates[a] - estimates[b], "lower_95": lo, "upper_95": hi,
                                "n_years": len(years), "draws_valid": count})

    main = [metric for metric in options["selection_metrics"] if scale == "daily" or metric != "HSS"]
    profiles = {"configured": main, "correlation_only": ["CORR"], "mae_only": ["MAE"],
                "rmse_only": ["RMSE"], "absolute_bias_only": ["ABS_BIAS"]}
    rank_rows, best = [], []
    for name, metrics in profiles.items():
        if not metrics:
            continue
        ranks = _rank(results, metrics)
        valid = ranks["mean_rank"].dropna()
        winners = list(valid.index[np.isclose(valid, valid.min())]) if len(valid) else []
        rank_rows.extend({**context, "profile": name, "dataset": product, "criteria": ", ".join(metrics),
                          "mean_rank": ranks.loc[product, "mean_rank"], "first": product in winners} for product in products)
        if name == "configured":
            best = winners

    summary = [{**context, "dataset": p, "metric": m, "estimate": results.loc[m, p], "n_stations": cohorts[m]}
               for m in results.index for p in results.columns]
    return rows, summary, intervals, differences, rank_rows, best


def run(study: Study) -> dict:
    options = study.cfg["step1_validation"]
    criteria = options["selection_metrics"]
    if not criteria or len(criteria) != len(set(criteria)) or set(criteria) - DIRECTION.keys():
        raise ValueError("selection_metrics must list one or more distinct supported metrics.")
    for key, floor in (("bootstrap_reps", 0), ("bootstrap_min_years", 2), ("min_pairs", 2), ("monthly_min_pairs", 2)):
        value = options[key]
        if not isinstance(value, int) or isinstance(value, bool) or value < floor:
            raise ValueError(f"{key} must be an integer of at least {floor}.")
    rows, summary, intervals, differences, ranks, selected = [], [], [], [], [], []
    best = {}
    for var, sources in study.data.items():
        daily = {station: common_daily(sources, station) for station in study.var_stations(var)}
        for min_fraction in [None, *options["monthly_min_fractions"].get(var, [])]:
            details = _analyze(study, var, daily, min_fraction)
            for table, new_rows in zip((rows, summary, intervals, differences, ranks), details):
                table.extend(new_rows)
            winners = details[-1]
            selected.append({"variable": var, "scale": "daily" if min_fraction is None else "monthly",
                             "monthly_min_fraction": min_fraction, "first_rank": " | ".join(winners), "n_tied": len(winners)})
            if min_fraction is None:
                best[var] = winners
    for name, records in {"validation_station": rows, "validation_summary": summary, "validation_ci": intervals,
                          "validation_differences_ci": differences, "validation_rank_profiles": ranks,
                          "selected_datasets": selected}.items():
        if records:
            write_table(pd.DataFrame(records), study, name, index=False)
    return {"per_station": pd.DataFrame(rows), "summary": pd.DataFrame(summary), "ranking": pd.DataFrame(ranks), "best": best}
