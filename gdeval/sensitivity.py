"""Re-run the analysis on alternative aggregation, coverage and missing-day rules."""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd

from . import etccdi, metrics
from .io import Study, write_table


def _configs(study):
    reference = study.cfg["step2_etccdi"]
    choices = study.cfg.get("sensitivity", {})
    custom = choices.get("scenarios")
    if custom is None:
        methods = ["mean", "median", "first"]
        if reference.get("region_boundary"):
            methods.insert(0, "thiessen")
        custom = {method: {"station_series": method} for method in methods if method != reference["station_series"]}
        for fraction in (0.90, 0.95, 0.99):
            if fraction != reference["min_annual_fraction"]:
                custom[f"coverage_{round(100 * fraction)}"] = {"min_annual_fraction": fraction}
        other = "independent" if reference["support"] == "common" else "common"
        custom[f"support_{other}"] = {"support": other}
        if len(study.cfg["stations"]) >= 2 and reference["min_stations"] == 1:
            custom["at_least_two_stations"] = {"min_stations": 2}
    if "reference" in custom:
        raise ValueError("The sensitivity scenario name reference is reserved for the main configuration.")
    for name, changes in custom.items():
        unknown = set(changes) - {"station_series", "support", "min_annual_fraction", "min_stations"}
        if unknown:
            raise ValueError(f"Unknown sensitivity setting in {name}: {', '.join(sorted(unknown))}.")
    return {"reference": reference, **{name: {**reference, **changes} for name, changes in custom.items()}}


def _available(data):
    combined = data["values"].loc[lambda df: df.station == "combined"]
    return {index: rows.pivot(index="year", columns="source", values="value")
            for index, rows in combined.groupby("index", sort=False)}


def _difference(reference, candidate, columns):
    paired = reference[columns].dropna().index.intersection(candidate[columns].dropna().index)
    a, b = reference.loc[paired, columns], candidate.loc[paired, columns]
    return paired, a, b


def run(study: Study, reference: dict) -> dict:
    if not study.cfg.get("sensitivity", {}).get("enabled", True):
        return {}
    settings, all_skill, shared, ranks = [], [], [], []
    original = _available(reference)
    for name, options in _configs(study).items():
        print(f"  Sensitivity {name}")
        settings.append({"scenario": name, **{key: options[key] for key in ("station_series", "support", "min_annual_fraction", "min_stations")}})
        output = reference if name == "reference" else etccdi.evaluate(study, options)
        current = _available(output)
        all_skill.append(output["skill"].loc[lambda df: df.station == "combined"].assign(scenario=name))
        for index, annual in current.items():
            common_all = annual.dropna()
            errors = common_all.drop(columns="Obs").sub(common_all["Obs"], axis=0).abs().mean()
            ranking = errors.rank(method="average")
            for product in annual.columns.drop("Obs"):
                years, before, after = _difference(original[index], annual, ["Obs", product])
                obs_delta = after["Obs"] - before["Obs"]
                bias_delta = (after[product] - after["Obs"]) - (before[product] - before["Obs"])
                shared.append({"scenario": name, "index": index, "dataset": product, "n_shared_years": len(years),
                               "shared_years": ", ".join(map(str, years)), "obs_mean_change": obs_delta.mean(),
                               "obs_mean_absolute_change": obs_delta.abs().mean(), "bias_change": bias_delta.mean()})
                ranks.append({"scenario": name, "index": index, "dataset": product, "n_common_years": len(common_all),
                              "MAE": errors[product], "rank": ranking[product]})
    results = {"sensitivity_scenarios": pd.DataFrame(settings), "sensitivity_etccdi": pd.concat(all_skill, ignore_index=True),
               "sensitivity_same_years": pd.DataFrame(shared), "sensitivity_index_ranks": pd.DataFrame(ranks)}
    for name, table in results.items():
        if len(table):
            write_table(table, study, name, index=False)
    return results


def _remove(frame, kind, fraction, rng, wet_day, block_days):
    masked = frame.copy()
    for station in frame:
        initial = frame[station].notna().to_numpy(copy=True)
        target = int(round(fraction * initial.sum()))
        if kind == "dry_days":
            initial &= (frame[station] < wet_day).to_numpy()
        candidates = np.flatnonzero(initial)
        if kind == "blocks":
            selected = []
            starts = rng.permutation(np.arange(0, len(frame), block_days))
            for start in starts:
                pieces = candidates[(candidates >= start) & (candidates < start + block_days)]
                selected.extend(pieces[:target - len(selected)])
                if len(selected) == target:
                    break
        else:
            selected = rng.choice(candidates, size=min(target, len(candidates)), replace=False)
        masked.loc[masked.index[selected], station] = np.nan
    return masked


def missing_experiment(study, reference, ranking):
    """Apply repeatable observation masks and compare with the original records."""
    options = study.cfg.get("missing_experiment", {})
    if not options.get("enabled", False):
        return
    rng = np.random.default_rng(options.get("seed", 71))
    rates = options.get("fractions", [0.05, 0.15])
    patterns = options.get("patterns", ["random", "blocks", "dry_days"])
    repetitions = options.get("repetitions", 3)
    block_days = options.get("block_days", 30)
    if repetitions < 1 or block_days < 1 or any(not 0 < rate < 1 for rate in rates):
        raise ValueError("Experiment requires positive repetitions and block_days, and missing fractions between 0 and 1.")
    if set(patterns) - {"random", "blocks", "dry_days"}:
        raise ValueError("Missing patterns must be random, blocks or dry_days.")
    variables = set(study.data)
    originals = _available(reference)
    ref_rank = ranking[(ranking.scale == "daily") & (ranking.profile == "configured") & ranking["first"]]
    ref_top = ref_rank.groupby("variable").dataset.agg(lambda items: " | ".join(sorted(items)))
    cfg = {**study.cfg, "step1_validation": {**study.cfg["step1_validation"], "bootstrap_reps": 0}}
    scores, indices, coverage = [], [], []
    for pattern in patterns:
        active = variables if pattern != "dry_days" else variables.intersection({"PCP"})
        if not active:
            continue
        for rate in rates:
            for repetition in range(1, repetitions + 1):
                print(f"  Missing-data experiment {pattern} {rate:.0%}, repetition {repetition}")
                key = {"pattern": pattern, "fraction": rate, "repetition": repetition}
                data = {var: dict(sources) for var, sources in study.data.items()}
                for var in sorted(active):
                    obs = data[var]["Obs"]
                    masked = _remove(obs, pattern, rate, rng, study.cfg["step0_qc"]["wet_day_mm"], block_days)
                    before_count, after_count = obs.notna().sum(), masked.notna().sum()
                    coverage.extend({**key, "variable": var, "station": station, "n_valid_reference": before_count[station],
                                     "n_removed": before_count[station] - after_count[station]} for station in obs)
                    data[var]["Obs"] = masked
                case = replace(study, data=data, cfg=cfg)
                current = _available(etccdi.evaluate(case, cfg["step2_etccdi"]))
                for var in sorted(active):
                    daily = {station: metrics.common_daily(data[var], station) for station in case.var_stations(var)}
                    *_, top = metrics._analyze(case, var, daily, None)
                    winner = " | ".join(sorted(top))
                    scores.append({**key, "variable": var, "reference_first": ref_top.get(var, ""), "masked_first": winner,
                                   "first_changed": winner != ref_top.get(var, "")})
                for var, names in etccdi.INDEX_GROUPS.items():
                    if var not in active and not (var == "DTR" and active.intersection({"Tmax", "Tmin"})):
                        continue
                    for name in sorted(names.keys() & current.keys()):
                        baseline, masked = originals[name], current[name]
                        years, before, after = _difference(baseline, masked, ["Obs"])
                        delta = after["Obs"] - before["Obs"]
                        indices.append({**key, "index": name, "n_reference_years": baseline["Obs"].count(),
                                        "n_masked_years": masked["Obs"].count(), "n_shared_years": len(years),
                                        "mean_change": delta.mean(), "mean_absolute_change": delta.abs().mean()})
    for name, rows in {"missing_experiment_ranks": scores, "missing_experiment_indices": indices,
                       "missing_experiment_coverage": coverage}.items():
        if rows:
            write_table(pd.DataFrame(rows), study, name, index=False)
