"""Test station choice and observation gaps for the eight-station Spain study."""
from __future__ import annotations

from argparse import ArgumentParser
from dataclasses import replace
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from gdeval import etccdi, metrics, sensitivity
from gdeval.io import load
from run_all import _output_path


FOCUS = {
    "PCP": {"PRCPTOT": ("sum", None, None), "Rx1day": ("max", None, None), "CDD": ("max_run", 1, np.less)},
    "Tmax": {"TXx": ("max", None, None)},
    "Tmin": {"TR": ("count", 20, np.greater)},
    "DTR": {"DTR": ("mean", None, None)},
}
PATTERN_LABEL = {"random": "Random days", "blocks": "30-day blocks", "dry_days": "Dry days"}


def shared_inputs(study, masked=None):
    if masked is not None:
        data = {var: {**sources, "Obs": masked.get(var, sources["Obs"])} for var, sources in study.data.items()}
        study = replace(study, data=data)
    groups = etccdi._daily_groups(study)
    shared = {}
    for var, sources in groups.items():
        support = np.logical_and.reduce([frame.notna().to_numpy() for frame in sources.values()])
        shared[var] = {name: frame.where(support) for name, frame in sources.items()}
    return shared


def annual_indices(shared, stations, minimum, variables=FOCUS):
    result = {}
    for var in variables:
        daily = pd.DataFrame({source: frame.loc[:, stations].mean(axis=1) for source, frame in shared[var].items()})
        for index, (method, threshold, comparator) in FOCUS[var].items():
            result[index] = etccdi._annual(daily, method, minimum, threshold, comparator)
    return result


def point_scores(study, shared, variables, criteria):
    options = study.cfg["step1_validation"]
    result = {}
    for var in variables:
        sources = shared[var]
        products = study.datasets(var)
        scores = np.empty((sources["Obs"].shape[1], len(products), len(criteria)))
        for row, station in enumerate(sources["Obs"].columns):
            observed = sources["Obs"][station].dropna()
            for col, product in enumerate(products):
                sim = sources[product].loc[observed.index, station].to_numpy()
                totals = metrics._contributions(sim, observed.to_numpy(), options["hss_threshold"][var]).sum(axis=0)
                vals = metrics._score_totals(totals, var, options["min_pairs"], daily=True)
                scores[row, col, :] = [float(vals[criterion]) for criterion in criteria]
        result[var] = scores
    return result


def ranked(study, scores, positions, criteria):
    tables = {}
    for var, station_values in scores.items():
        values = station_values[positions]
        summaries = np.full(values.shape[1:], np.nan)
        for metric in range(len(criteria)):
            valid = np.isfinite(values[:, :, metric]).all(axis=1)
            if valid.any():
                summaries[:, metric] = values[valid, :, metric].mean(axis=0)
        products = study.datasets(var)
        table = pd.DataFrame(summaries.T, index=criteria, columns=products)
        rank = metrics._rank(table, criteria)["mean_rank"]
        first = rank.notna() & np.isclose(rank, rank.min())
        tables[var] = table.T.assign(mean_rank=rank, first=first).rename_axis("dataset").reset_index()
    return tables


def select_years(reference, candidate):
    return reference.dropna().index.intersection(candidate.dropna().index)


def write_result(rows, path):
    pd.DataFrame(rows).to_csv(path, index=False, encoding="utf-8-sig", float_format="%.9g")


def selected_networks(study, settings):
    ids = list(study.stations.index)
    if len(ids) != 8:
        raise ValueError("The Spain subset study requires the catalog of eight stations.")
    ids_by_code = dict(zip(study.stations.code, ids))
    networks = {"ALL8": ids}
    for codes in combinations(ids_by_code, 4):
        networks["".join(codes)] = [ids_by_code[code] for code in codes]
    labels = {"ALL8": "All eight"}
    for label, codes in settings["loss_groups"].items():
        chosen = "".join(sorted(codes))
        if chosen not in networks or chosen in labels:
            raise ValueError(f"{label} must select a distinct combination of four station codes.")
        labels[chosen] = label
    return networks, labels


def compare_networks(study, networks, labels, shared, out, minimum, criteria):
    annual, positions, ranks = {}, {}, {}
    point = point_scores(study, shared, study.data, criteria)
    annual_rows, rank_rows, metadata = [], [], []
    for name, stations in networks.items():
        annual[name] = annual_indices(shared, stations, minimum)
        positions[name] = study.stations.index.get_indexer(stations)
        ranks[name] = ranked(study, point, positions[name], criteria)
        metadata.append({"network": name, "n_stations": len(stations), "station_ids": " | ".join(stations),
                         "station_names": " | ".join(study.stations.loc[stations, "name"]), "mask_group": labels.get(name, "")})
        for var, table in ranks[name].items():
            rank_rows.append(table.assign(network=name, n_stations=len(stations), variable=var))
        for index, table in annual[name].items():
            annual_rows.append(table.rename_axis(columns="source").melt(ignore_index=False).reset_index().assign(network=name, index=index))

    common_years = {}
    for index, values in annual["ALL8"].items():
        years = values.dropna().index
        for network in annual.values():
            years = years.intersection(network[index].dropna().index)
        common_years[index] = years
    summary = []
    for name, indices in annual.items():
        for index, values in indices.items():
            years = common_years[index]
            current = values.loc[years]
            reference = annual["ALL8"][index].loc[years, "Obs"]
            for source in current:
                observed_change = current["Obs"] - reference
                error = current[source] - current["Obs"]
                summary.append({"network": name, "index": index, "source": source, "n_common_years": len(years),
                                "common_years": " | ".join(map(str, years)), "obs_mean": current["Obs"].mean(),
                                "source_mean": current[source].mean(), "obs_mean_change_from_full": observed_change.mean(),
                                "obs_mean_abs_change_from_full": observed_change.abs().mean(),
                                "source_bias_vs_obs": error.mean(), "source_mae_vs_obs": error.abs().mean()})
    write_result(metadata, out / "station_networks.csv")
    write_result(pd.concat(annual_rows, ignore_index=True), out / "network_annual_values.csv")
    write_result(pd.concat(rank_rows, ignore_index=True), out / "network_daily_ranks.csv")
    measures = pd.DataFrame(summary)
    write_result(measures, out / "network_index_comparison.csv")
    return annual, positions, ranks, measures


def first_products(table):
    return " | ".join(sorted(table.loc[table["first"], "dataset"]))


def test_gaps(study, networks, labels, settings, refs, positions, ranks, out, minimum, criteria):
    index_rows, ranking, coverage = [], [], []
    wet = study.cfg["step0_qc"]["wet_day_mm"]
    for p, pattern in enumerate(settings["patterns"]):
        variables = list(study.data) if pattern != "dry_days" else ["PCP"]
        focused = variables + (["DTR"] if "Tmax" in variables else [])
        for f, fraction in enumerate(settings["fractions"]):
            print(f"Observation masks {pattern}, {fraction:.0%}, {settings['repetitions']} repetitions", flush=True)
            for repeat in range(1, settings["repetitions"] + 1):
                rng = np.random.default_rng(np.random.SeedSequence([settings["seed"], p, f, repeat]))
                key = {"pattern": pattern, "removed_fraction": fraction, "replicate": repeat}
                masked = {}
                for var in variables:
                    original = study.data[var]["Obs"]
                    masked[var] = sensitivity._remove(original, pattern, fraction, rng, wet, settings["block_days"])
                    before, after = original.count(), masked[var].count()
                    coverage.extend({**key, "variable": var, "station": station, "valid_days_before": int(before[station]),
                                     "days_removed": int(before[station] - after[station])} for station in original)

                shared = shared_inputs(study, masked)
                scores = point_scores(study, shared, variables, criteria)
                for name, label in labels.items():
                    context = {**key, "network": name, "group": label, "n_stations": len(networks[name])}
                    annual = annual_indices(shared, networks[name], minimum, focused)
                    for index, after in annual.items():
                        before = refs[name][index]
                        years = select_years(before, after)
                        before, current = before.loc[years], after.loc[years]
                        changes = current - before
                        for source in current:
                            bias_before = before[source] - before["Obs"]
                            bias_after = current[source] - current["Obs"]
                            index_rows.append({**context, "index": index, "source": source, "n_shared_years": len(years),
                                               "n_reference_years": int(refs[name][index]["Obs"].notna().sum()),
                                               "n_masked_years": int(after["Obs"].notna().sum()),
                                               "mean_change": changes[source].mean(), "mean_absolute_change": changes[source].abs().mean(),
                                               "bias_change_vs_obs": (bias_after - bias_before).mean()})
                    for var, table in ranked(study, scores, positions[name], criteria).items():
                        reference = first_products(ranks[name][var])
                        candidate = first_products(table)
                        ranking.append({**context, "variable": var, "reference_first": reference, "masked_first": candidate,
                                        "first_changed": candidate != reference})
    indices = pd.DataFrame(index_rows)
    ranks_change = pd.DataFrame(ranking)
    fields = ["network", "group", "n_stations", "pattern", "removed_fraction"]
    observed = indices[indices.source == "Obs"]
    summary = observed.groupby([*fields, "index"], as_index=False).agg(
        repetitions=("replicate", "size"), min_retained_years=("n_masked_years", "min"),
        median_absolute_index_change=("mean_absolute_change", "median"),
        p10_absolute_index_change=("mean_absolute_change", lambda x: x.quantile(0.1)),
        p90_absolute_index_change=("mean_absolute_change", lambda x: x.quantile(0.9)),
    )
    rankings = ranks_change.groupby([*fields, "variable"], as_index=False).agg(
        repetitions=("replicate", "size"), first_rank_changes=("first_changed", "sum"),
    )
    write_result(coverage, out / "gap_mask_coverage.csv")
    write_result(indices, out / "gap_index_runs.csv")
    write_result(ranks_change, out / "gap_rank_runs.csv")
    write_result(summary, out / "gap_index_summary.csv")
    write_result(rankings, out / "gap_rank_summary.csv")
    return observed


def plot_cdd(index_results, observed, settings, out, dpi=300, name="spain_cdd_sensitivity"):
    cdd_networks = index_results[(index_results["index"] == "CDD") & (index_results.source == "Obs")]
    full = cdd_networks.loc[cdd_networks.network == "ALL8", "obs_mean"].item()
    four = cdd_networks.loc[cdd_networks.network != "ALL8", "obs_mean"].to_numpy()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.0), layout="constrained")
    first, second = axes
    rng = np.random.default_rng(3)
    four_station_color = "#186650"
    first.scatter(four, rng.uniform(-0.13, 0.13, len(four)), s=18, color=four_station_color,
                  alpha=0.72, label="70 four-station combinations")
    first.axvline(full, color="#9B3B25", linewidth=1.7, label="Eight-station reference")
    first.set(ylim=(-0.34, 0.34), yticks=[], xlabel="Mean annual observed CDD (days)", title="Station choice")
    first.legend(loc="upper right", frameon=False, fontsize=8)

    cdd = observed[observed["index"] == "CDD"]
    x_labels = []
    for i, (pattern, fraction) in enumerate((p, f) for p in settings["patterns"] for f in settings["fractions"]):
        x_labels.append(f"{PATTERN_LABEL[pattern]}\n{fraction:.0%}")
        data = cdd[(cdd.pattern == pattern) & (cdd.removed_fraction == fraction)]
        for dx, n, color, label in ((-0.13, 8, "#9B3B25", "Eight stations"), (0.13, 4, four_station_color, "Four stations")):
            values = data.loc[data.n_stations == n, "mean_absolute_change"].dropna()
            low, mid, high = values.quantile([0.1, 0.5, 0.9])
            second.errorbar(i + dx, mid, yerr=[[mid - low], [high - mid]], fmt="o", color=color,
                            capsize=3, ms=4, label=label if i == 0 else None)
    second.set_xticks(range(len(x_labels)), x_labels, fontsize=7)
    second.set(ylabel="Mean absolute annual CDD change (days)", title="Artificial observation gaps")
    second.text(0.03, 0.98, "Median and 10th–90th percentiles", ha="left", va="top", fontsize=8, transform=second.transAxes)
    second.grid(axis="y", color="#E4E8EA", linewidth=0.7)
    second.legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Eight-station climate evaluation in eastern Spain", fontweight="semibold")
    fig.savefig(out / f"{name}.png", dpi=dpi)
    fig.savefig(out / f"{name}.pdf")
    plt.close(fig)


def run(config, setting_path, output):
    study = load(config)
    settings = yaml.safe_load(setting_path.read_text(encoding="utf-8"))
    options = study.cfg["step2_etccdi"]
    if (options["station_series"], options["support"], options["min_stations"]) != ("mean", "common", 1):
        raise ValueError("The controlled Spain comparison uses mean aggregation and common station-day support.")
    criteria = study.cfg["step1_validation"]["selection_metrics"]
    networks, labels = selected_networks(study, settings)
    if output is None:
        output = study.root / "subsets"
    out = _output_path(output.resolve())
    print(f"Comparing all {len(networks) - 1} four-station combinations", flush=True)
    minimum = options["min_annual_fraction"]
    shared = shared_inputs(study)
    annual, positions, rank, summary = compare_networks(study, networks, labels, shared, out, minimum, criteria)
    observed = test_gaps(study, networks, labels, settings, annual, positions, rank, out, minimum, criteria)
    plot_cdd(summary, observed, settings, out)
    (out / "settings_used.yaml").write_text(yaml.safe_dump(settings, sort_keys=False), encoding="utf-8")
    print(f"Wrote {out}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("settings", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    run(args.config, args.settings, args.output)
