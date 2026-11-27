"""Pre-analysis checks and reporting for daily station and product data."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .io import Study, write_table


def run(study: Study) -> dict:
    options = study.cfg["step0_qc"]
    findings = []

    def flag(level, check, location, detail):
        findings.append({"level": level, "check": check, "where": location, "detail": detail})

    if not any(sources["Obs"].notna().to_numpy().any() for sources in study.data.values()):
        flag("ERROR", "coverage", "Observations", "Add at least one valid observation in the configured study periods.")

    bounds = study.cfg.get("region_bbox")
    if bounds:
        for station, row in study.stations.iterrows():
            if not (bounds["lon_min"] <= row.lon <= bounds["lon_max"] and bounds["lat_min"] <= row.lat <= bounds["lat_max"]):
                flag("ERROR", "coordinates", station, "Station is outside the configured region bounding box.")

    coverage = []
    for var, sources in study.data.items():
        for src, values in sources.items():
            location = f"{var}/{src}"
            raw = study.raw[var][src]
            if not raw.index.is_monotonic_increasing:
                flag("WARNING", "time axis", location, "Unsorted dates were aligned by calendar date.")
            gaps = int((raw.index.sort_values().to_series().diff() > pd.Timedelta(days=1)).sum())
            if gaps:
                flag("WARNING", "time axis", location, f"{gaps} gaps in the date axis were represented as missing days.")
            n_codes = int(raw.isin(options["missing_codes"]).sum().sum())
            if n_codes:
                flag("WARNING", "missing codes", location, f"{n_codes} configured missing codes were treated as missing.")
            if var == "PCP":
                n_negative = int((values < 0).sum().sum())
                if n_negative:
                    flag("ERROR", "plausibility", location, f"{n_negative} negative precipitation values.")
            if var in options["plausibility_ranges"]:
                lower, upper = options["plausibility_ranges"][var]
                n_outside = int(((values < lower) | (values > upper)).sum().sum())
                if n_outside:
                    flag("WARNING", "plausibility", location, f"{n_outside} values outside the configured range [{lower}, {upper}].")
            for i, station in enumerate(values.columns):
                a = values[station]
                valid = a.dropna()
                fraction = len(valid) / len(a)
                coverage.append({"variable": var, "source": src, "station": station, "days": len(valid),
                                 "expected_days": len(a), "valid_fraction": fraction,
                                 "first_valid": valid.index.min(), "last_valid": valid.index.max()})
                if fraction < options["warn_coverage_below"]:
                    flag("WARNING", "coverage", f"{location}/{station}", f"{fraction:.1%} of the requested period has data.")
                if src != "Obs" and len(valid) and (valid.index.min() > a.index.min() or valid.index.max() < a.index.max()):
                    flag("WARNING", "period", f"{location}/{station}", f"Available dates span {valid.index.min().date()} to {valid.index.max().date()}.")
                for other in values.columns[i + 1:]:
                    b = values[other]
                    overlap = a.notna() & b.notna()
                    if var == "PCP":
                        overlap &= (a > 0.1) | (b > 0.1)
                    if overlap.sum() > 30 and np.isclose(a[overlap], b[overlap], rtol=0, atol=1e-6).mean() > 0.95:
                        flag("WARNING", "similar columns", location, f"{station} and {other} may share a grid cell or have duplicated values.")

    dtr_rows = []
    for src, tx in study.data.get("Tmax", {}).items():
        tn = study.data.get("Tmin", {}).get(src)
        if tn is None:
            continue
        dtr = tx - tn
        n_negative = int((dtr < -0.05).sum().sum())
        if n_negative:
            flag("ERROR", "plausibility", f"Tmax/Tmin {src}", f"{n_negative} station-days with Tmax below Tmin.")
        for station in dtr:
            mean = dtr[station].mean()
            dtr_rows.append({"source": src, "station": station, "paired_days": dtr[station].count(), "mean_DTR": mean})
            if station in options["inland_stations"] and mean < options["tmin_inland_dtr_min"]:
                flag("WARNING", "plausibility", f"{src}/{station}", f"Mean DTR is {mean:.1f} °C at a configured inland station.")

    dry_rows = []
    if "PCP" in study.data:
        p = study.data["PCP"]
        wet = options["wet_day_mm"]
        for station in study.var_stations("PCP"):
            gaps = []
            obs_days = p["Obs"][station].notna()
            for ds in study.datasets("PCP"):
                values = p[ds][station].dropna()
                paired = values.loc[obs_days.reindex(values.index)]
                all_dry, obs_dry = (values < wet).mean(), (paired < wet).mean()
                dry_rows.append({"station": station, "dataset": ds, "all_days": len(values), "paired_days": len(paired),
                                 "dry_share_all": all_dry, "dry_share_paired": obs_dry})
                if np.isfinite(all_dry - obs_dry):
                    gaps.append(all_dry - obs_dry)
            if gaps and np.mean(gaps) > 0.15:
                flag("WARNING", "reporting bias", f"PCP/Obs/{station}", f"Product dry-day share is {np.mean(gaps):.0%} lower on observation dates. Check selective reporting.")

    findings = pd.DataFrame(findings, columns=["level", "check", "where", "detail"])
    coverage = pd.DataFrame(coverage)
    write_table(findings, study, "qc_findings", index=False)
    write_table(coverage, study, "qc_coverage", index=False)
    if dtr_rows:
        write_table(pd.DataFrame(dtr_rows), study, "qc_mean_DTR", index=False)
    if dry_rows:
        write_table(pd.DataFrame(dry_rows), study, "qc_dry_day_reporting", index=False)

    lines = ["# Quality control", "", "Study periods"]
    lines.extend(f"- {var} from {study.period(var)[0].date()} to {study.period(var)[1].date()}" for var in study.data)
    lines.extend(["", "## Findings", ""])
    lines.extend(f"- **{r.level}** {r.where}, {r.check}. {r.detail}" for r in findings.itertuples())
    if findings.empty:
        lines.append("All configured checks passed.")
    lines.extend(["", "See `tables/qc_coverage.csv` for valid and expected days by station and source.", ""])
    (study.out / "qc_report.md").write_text("\n".join(lines), encoding="utf-8")
    return {"findings": findings, "coverage": coverage}
