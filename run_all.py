"""Command-line entry point for the regional evaluation."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from importlib.metadata import version
from pathlib import Path

import pandas as pd
import yaml
from openpyxl import Workbook
from openpyxl.styles import Font

from gdeval import etccdi, figures, metrics, qc, sensitivity, trends
from gdeval.io import load


def _output_path(requested: Path) -> Path:
    for i in range(1, 10_000):
        candidate = requested if i == 1 else requested.with_name(f"{requested.name}-{i:02d}")
        try:
            candidate.mkdir(parents=True)
        except FileExistsError:
            continue
        return candidate
    raise ValueError(f"Choose a new output_dir. The folder sequence for {requested} is full.")


def main(config="config.yaml", no_figures=False, no_sensitivity=False):
    clock = time.perf_counter()
    study = load(config)
    requested = Path(study.cfg["output_dir"])
    target = _output_path(study.out)
    study.cfg["output_dir"] = str(target if requested.is_absolute() else target.relative_to(study.root))
    if no_figures:
        study.cfg["figures"]["enabled"] = False
    if no_sensitivity:
        study.cfg.setdefault("sensitivity", {})["enabled"] = False
    print(f"Output folder {study.out}")
    print("Step 0 Quality control")
    quality = qc.run(study)
    if (quality["findings"].level == "ERROR").any():
        raise ValueError(f"Quality checks found input errors. See {study.out / 'qc_report.md'}.")
    print("Step 1 Daily and monthly validation")
    validation = metrics.run(study)
    print("Step 2 Station and regional climate extremes")
    extreme = etccdi.run(study)
    print("Step 3 Calendar trends and IPTA")
    trend = trends.run(study)
    checks = sensitivity.run(study, extreme)
    sensitivity.missing_experiment(study, extreme, validation["ranking"])
    results = {"qc": quality, "validation": validation, "etccdi": extreme, "trends": trend, "sensitivity": checks}
    if study.cfg["figures"]["enabled"]:
        print("Writing figures")
        figures.run(study, results)
    print("Writing workbook and provenance")
    tables = sorted((study.out / "tables").glob("*.csv"))
    with pd.ExcelWriter(study.out / "results_all_tables.xlsx", engine="xlsxwriter",
                        engine_kwargs={"options": {"strings_to_formulas": False, "strings_to_urls": False}}) as writer:
        for table in tables:
            values = pd.read_csv(table, encoding="utf-8-sig", keep_default_na=False)
            values.to_excel(writer, sheet_name=table.stem[:31], index=False)
    (study.out / "settings_used.yaml").write_text(yaml.safe_dump(study.cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
    input_workbook = study.root / study.cfg["input_workbook"]
    digest = hashlib.sha256()
    with input_workbook.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    packages = ["pandas", "numpy", "scipy", "matplotlib", "openpyxl", "PyYAML", "shapely", "pyproj", "XlsxWriter"]
    provenance = {"input_workbook": study.cfg["input_workbook"], "sha256": digest.hexdigest(), "python": sys.version.split()[0],
                  "packages": {name: version(name) for name in packages}}
    (study.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(f"Completed in {time.perf_counter() - clock:.0f} seconds")
    return results


def create_template(location: str):
    root = Path(location).resolve()
    if root.exists() and any(root.iterdir()):
        raise ValueError("Choose a new or empty folder for the template.")
    root.mkdir(parents=True, exist_ok=True)
    variables = {var: {"obs_sheet": f"{var}_Obs", "datasets": {"Product A": f"{var}_Grid_A", "Product B": f"{var}_Grid_B"}}
                 for var in ("PCP", "Tmax", "Tmin")}
    cfg = {"project": "My regional study", "input_workbook": "input.xlsx", "output_dir": "outputs",
           "stations": [{"id": "ST01", "lon": 1.00, "lat": 40.00}, {"id": "ST02", "lon": 1.20, "lat": 40.20}],
           "variables": variables, "periods": {var: ["1991-01-01", "2020-12-31"] for var in variables},
           "step2_etccdi": {"station_series": "mean", "support": "common", "min_annual_fraction": 0.95}}
    book = Workbook()
    sheet = book.active
    sheet.title = "README"
    sheet.append(["Daily inputs for regional climate evaluation"])
    sheet.append(["Fill the data sheets and use the same station IDs in config.yaml and Excel."])
    sheet.append(["Use YYYY-MM-DD or native Excel dates in the Date column. Enter one row per day."])
    sheet.append(["Use daily precipitation in mm and daily Tmax and Tmin in degrees Celsius."])
    sheet.append(["Keep missing values blank. A precipitation observation of 0 represents an observed dry day."])
    sheet.append(["Align station records and extracted grid-cell values to the same daily convention."])
    sheet.append(["In config.yaml, update station coordinates, sheet names and study periods."])
    sheet.append(["Keep the variables you can supply and remove the corresponding unused configuration entries."])
    sheet["A1"].font = Font(bold=True)
    sheet.column_dimensions["A"].width = 105
    for spec in variables.values():
        for name in [spec["obs_sheet"], *spec["datasets"].values()]:
            tab = book.create_sheet(name)
            tab.append(["Date", "ST01", "ST02"])
            tab.freeze_panes = "B2"
            tab.column_dimensions["A"].width = 16
            for cell in tab[1]:
                cell.font = Font(bold=True)
    book.save(root / "input.xlsx")
    (root / "config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    print(f"Created input.xlsx and config.yaml in {root}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", nargs="?", default="config.yaml", help="Study YAML path")
    parser.add_argument("--template", metavar="FOLDER", help="Create a blank regional study in a new folder")
    parser.add_argument("--no-figures", action="store_true", help="Write the analysis tables without figures")
    parser.add_argument("--no-sensitivity", action="store_true", help="Run the main settings only")
    args = parser.parse_args()
    try:
        if args.template:
            create_template(args.template)
        else:
            main(args.config, args.no_figures, args.no_sensitivity)
    except (FileNotFoundError, KeyError, TypeError, ValueError, yaml.YAMLError) as error:
        parser.exit(2, f"Input error: {error}\n")
