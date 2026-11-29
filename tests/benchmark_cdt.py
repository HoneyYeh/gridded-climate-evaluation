"""Create a daily fixture and verify it against annual output from benchmark_cdt.R."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gdeval.etccdi import pcp_indices, temp_indices


def fixture(path):
    dates = pd.date_range("1999-01-01", "2016-12-31", freq="D")
    rows = []
    rainfall = np.array([0, 0, 0, .25, .5, 1, 2.5, 10, 20, 25, 30.75])
    for offset, station in enumerate(("complete", "with_gaps")):
        days = dates.dayofyear.to_numpy()
        years = dates.year.to_numpy()
        index = days + 7 * years + 3 * offset
        rain = rainfall[((index // 8) + 3 * (index // 53)) % len(rainfall)]
        tmax = np.round(12 - 16 * np.cos(2 * np.pi * (days - 10) / 365.25) + (index % 7) + offset, 1)
        tmin = np.round(tmax - 7 - (index % 5), 1)
        frame = pd.DataFrame({"date": dates, "station": station, "PCP": rain, "Tmax": tmax, "Tmin": tmin})
        if offset:
            # An ineligible year and isolated gaps inside otherwise eligible years.
            frame.loc[(years == 1999) & (days <= 24), ["PCP", "Tmax", "Tmin"]] = np.nan
            frame.loc[(years >= 2000) & (days % 71 == 0), ["PCP", "Tmax", "Tmin"]] = np.nan
        rows.append(frame)
    pd.concat(rows, ignore_index=True).to_csv(path, index=False)


def compare(path):
    data = pd.read_csv(path / "cdt_fixture_daily.csv", parse_dates=["date"])
    by_var = {var: data.pivot(index="date", columns="station", values=var) for var in ("PCP", "Tmax", "Tmin")}
    pcp = pcp_indices(by_var["PCP"])
    temp = temp_indices(by_var["Tmax"], by_var["Tmin"])
    cdt = pd.read_csv(path / "cdt_reference_annual.csv")
    frames = []
    for name in sorted(cdt["index"].unique()):
        annual = (pcp | temp)[name].rename_axis(index="year").reset_index()
        frames.append(annual.melt(id_vars="year", var_name="station", value_name="python_value").assign(index=name))
    expected = pd.concat(frames, ignore_index=True)
    joined = cdt.merge(expected, on=["index", "year", "station"], how="outer", validate="one_to_one", indicator=True)
    if not joined["_merge"].eq("both").all():
        raise AssertionError("CDT and Python output keys differ")
    joined = joined.drop(columns="_merge")
    joined["absolute_difference"] = (joined.cdt_value - joined.python_value).abs()
    joined["agreement"] = np.isclose(joined.cdt_value, joined.python_value, rtol=0, atol=1e-9, equal_nan=True)
    joined.to_csv(path / "cdt_comparison.csv", index=False)
    if not joined.agreement.all():
        raise AssertionError(joined[~joined.agreement].to_string(index=False))
    print(f"{joined['index'].nunique()} indices; {joined.cdt_value.notna().sum()} finite pairs; "
          f"{joined.cdt_value.isna().sum()} matched exclusions; max absolute difference {joined.absolute_difference.max():.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fixture", "compare"))
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    if args.mode == "fixture":
        args.directory.mkdir(parents=True, exist_ok=True)
        fixture(args.directory / "cdt_fixture_daily.csv")
    else:
        compare(args.directory)
