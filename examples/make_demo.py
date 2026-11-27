"""Generate the supplied synthetic example workbook with deterministic weather records."""
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent / "demo"
dates = pd.date_range("2001-01-01", "2020-12-31", freq="D", name="Date")
rng = np.random.default_rng(513)
phase = np.sin(2 * np.pi * (dates.dayofyear.to_numpy() - 110) / 365.25)[:, None]
shape = len(dates), 3
station_ids = ["ST01", "ST02", "ST03"]
growth = ((dates.year.to_numpy() - 2001) * 0.024)[:, None]
tmin = 10 + phase * 9 + np.array([1.2, -2.0, 0.1]) + growth + rng.normal(0, 1.8, shape)
tmax = tmin + 7.5 + rng.gamma(3, 0.8, shape)
rain = rng.gamma(1.2, 7, shape) * (rng.random(shape) < (0.26 - 0.14 * phase))
signals = {"PCP": rain, "Tmax": tmax, "Tmin": tmin}
temp_error = {"West": rng.normal(0.4, 1.7, shape), "East": rng.normal(-0.1, 2.1, shape)}
with pd.ExcelWriter(ROOT / "input.xlsx", engine="xlsxwriter") as writer:
    for var, signal in signals.items():
        if var == "PCP":
            a = np.clip(signal + rng.normal(0.4, 1.8, shape), 0, None)
            b = np.clip(signal + rng.normal(-0.1, 2.1, shape), 0, None)
        else:
            a = signal + temp_error["West"] + rng.uniform(-1, 1, shape)
            b = signal + temp_error["East"] + rng.uniform(-1, 1, shape)
        observed = signal.copy()
        observed[rng.random(shape) < 0.035] = np.nan
        for name, values in {"Obs": observed, "West": a, "East": b}.items():
            pd.DataFrame(values.round(3), index=dates, columns=station_ids).to_excel(writer, sheet_name=f"{var}_{name}")
