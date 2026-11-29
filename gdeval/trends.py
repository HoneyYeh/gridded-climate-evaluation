"""Calendar-based Seasonal Kendall, Sen slopes and paired monthly IPTA."""
from __future__ import annotations

import calendar

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

from .io import Study, date_range, write_table
from .metrics import common_daily, monthly_values


MONTHS = list(calendar.month_abbr)[1:]


def seasonal_kendall(series: pd.Series, min_years: int = 8) -> dict:
    """Hirsch–Slack Seasonal Kendall and within-month Sen slopes on matched years."""
    observed = series.dropna().sort_index()
    years = observed.index.year.nunique()
    result = {"n_months": len(observed), "n_years": years, "calendar_months_eligible": 0,
              "calendar_months_tested": 0, "n_months_tested": 0, "months_used": "", "n_pairs": 0,
              "slope_per_month": np.nan, "slope_per_decade": np.nan, "Z": np.nan, "p": np.nan,
              "Z_independent": np.nan, "p_independent": np.nan,
              "significant": False, "status": "insufficient coverage"}
    if years < min_years:
        return result

    by_month = pd.DataFrame({"year": observed.index.year, "month": observed.index.month,
                             "value": observed.to_numpy(dtype=float)}).pivot(index="year", columns="month", values="value")
    counts = by_month.count()
    eligible_months = counts.index[counts >= min_years]
    result["calendar_months_eligible"] = len(eligible_months)
    if len(eligible_months) < 2:
        return result

    # Monthly aggregation can leave tiny binary differences between physically equal values.
    values = np.round(by_month[eligible_months].to_numpy(), decimals=10)
    elapsed_years = by_month.index.to_numpy()
    i, j = np.triu_indices(len(elapsed_years), k=1)
    differences = values[j] - values[i]
    slopes = (differences / (elapsed_years[j] - elapsed_years[i])[:, None])[np.isfinite(differences)]
    signs = np.nan_to_num(np.sign(differences), nan=0.0)
    centered_ranks = rankdata(values, axis=0, nan_policy="omit") - (counts.loc[eligible_months].to_numpy() + 1) / 2
    centered_ranks = np.nan_to_num(centered_ranks, nan=0.0)

    # Hirsch and Slack (1984), Eq. 14. Missing pairs have sign zero and missing ranks are centered at zero.
    # Summing all covariance entries includes dependence. Summing just the diagonal assumes independence.
    variance = (np.square(signs.sum(axis=1)).sum() + 4 * np.square(centered_ranks.sum(axis=1)).sum()) / 3
    variance_independent = (np.square(signs).sum() + 4 * np.square(centered_ranks).sum()) / 3
    slope = float(np.median(slopes))
    score = signs.sum()
    adjusted_score = score - np.sign(score)
    z = adjusted_score / np.sqrt(variance) if variance > 0 else 0.0
    z_independent = adjusted_score / np.sqrt(variance_independent) if variance_independent > 0 else 0.0
    p = 2 * norm.sf(abs(z))
    return {**result, "calendar_months_tested": len(eligible_months),
            "n_months_tested": int(counts.loc[eligible_months].sum()),
            "months_used": ", ".join(MONTHS[month - 1] for month in eligible_months),
            "n_pairs": len(slopes), "slope_per_month": slope / 12, "slope_per_decade": slope * 10,
            "Z": z, "p": p, "Z_independent": z_independent, "p_independent": 2 * norm.sf(abs(z_independent)),
            "significant": bool(p < 0.05), "status": "computed"}


def ipta_pair(obs, product, windows, min_pairs=24, min_half=2):
    if windows is None:
        return None, "The analysis period does not contain two configured IPTA windows."
    pair = pd.DataFrame({"obs": obs, "product": product}).dropna()
    if len(pair) < min_pairs:
        return None, f"Fewer than {min_pairs} common months."
    summaries, counts, labels = [], [], []
    for window in ("first", "second"):
        start, end = windows[window]
        dates = pair.index.year
        half = pair[(dates >= start) & (dates <= end)]
        if half.empty:
            return None, f"No common data in the {window} IPTA window."
        grouped = half.groupby(half.index.month)
        n = grouped.size()
        summaries.append(grouped.mean().loc[n >= min_half])
        counts.append(n)
        labels.append(f"{half.index.year.min()}–{half.index.year.max()}")
    first, second = summaries
    months = first.index.intersection(second.index)
    if len(months) < 2:
        return None, f"Fewer than two calendar months have {min_half} paired years in both halves."
    points = pd.DataFrame({"month": months, "obs_first_half": first.loc[months, "obs"].to_numpy(),
                           "obs_second_half": second.loc[months, "obs"].to_numpy(),
                           "dataset_first_half": first.loc[months, "product"].to_numpy(),
                           "dataset_second_half": second.loc[months, "product"].to_numpy(),
                           "n_first": counts[0].loc[months].to_numpy(), "n_second": counts[1].loc[months].to_numpy(),
                           "first_half_years": labels[0], "second_half_years": labels[1]})
    return points, None


def _ipta_edges(points):
    month = points["month"].to_numpy()
    rows = []
    for prefix, polygon in (("obs", "Observed"), ("dataset", "Product")):
        x = points[f"{prefix}_first_half"].to_numpy()
        y = points[f"{prefix}_second_half"].to_numpy()
        for i, start in enumerate(month):
            j = (i + 1) % len(month)
            if month[j] != start % 12 + 1:
                continue
            dx, dy = x[j] - x[i], y[j] - y[i]
            rows.append({"polygon": polygon, "month_start": MONTHS[start - 1], "month_end": MONTHS[month[j] - 1],
                         "slope": dy / dx if dx else np.nan, "length": np.hypot(dx, dy)})
    return rows


def run(study: Study) -> dict:
    options = study.cfg["step3_trends"]
    all_trends, seasonal, month_values = [], [], []
    ipta_points, ipta_agreement, ipta_edges, ipta_skipped = [], [], [], []
    for var, sources in study.data.items():
        start, end = date_range(options["trend_period"][var], f"trend_period.{var}")
        subset = {src: frame.loc[start:end] for src, frame in sources.items()}
        minimum = options["monthly_min_fraction"].get(var, 1.0)
        for station in study.var_stations(var):
            base = {"variable": var, "station": station, "code": study.code(station)}
            common = monthly_values(common_daily(subset, station), var, minimum)
            full = monthly_values(pd.DataFrame({src: frame[station] for src, frame in subset.items()}), var, minimum)
            for support, frame in (("common", common), ("independent", full)):
                for source in frame:
                    loc = {**base, "source": source, "support": support}
                    monthly = frame[source]
                    all_trends.append({**loc, **seasonal_kendall(monthly, options["min_trend_years"])})
                    month_values.append(pd.DataFrame({**loc, "date": monthly.index, "value": monthly.to_numpy()}))
                    if support == "common":
                        anomalies = monthly - monthly.groupby(monthly.index.month).transform("median")
                        seasonal.append(pd.DataFrame({**loc, "date": monthly.index, "seasonally_adjusted": anomalies.to_numpy()}))
            for product in study.datasets(var):
                loc = {**base, "dataset": product}
                points, reason = ipta_pair(common["Obs"], common[product], options["ipta_halves"][var],
                                           options["ipta_min_paired_months"], options["ipta_min_years_per_month"])
                if points is None:
                    ipta_skipped.append({**loc, "reason": reason})
                    continue
                ipta_points.append(points.assign(**loc))
                ipta_edges.extend({**loc, **row} for row in _ipta_edges(points))
                obs_delta = points["obs_second_half"] - points["obs_first_half"]
                ds_delta = points["dataset_second_half"] - points["dataset_first_half"]
                corr = obs_delta.corr(ds_delta) if len(points) >= 3 and min(obs_delta.nunique(), ds_delta.nunique()) > 1 else np.nan
                delta = ds_delta - obs_delta
                ipta_agreement.append({**loc, "months_compared": len(points), "RMSE_change": np.sqrt((delta ** 2).mean()),
                                       "corr_change": corr, "same_sign_pct": 100 * (np.sign(obs_delta) == np.sign(ds_delta)).mean()})

    trend = pd.DataFrame(all_trends)
    sa = pd.concat(seasonal, ignore_index=True)
    points = pd.concat(ipta_points, ignore_index=True) if ipta_points else pd.DataFrame(columns=["variable", "station", "dataset", "month"])
    skipped = pd.DataFrame(ipta_skipped, columns=["variable", "station", "code", "dataset", "reason"])
    tables = {"trends_seasonal_kendall": trend, "trends_monthly_series": pd.concat(month_values, ignore_index=True),
              "trends_monthly_anomalies": sa, "ipta_points": points,
              "ipta_edges": pd.DataFrame(ipta_edges, columns=["variable", "station", "code", "dataset", "polygon", "month_start", "month_end", "slope", "length"]),
              "ipta_agreement": pd.DataFrame(ipta_agreement, columns=["variable", "station", "code", "dataset", "months_compared", "RMSE_change", "corr_change", "same_sign_pct"]),
              "ipta_pairs_not_computed": skipped}
    for name, df in tables.items():
        precision = "%.17g" if name == "trends_monthly_series" else "%.8g"
        write_table(df, study, name, index=False, float_format=precision)
    return {"mk": trend[trend.support == "common"], "mk_sa": sa, "ipta_points": points,
            "ipta_agreement": tables["ipta_agreement"], "ipta_skipped": skipped}
