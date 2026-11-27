import unittest

import numpy as np
import pandas as pd

from gdeval.etccdi import _annual, pcp_indices
from gdeval.figures import _informative_products
from gdeval.metrics import common_daily, monthly_values
from gdeval.sensitivity import _remove
from gdeval.trends import _ipta_edges, ipta_pair, seasonal_kendall


class FigureRegressionTests(unittest.TestCase):
    def test_annual_alternative_requires_a_paired_nonzero_value(self):
        years = pd.DataFrame({
            "Obs": [0.0, 0.0, np.nan],
            "AllZeros": [0.0, 0.0, 1.0],
            "Unpaired": [np.nan, np.nan, 1.0],
            "Alternative": [0.0, 1.0, np.nan],
        })

        available = _informative_products(years, ["AllZeros", "Unpaired", "Alternative"])

        self.assertEqual(available, ["Alternative"])


class CalendarRegressionTests(unittest.TestCase):
    def test_ipta_edges_skip_missing_months_and_join_december_to_january(self):
        points = pd.DataFrame({
            "month": [1, 2, 4, 12],
            "obs_first_half": [10, 20, 30, 40],
            "obs_second_half": [12, 21, 33, 42],
            "dataset_first_half": [13, 22, 33, 41],
            "dataset_second_half": [14, 23, 34, 46],
        })
        edges = [(edge["polygon"], edge["month_start"], edge["month_end"]) for edge in _ipta_edges(points)]
        self.assertEqual(edges, [("Observed", "Jan", "Feb"), ("Observed", "Dec", "Jan"),
                                 ("Product", "Jan", "Feb"), ("Product", "Dec", "Jan")])

    def test_seasonal_slope_with_missing_months_and_years(self):
        dates = pd.date_range("2001-01-01", "2011-12-01", freq="MS")
        observed = pd.Series(dates.month * 5.0 + (dates.year - 2001) * 0.25, index=dates)
        observed.loc["2002-02-01"] = np.nan
        observed.loc["2005-01-01":"2006-12-01"] = np.nan
        result = seasonal_kendall(observed)
        self.assertEqual(result["calendar_months_tested"], 12)
        self.assertAlmostEqual(result["slope_per_decade"], 2.5)

    def test_ipta_uses_identical_month_years(self):
        dates = pd.date_range("2000-01-01", "2003-12-01", freq="MS")
        obs = pd.Series(np.arange(len(dates), dtype=float), index=dates)
        product = obs.add(4)
        obs.iloc[0] = np.nan
        product.iloc[-2] = np.nan
        out, _ = ipta_pair(obs, product, {"first": [2000, 2001], "second": [2002, 2003]}, min_half=1)
        self.assertTrue((out["dataset_first_half"] - out["obs_first_half"] == 4).all())
        self.assertTrue((out["dataset_second_half"] - out["obs_second_half"] == 4).all())

    def test_matching_preserves_calendar_coverage_denominator(self):
        dates = pd.date_range("2000-02-01", "2000-02-29", freq="D")
        obs = pd.DataFrame({"ABC": np.ones(29)}, index=dates)
        product = obs.copy()
        product.iloc[-1, 0] = np.nan
        pair = common_daily({"Obs": obs, "Product": product}, "ABC")
        self.assertTrue(monthly_values(pair, "PCP", 1.0).isna().all().all())
        self.assertTrue((monthly_values(pair, "PCP", 0.9) == 28).all().all())

    def test_coverage_is_based_on_the_full_leap_year(self):
        dates = pd.date_range("2000-01-10", "2000-12-31", freq="D")
        frame = pd.DataFrame({"ABC": 1.0}, index=dates)
        self.assertTrue(_annual(frame, "sum", 0.99).isna().all().all())
        self.assertEqual(_annual(frame, "sum", 0.95).iloc[0, 0], 357)

    def test_missing_day_interrupts_dry_spell(self):
        dates = pd.date_range("2001-01-01", "2001-12-31", freq="D")
        frame = pd.DataFrame({"ABC": np.zeros(365)}, index=dates)
        frame.iloc[9, 0] = np.nan
        self.assertEqual(pcp_indices(frame)["CDD"].iloc[0, 0], 355)

    def test_selective_mask_removes_dry_days_only(self):
        dates = pd.date_range("2001-01-01", periods=8, freq="D")
        frame = pd.DataFrame({"ABC": [0.0, 0.0, 2.0, 3.0, 0.0, 0.0, 6.0, 11.0]}, index=dates)
        result = _remove(frame, "dry_days", 0.5, np.random.default_rng(71), 1, 30)
        self.assertEqual(result["ABC"].isna().sum(), 4)
        self.assertEqual(result["ABC"].dropna().tolist(), [2.0, 3.0, 6.0, 11.0])


if __name__ == "__main__":
    unittest.main()
