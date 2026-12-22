"""CSV plotting regression tests. No operational files or GUI required."""
import csv
from datetime import date
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

if importlib.util.find_spec("matplotlib") is None:
    raise unittest.SkipTest("Install the optional plotting dependencies to test time-series plots")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from plot_GLO12_systems_forecast_timeseries_aice import load_csvs, main, select_groups
from timeseries_plot_aice import make_figure, median_smooth, plt
from pct_scores.period import DAILY_COLUMNS, MONTHLY_COLUMNS, run_period
from test_pipeline import make_daily, make_mask


class PlotTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.daily = self.root / "daily_scores_2024-01_2024-01.csv"
        self.monthly = self.root / "monthly_scores_2024-01_2024-03.csv"
        self.write_csv(self.daily, daily=True)
        self.write_csv(self.monthly, daily=False)

    def tearDown(self):
        plt.close("all")
        self.temp.cleanup()

    @staticmethod
    def write_csv(path, daily):
        dates = ["2024-01-01", "2024-01-03"] if daily else ["2024-01", "2024-03"]
        fields = DAILY_COLUMNS if daily else MONTHLY_COLUMNS
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for when in dates:
                for pred, lead, hour in (("fcst", 1, 12), ("fcst", 3, 60),
                                         ("pers", 1, 12), ("pers", 3, 60), ("best", "", "")):
                    row = dict(model="GLO12V4", zone="ARC", month=when[:7], prediction=pred,
                               lead_index=lead, leadtime=hour, leadtime_units="hours" if lead else "",
                               sum=100, mean_diff=-.04, rms_diff=.16, PCI=.6, PCW=.7,
                               PCT=0 if when == dates[0] else .9, BIAS=1.3,
                               Hitice=30, Miss=20, FalseAlarm=15, Hitwater=35)
                    if daily:
                        row.update(source_date=when, validity_date=when)
                    else:
                        row.update(files_used=20, expected_days=31, coverage_fraction=20/31)
                    writer.writerow(row)

    def test_calendar_gaps_valid_zeros_and_actual_hours(self):
        frequency, start, end, series = load_csvs([self.daily])
        self.assertEqual(frequency, "daily")
        self.assertEqual((start, end), (date(2024, 1, 1), date(2024, 1, 3)))
        s = next(s for s in series if s.key.prediction == "fcst" and s.key.lead_index == 3)
        np.testing.assert_allclose(s.values["PCT"], [0, np.nan, .9], equal_nan=True)
        self.assertEqual(s.key.lead_label, "60 h")
        self.assertEqual(s.values["BIAS"][0], 1.3)
        results = list(select_groups(series, zones=["ARC"], predictions=["fcst", "pers", "best"],
                                     lead_hours=[60]))
        self.assertEqual(len(results), 1)
        self.assertEqual(len(results[0][-1]), 3)
        self.assertEqual(results[0][2], "Forecast offset 60 h")
        self.assertEqual(results[0][-1][-1].key.prediction, "best")

    def test_monthly_gaps_and_median(self):
        frequency, _, _, series = load_csvs([self.monthly])
        self.assertEqual(frequency, "monthly")
        self.assertEqual(len(series[0].dates), 3)
        self.assertEqual(str(series[0].dates[1]), "2024-02-01")
        np.testing.assert_allclose(median_smooth([0, np.nan, .9], 3),
                                   [0, np.nan, .9], equal_nan=True)
        np.testing.assert_allclose(median_smooth([0, .6, 1], 3), [.3, .6, .8])
        self.assertEqual(series[0].values["sum"][0], 100)

    def test_overlapping_files_and_mixed_frequency_rejected(self):
        with self.assertRaisesRegex(ValueError, "Duplicate series/date"):
            load_csvs([self.daily, self.daily])
        with self.assertRaisesRegex(ValueError, "Do not mix daily and monthly"):
            load_csvs([self.daily, self.monthly])
        _, _, _, series = load_csvs([self.daily, self.daily], labels=["run A", "run B"])
        self.assertEqual({s.key.model for s in series}, {"run A", "run B"})

    def test_plot_rmsd_md_and_frequency_bias(self):
        frequency, start, end, series = load_csvs([self.daily])
        selection = list(select_groups(series, zones=["ARC"], predictions=["fcst", "pers", "best"],
                                       lead_indices=[1]))[0]
        fig = make_figure(selection[-1], ["BIAS", "RMSD"], frequency=frequency, start=start,
                          end=end, lead_title=selection[2], show_counts=False)
        self.assertGreater(fig.axes[0].get_ylim()[1], 1.3)
        self.assertEqual(len(fig.axes[1].lines), 7)  # 3 solid RMSD, 3 dashed MD, zero reference
        self.assertTrue(any(line.get_linestyle() == "--" for line in fig.axes[1].lines))

    def test_cli_writes_both_frequencies(self):
        for file in (self.daily, self.monthly):
            out = self.root / file.stem
            options = ["--input", str(file), "--lead-indices", "1",
                       "--metrics", "PCT", "BIAS", "RMSD", "--layout", "both",
                       "--output-dir", str(out), "--dpi", "70"]
            self.assertEqual(main(options), 0)
            self.assertEqual(len(list(out.glob("*.png"))), 4)
            self.assertTrue(all(p.stat().st_size > 1000 for p in out.glob("*.png")))
            self.assertEqual(main(options), 1)  # Existing plots are protected.

    def test_actual_period_csv_schema(self):
        data = self.root / "data"
        data.mkdir()
        make_mask(self.root / "Stereopolar_ARC_msk.nc")
        make_daily(data / "class4_20240401_TEST_aice.nc")
        cfg = self.root / "model.cfg"
        cfg.write_text(f"[PATH]\nmodel=TEST\nDIRDATA={data}\ncl_dirmask={self.root}\n"
                       f"cl_path={self.root / 'out'}\nrl_seuil=.2\nrl_seuil2=.15\nil_echeances=2\n")
        result = run_period(cfg, "2024-04", "2024-04", "ARC", ("fcst", "pers"))
        for path in (result.daily, result.monthly):
            freq, start, end, series = load_csvs([path])
            self.assertEqual(len(series), 5)
            self.assertTrue(all(s.key.model == "TEST" for s in series))
            self.assertGreater(len(list(select_groups(series, zones=["ARC"],
                                    predictions=["fcst", "pers", "best"], lead_indices=[1]))), 0)


if __name__ == "__main__":
    unittest.main()
