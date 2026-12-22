import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from scipy.io import netcdf_file

from pct_scores.period import months_inclusive, run_period
from pct_scores.__main__ import main
from test_pipeline import make_daily, make_mask


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


class PeriodTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.data = self.root/"data"
        self.data.mkdir()
        self.mask = self.root/"Stereopolar_ARC_msk.nc"
        make_mask(self.mask)
        self.cfg = self.root/"TEST.cfg"
        self.cfg.write_text(f"[PATH]\nmodel=TEST\nDIRDATA={self.data}\n"
                            f"cl_dirmask={self.root}\ncl_path={self.root/'out'}\n"
                            "rl_seuil=.2\nrl_seuil2=.15\nil_echeances=2\n")
        for d, offset in (("20240401",0),("20240402",1),("20240601",61)):
            make_daily(self.data/f"class4_{d}_TEST_aice.nc",offset)
        # Day 2 has one correctly classified valid sample, versus 4 on day 1.
        # Weighted PCT = (2+1)/(4+1) = .6, not mean(.5,1) = .75.
        with netcdf_file(self.data/"class4_20240402_TEST_aice.nc","a",mmap=False) as ds:
            ds.variables["QC02"][1:,:,:] = 1

    def tearDown(self):
        self.temp.cleanup()

    def run_range(self, **kwargs):
        return run_period(self.cfg, "2024-04","2024-06","ARC",("fcst","pers"),
                          chunk_size=3, **kwargs)

    def test_calendar_range(self):
        months = list(months_inclusive("2024-01","2026-12"))
        self.assertEqual(len(months),36)
        self.assertEqual(months[0],(2024,1))
        self.assertEqual(months[-1],(2026,12))
        with self.assertRaises(ValueError):
            list(months_inclusive("2026-01","2025-12"))

    def test_monthly_weighted_scores_and_coverage(self):
        result = self.run_range()
        self.assertEqual((result.completed,result.failed),(2,0))
        c = rows(result.coverage)
        self.assertEqual([r["status"] for r in c],["processed","no_files","processed"])
        self.assertEqual(c[0]["files_found"],"2")
        self.assertEqual(c[0]["expected_days"],"30")
        self.assertIn("2024-04-03",c[0]["missing_dates"])
        self.assertEqual(len(rows(result.daily)),3*5)
        m = next(r for r in rows(result.monthly) if r["month"]=="2024-04"
                 and r["prediction"]=="fcst" and r["lead_index"]=="1")
        self.assertEqual(float(m["sum"]),5)
        self.assertAlmostEqual(float(m["PCT"]),.6)
        self.assertTrue((result.monthly.parent/"2024-04"/"completed.json").exists())

    def test_classic_io_never_uses_hdf5(self):
        with patch("pct_scores.io._netcdf4_dataset",
                   side_effect=AssertionError("classic files must not load netCDF4")):
            result = self.run_range(output_format="classic")
            self.assertEqual((result.completed, result.failed), (2, 0))
            outputs = sorted(result.monthly.parent.glob("*/*.nc"))
            self.assertEqual(len(outputs), 6)
            for path in outputs:
                with path.open("rb") as stream:
                    self.assertEqual(stream.read(4), b"CDF\x02")
            self.assertEqual(self.run_range(resume=True).completed, 2)

    def test_failed_validation_not_published(self):
        with patch("pct_scores.period.score_rows", side_effect=OSError("test read error")):
            result = self.run_range(continue_on_error=True)
        self.assertEqual((result.completed, result.failed), (0, 2))
        self.assertFalse(list(result.monthly.parent.glob("*/completed.json")))
        self.assertFalse(list(result.monthly.parent.glob("*/*.nc")))
        self.assertIn("regional score read/validation failed", rows(result.coverage)[0]["message"])
        self.assertEqual(self.run_range(resume=True).completed, 2)

    def test_regional_only_matches_map_summaries_and_keeps_separate_outputs(self):
        full = self.run_range()
        regional = self.run_range(regional_only=True)
        self.assertNotEqual(full.monthly.parent, regional.monthly.parent)
        self.assertEqual(full.monthly.read_text(), regional.monthly.read_text())
        self.assertEqual(full.daily.read_text(), regional.daily.read_text())
        for path in regional.monthly.parent.glob("*/*.nc"):
            with netcdf_file(path, "r", mmap=False) as ds:
                self.assertNotIn("y", ds.dimensions)
                self.assertNotIn("x", ds.dimensions)
                self.assertNotIn("PCT", ds.variables)
                self.assertIn("PCT_timeserie", ds.variables)
        self.assertEqual(self.run_range(regional_only=True, resume=True).completed, 2)
        mismatch = self.run_range(regional_only=True, output_dir=full.monthly.parent.parent.parent,
                                  resume=True, continue_on_error=True)
        self.assertEqual(mismatch.failed, 2)

    def test_resume_and_summary_only(self):
        result = self.run_range()
        original = result.monthly.read_text()
        with patch("pct_scores.period.run",side_effect=AssertionError("must not recompute")):
            resumed = self.run_range(resume=True)
            summarized = self.run_range(summary_only=True)
        self.assertEqual(resumed.completed,2)
        self.assertEqual(summarized.monthly.read_text(),original)
        self.assertEqual([r["status"] for r in rows(resumed.coverage)],
                         ["reused","no_files","reused"])
        mismatch = self.run_range(resume=True,threshold=.3,continue_on_error=True)
        self.assertEqual(mismatch.failed,2)
        self.assertEqual(mismatch.completed,0)
        self.assertTrue(mismatch.monthly.stem.endswith("_partial"))
        self.assertEqual(result.monthly.read_text(),original)

    def test_duplicate_daily_input_rejected(self):
        other = self.data/"class4_20240401_TEST_copy_aice.nc"
        make_daily(other)
        result = self.run_range(continue_on_error=True)
        self.assertEqual(result.failed,1)
        self.assertEqual(result.completed,1)
        self.assertEqual(rows(result.coverage)[0]["status"],"failed")
        self.assertIn("same date",rows(result.coverage)[0]["message"])

    def test_cli_period(self):
        rc = main(["--config",str(self.cfg),"--start","2024-04","--end","2024-04",
                   "--zone","ARC","--leadtype","both","--output-format","classic","--chunk-size","2","--output-dir",str(self.root/"cli")])
        self.assertEqual(rc,0)
        self.assertTrue((self.root/"cli"/"TEST"/"ARC"/"monthly_scores_2024-04_2024-04.csv").is_file())


if __name__ == "__main__":
    unittest.main()
