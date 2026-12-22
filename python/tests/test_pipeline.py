import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file

from pct_scores.io import RunConfig, load_daily, open_input, read, read_namelist, read_config, time_seconds
from pct_scores.pipeline import run


def make_mask(path):
    with netcdf_file(path, "w") as ds:
        ds.createDimension("y", 7)
        ds.createDimension("x", 7)
        ds.createDimension("record", 1)
        lon, lat = np.meshgrid(np.arange(-3, 4), np.arange(60, 67))
        ds.createVariable("longitude", "f", ("y", "x"))[:] = lon
        ds.createVariable("latitude", "f", ("y", "x"))[:] = lat
        ds.createVariable("mask", "i", ("record", "y", "x"))[:] = 1
        ds.createVariable("x", "f", ("x",))[:] = np.arange(7)
        ds.createVariable("y", "f", ("y",))[:] = np.arange(7)


def make_daily(path, day=0, *, old_names=False):
    with netcdf_file(path, "w") as ds:
        for name, length in (("profile", 7), ("var", 1), ("depth", 1), ("leadtime", 2)):
            ds.createDimension(name, length)
        ds.createVariable("longitude", "f", ("profile",))[:] = 0.
        ds.createVariable("latitude", "f", ("profile",))[:] = 63.
        t = ds.createVariable("obs_time", "d", ("profile",))
        t.units = "days since 2024-04-01 00:00:00"
        t[:] = day
        dims = ("profile", "var", "depth")
        for name, values in (
            ("observation", [.5, .5, .18, .18, .5, .1, .6]),
            ("best_estimate", [.6, .1, .6, .1, 1e35, .9, .8]),
            ("QC02", [0, 0, 0, 0, 0, 0, 1]),
            ("QC07", [0, 0, 0, 0, 0, 0, 0]),
        ):
            v = ds.createVariable(name, "f", dims)
            v._FillValue = np.float32(1e35)
            v[:] = np.array(values).reshape(7, 1, 1)
        for key, values in (
            (("forecast" if old_names else "fcst"),
             [[.6,.1,.6,.1,1e35,.9,.8], [.1,.1,.1,.1,1e35,.9,.8]]),
            (("persistence" if old_names else "pers"),
             [[.5,.5,.18,.18,1e35,.1,.6], [.5,.5,.18,.18,1e35,.1,.6]]),
        ):
            v = ds.createVariable(key, "f", ("profile", "var", "leadtime", "depth"))
            v._FillValue = np.float32(1e35)
            v[:] = np.array(values).T[:,None,:,None]


class TestPipeline(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.mask = self.root / "mask.nc"
        make_mask(self.mask)
        self.files = [self.root / f"class4_2024040{i+1}_TEST_aice.nc" for i in range(2)]
        for i, file in enumerate(self.files):
            make_daily(file, i, old_names=bool(i))
        self.cfg = RunConfig(self.files, "TEST", self.root, self.root / "out", .2, .15, 2, "2024_04")

    def tearDown(self):
        self.tmp.cleanup()

    def test_leadtime_end_to_end(self):
        paths = run(self.cfg, "ARC", ("fcst", "pers"), mask_path=self.mask)
        self.assertEqual(len(paths), 3)
        best, fcst, pers = paths
        self.assertIn("2024-04-01_2024-04-02", best.name)
        with open_input(fcst) as ds:
            self.assertEqual(ds.variables["PCI"].dimensions, ("z", "y", "x"))
            np.testing.assert_allclose(read(ds.variables["PCT"])[:,3,3], [.5, .5])
            np.testing.assert_array_equal(read(ds.variables["sum"])[:,3,3], [8, 8])
            np.testing.assert_array_equal(read(ds.variables["Hitice"])[:,3,3], [2,0])
            np.testing.assert_array_equal(read(ds.variables["Miss"])[:,3,3], [2,4])
            np.testing.assert_allclose(read(ds.variables["PCI_timeserie"]), [[.5,.5],[0.,0.]])
            np.testing.assert_allclose(read(ds.variables["PCW_timeserie"]), [[.5,.5],[1.,1.]])
            np.testing.assert_allclose(read(ds.variables["PCT_timeserie"]), [[.5,.5],[.5,.5]])
            np.testing.assert_allclose(read(ds.variables["BIAS_timeserie"]), [[1,1],[0,0]])
            self.assertTrue(np.isnan(read(ds.variables["PCI"])[0,0,0]))
        with open_input(best) as ds:
            self.assertEqual(read(ds.variables["sum"])[3,3], 8)
            self.assertEqual(read(ds.variables["box"])[3,3], 13)
            self.assertEqual(read(ds.variables["indice"])[3,3], 25)
        with open_input(pers) as ds:
            np.testing.assert_allclose(read(ds.variables["PCT"])[:,3,3], [1,1])
            np.testing.assert_allclose(read(ds.variables["rms_diff"])[:,3,3], [0,0])
        with self.assertRaises(FileExistsError):
            run(self.cfg, "ARC", ("fcst",), mask_path=self.mask)

    def test_legacy_modes(self):
        paths = run(self.cfg, "ARC", ("fcst", "pers"), mode="legacy-map",
                    nlead=2, mask_path=self.mask)
        self.assertEqual(len(paths), 2)
        with open_input(paths[0]) as ds:
            self.assertEqual(read(ds.variables["sum"])[0,3,3], 10)
            self.assertEqual(read(ds.variables["Canvas"])[3,3], 13)
        paths = run(self.cfg, "ARC", ("fcst", "pers"), mode="legacy-daily",
                    nlead=2, mask_path=self.mask)
        with open_input(paths[0]) as ds:
            self.assertEqual(ds.variables["nb_cumul"].dimensions, ("z","time","y","x"))
            np.testing.assert_array_equal(read(ds.variables["nb_cumul"])[:,:,3,3],
                                          np.full((2,2),4))
            np.testing.assert_array_equal(read(ds.variables["nb_cumul_best"])[:,3,3], [4,4])
            np.testing.assert_allclose(read(ds.variables["mean_diff_cumul_fcst"])[0,:,3,3],
                                       [.04,.04], atol=1e-6)
        with open_input(paths[1]) as ds:
            np.testing.assert_allclose(read(ds.variables["rms_diff_cumul_pers"])[:,:,3,3],
                                       np.zeros((2,2)))

    def test_config_namelist_time(self):
        n = self.root / "input.nml"
        n.write_text("&Liste_aice\nil_nbfile=2\ncl_conf='TEST'\n"
                     f"cl_path='{self.root}'\ncl_stats_dir='{self.cfg.output_dir}'\n"
                     "rl_seuil=2D-1\nrl_seuil2=0.15\nil_echeance=2\n/\n"
                     + "\n".join(str(p) for p in self.files))
        self.assertEqual(read_namelist(n).files, self.files)
        self.assertAlmostEqual(read_namelist(n).threshold, .2)
        c = self.root / "test.cfg"
        c.write_text("[PATH]\nmodel=TEST\n"
                     f"DIRDATA={self.root}\ncl_dirmask={self.root}\n"
                     f"cl_path={self.root}/%(model)s/Stats/\n"
                     "rl_seuil=.2\nrl_seuil2=.15\nil_echeances=2\n")
        self.assertEqual(read_config(c, 2024, 4).files, self.files)
        self.assertEqual(read_config(c, 2024, 4).output_dir, self.root/"TEST"/"Stats")
        self.assertEqual(time_seconds(2, None, "HYCOM"), 172800)
        self.assertEqual(time_seconds(1,"days since 1950-01-01","TEST"), 86400)
        d = load_daily(self.files[0], "TEST", ("fcst", "pers"))
        self.assertEqual(d.leads["fcst"].shape, (2,7))


if __name__ == "__main__":
    unittest.main()
