"""Small files matching the ncdump headers of the operational CLASS4 data."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file

from pct_scores.__main__ import main
from pct_scores.io import RunConfig, attr, open_class4, open_input, read, time_seconds
from pct_scores.pipeline import run


def mask_file(path, south=False):
    with netcdf_file(path, "w") as ds:
        for dim, n in (("x", 5), ("y", 7), ("depth", 43)):
            ds.createDimension(dim, n)
        lon, lat = np.meshgrid(np.arange(-2, 3), np.arange(60, 67))
        if south:
            lat = -lat
        ds.createVariable("longitude", "d", ("y", "x"))[:] = lon
        ds.createVariable("latitude", "d", ("y", "x"))[:] = lat
        for name, a in (("x", lon*12.5), ("y", lat*12.5)):
            v = ds.createVariable(name, "f", ("y", "x"))
            v.units = "km"
            v[:] = a
        # The surface level is water; deeper levels are dry.
        m = ds.createVariable("mask", "i", ("depth", "y", "x"))
        m[:] = 0
        m[0] = 1


def class4_file(path, *, south=False, lead_offset=0):
    with netcdf_file(path, "w") as ds:
        for dim, n in (("numobs", 8), ("numvars", 1), ("numdeps", 1), ("numfcsts", 10)):
            ds.createDimension(dim, n)
        ds.configuration = "GIOPS"
        ds.system = "GLO12_ng"
        ds.validity_time = "2026-11-28 12:00:00"
        ds.createVariable("longitude", "f", ("numobs",))[:] = 0.
        ds.createVariable("latitude", "f", ("numobs",))[:] = -63. if south else 63.
        t = ds.createVariable("obs_time", "f", ("numobs",))
        t.units = "Seconds since 1950-01-01 00:00:00 utc"
        # Deliberately late inversion time: prefer validity_time for file names,
        # but preserve the first input observation time unchanged.
        t[:] = time_seconds(0, "seconds since 2026-11-28 18:00:00", "GLO12V4")
        lead = ds.createVariable("leadtime", "f", ("numfcsts",))
        lead.units = "Hours"
        lead[:] = np.arange(1,11)*24 + lead_offset
        dims = ("numobs", "numvars", "numdeps")
        for name, values in (("QC02", [0,0,0,0,0,1,0,0]),
                             ("QC07", [0,0,0,0,0,0,1,-99])):
            v = ds.createVariable(name, "h", dims)
            v._FillValue = np.int16(-99)
            v[:] = np.array(values).reshape(8,1,1)
        for name, values, missing in (
            ("observation", [.5,.5,.18,.18,99999,.5,.5,.5], 99999),
            ("best_estimate", [.6,.1,.6,.1,.5,.5,.5,.5], 9.96921e36),
        ):
            v = ds.createVariable(name, "f", dims)
            v._FillValue = np.float32(missing)
            v[:] = np.array(values).reshape(8,1,1)
        fd = ("numobs", "numvars", "numfcsts", "numdeps")
        for name in ("forecast", "persistence"):
            v = ds.createVariable(name, "f", fd)
            v._FillValue = np.float32(9.96921e36)
            values = np.tile(np.array([.6,.1,.6,.1,.5,.5,.5,.5])[:,None], (1,10))
            if name == "forecast":
                values[0,1] = .1
                values[1,2] = v._FillValue
            v[:] = values[:,None,:,None]


class OperationalSchema(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.mask = self.root / "Stereopolar_ARC_msk.nc"
        mask_file(self.mask)
        self.file = self.root / "class4_20261128_GLO12V4_orca12_aice.nc"
        class4_file(self.file)
        self.config = RunConfig([self.file], "GLO12V4", self.root, self.root/"out", .2,.15,10)

    def tearDown(self):
        self.temp.cleanup()

    def test_confirmed_schema_and_hours(self):
        with open_class4(self.file, "GLO12V4", ("fcst","pers")) as r:
            self.assertEqual(r.profile,"numobs")
            self.assertEqual(r.nobs,8)
            self.assertEqual(r.axes["fcst"].units,"hours")
            np.testing.assert_array_equal(r.axes["pers"].values, np.arange(1,11)*24)
            self.assertEqual(r.prediction("fcst",slice(0,2),3).shape,(3,2))
            self.assertTrue(np.isnan(r.observations(slice(4,5)).observation[0]))
            self.assertTrue(np.isnan(r.observations(slice(7,8)).qc07[0]))
        best, fcst, pers = run(self.config,"ARC",("fcst","pers"),chunk_size=3)
        self.assertIn("2026-11-28_2026-11-28", fcst.name)
        with open_input(fcst) as ds:
            self.assertEqual(ds.variables["leadtime"].dimensions, ("z",))
            self.assertEqual(attr(ds.variables["leadtime"], "units"),"hours")
            np.testing.assert_array_equal(read(ds.variables["leadtime"]), np.arange(1,11)*24)
            np.testing.assert_array_equal(read(ds.variables["sum_timeserie"])[:,0],
                                          [4,4,3,4,4,4,4,4,4,4])
            np.testing.assert_array_equal(read(ds.variables["Hitice_timeserie"])[:3,0], [1,0,1])
            self.assertEqual(attr(ds,"first_input_configuration"),"GIOPS")
            self.assertEqual(attr(ds,"model"),"GLO12V4")
            self.assertEqual(attr(ds.variables["x"],"units"),"km")
            self.assertEqual(float(read(ds.variables["validity_time"])[0]),
                             time_seconds(0,"seconds since 2026-11-28 12:00:00","GLO12V4"))
            self.assertGreater(float(read(ds.variables["time"])[0]),
                               float(read(ds.variables["validity_time"])[0]))
        with open_input(best) as ds:
            self.assertEqual(float(read(ds.variables["sum_timeserie"])[0]),4)
            self.assertEqual(ds.variables["longitude"].shape,(7,5))

    def test_chunk_invariance(self):
        paths1 = run(self.config,"ARC",("fcst",),chunk_size=100)
        with open_input(paths1[1]) as ds:
            values = {name:read(ds.variables[name]) for name in
                      ("sum","mean_diff","rms_diff","PCI","PCW","PCT","BIAS","sum_timeserie","PCT_timeserie")}
        paths2 = run(self.config,"ARC",("fcst",),chunk_size=1,overwrite=True)
        with open_input(paths2[1]) as ds:
            for name,val in values.items():
                np.testing.assert_allclose(read(ds.variables[name]),val,equal_nan=True)

    def test_compact_map_land_and_regional_output(self):
        with netcdf_file(self.mask, "a", mmap=False) as ds:
            ds.variables["mask"][0, 1:3, 1] = 0
        paths = run(self.config, "ARC", ("fcst", "pers"), chunk_size=2)
        saved = {}
        for path in paths:
            with open_input(path) as ds:
                saved[path.name] = {k: read(v) for k, v in ds.variables.items()
                                    if k.endswith("_timeserie")}
                m = read(ds.variables["sum"])
                pct = read(ds.variables["PCT"])
                self.assertTrue(np.all(m[..., 1:3, 1] == 0))
                self.assertTrue(np.isnan(pct[..., 1:3, 1]).all())
        cfg = RunConfig([self.file], "GLO12V4", self.root, self.root/"regional", .2,.15,10)
        for path in run(cfg, "ARC", ("fcst", "pers"), regional_only=True, chunk_size=3):
            with open_input(path) as ds:
                self.assertNotIn("longitude", ds.variables)
                for k, v in saved[path.name].items():
                    np.testing.assert_allclose(read(ds.variables[k]), v, equal_nan=True)

    def test_differing_lead_offsets_are_rejected(self):
        other = self.root/"other.nc"
        class4_file(other,lead_offset=12)
        cfg = RunConfig([self.file,other],"GLO12V4",self.root,self.root/"out",.2,.15,10)
        with self.assertRaisesRegex(ValueError,"Inconsistent leadtime coordinate"):
            run(cfg,"ARC",("fcst",),chunk_size=3)

    def test_single_file_cli_and_antarctic(self):
        mask = self.root/"Stereopolar_ANT_msk.nc"
        mask_file(mask,south=True)
        file = self.root/"south.nc"
        class4_file(file,south=True)
        config = self.root/"GLO12V4.cfg"
        config.write_text("[PATH]\nmodel=GLO12V4\nDIRDATA=/not/used\n"
                          f"cl_dirmask={self.root}\ncl_path={self.root/'out'}\n"
                          "rl_seuil=.2\nrl_seuil2=.15\nil_echeances=10\n")
        rc = main(["--config",str(config),"--input",str(file),"-z","ANT","-f","pers",
                   "--chunk-size","2","--nlead","4"])
        self.assertEqual(rc,0)
        out = list((self.root/"out").glob("*_pers.nc"))
        self.assertEqual(len(out),1)
        with open_input(out[0]) as ds:
            np.testing.assert_array_equal(read(ds.variables["leadtime"]),[24,48,72,96])


if __name__ == "__main__":
    unittest.main()
