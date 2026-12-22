"""Classic NetCDF decoding without the native NetCDF/HDF5 bindings."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import netcdf_file

from pct_scores.io import open_input, read
from pct_scores.pipeline import probe_output


class NetCDFTests(unittest.TestCase):
    def test_packed_classic_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"packed.nc"
            with netcdf_file(path, "w", version=2) as ds:
                ds.createDimension("n", 4)
                v = ds.createVariable("packed", "h", ("n",))
                v._Unsigned = "true"
                v._FillValue = np.int16(-99)
                v.valid_range = np.array([0, -2], dtype=np.int16)
                v.scale_factor = np.float32(.5)
                v.add_offset = np.float32(1)
                v[:] = [2, -2, -99, -1]
                plain = ds.createVariable("plain", "f", ("n",))
                plain[:] = [0, 1, np.float32(9.96921e36), 2]
            with patch("pct_scores.io._netcdf4_dataset",
                       side_effect=AssertionError("unexpected native library import")):
                with open_input(path) as ds:
                    np.testing.assert_allclose(read(ds.variables["packed"]),
                                               [2, 32768, np.nan, np.nan])
                    np.testing.assert_allclose(read(ds.variables["plain"]),
                                               [0, 1, np.nan, 2])

    def test_preflight_reports_backend_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch("pct_scores.io._netcdf4_dataset", side_effect=OSError("test HDF error")):
                with self.assertRaisesRegex(OSError, "output preflight.*netcdf4.*test HDF error"):
                    probe_output(Path(tmp), "netcdf4")
            self.assertFalse(list(Path(tmp).iterdir()))


if __name__ == "__main__":
    unittest.main()
