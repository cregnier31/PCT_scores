import unittest
import numpy as np

from pct_scores.grid import PolarGrid


class TestGrid(unittest.TestCase):
    def setUp(self):
        self.lon, self.lat = np.meshgrid(np.arange(-3, 4), np.arange(60, 67))
        self.mask = np.ones_like(self.lon)

    def test_exact_nodes_boundary_and_outside(self):
        g = PolarGrid(self.lon, self.lat, self.mask)
        found = g.locate(np.array([0., 0.2, 70., np.nan]), np.array([63., 63.1, 63., 63.]))
        np.testing.assert_array_equal(found, [24, 24, -1, -1])
        self.assertEqual(g.canvas[0, 0], 0)
        self.assertEqual(g.canvas[1, 1], 1)

    def test_land_fallback_and_all_land(self):
        mask = self.mask.copy()
        mask[2:5, 2:5] = 0
        g = PolarGrid(self.lon, self.lat, mask)
        found = g.locate([0.05], [63.05])[0]
        self.assertGreaterEqual(found, 0)
        self.assertTrue(g.wet.ravel()[found])
        dry = PolarGrid(self.lon, self.lat, np.zeros_like(mask))
        self.assertEqual(dry.locate([0.05], [63.05])[0], -1)

    def test_date_line(self):
        x, y = np.meshgrid(np.array([177., 178., 179., -180., -179., -178., -177.]),
                           np.arange(60, 67))
        g = PolarGrid(x, y, self.mask)
        np.testing.assert_array_equal(g.locate([179.9, -179.9, 0.], [63.1, 63.1, 63.1]),
                                      [24, 24, -1])

    def test_antarctic(self):
        g = PolarGrid(self.lon, -self.lat, self.mask)
        self.assertEqual(g.locate([0.1], [-63.1])[0], 24)


if __name__ == "__main__":
    unittest.main()
