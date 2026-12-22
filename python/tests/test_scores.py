import unittest

import numpy as np

from pct_scores.scores import Totals


class TestScores(unittest.TestCase):
    def test_contingency_and_continuous_scores(self):
        totals = Totals.zeros((1, 2))
        totals.accumulate(0, np.zeros(5, dtype=int),
                          np.array([.5, .5, .1, .1, .3]),
                          np.array([.6, .1, .6, .1, np.nan]), .2)
        m = totals.metrics()
        for name in ("Hitice", "Miss", "FalseAlarm", "Hitwater"):
            self.assertEqual(m[name][0, 0], 1)
        self.assertEqual(m["sum"][0, 0], 4)
        self.assertAlmostEqual(m["mean_diff"][0, 0], .05)
        self.assertAlmostEqual(m["rms_diff"][0, 0], np.sqrt(.42/4))
        for name in ("PCI", "PCT", "PCW"):
            self.assertAlmostEqual(m[name][0, 0], .5)
            self.assertTrue(np.isnan(m[name][0, 1]))
        self.assertEqual(m["BIAS"][0, 0], 1)

    def test_leads_independent_and_exact_threshold(self):
        totals = Totals.zeros((2, 1))
        totals.accumulate(0, np.array([0]), np.array([.5]), np.array([.6]), .2)
        totals.accumulate(1, np.array([0]), np.array([.5]), np.array([.2], np.float32), .2)
        self.assertEqual(totals.hit_ice[:, 0].tolist(), [1, 0])
        self.assertEqual(totals.miss[:, 0].tolist(), [0, 1])

    def test_compact_counters_widen_without_losing_values(self):
        t = Totals.zeros((2, 1), count_dtype=np.int32)
        t.count[0, 0] = np.iinfo(np.int32).max
        t.hit_ice[0, 0] = t.count[0, 0]
        t.widen_counts()
        t.accumulate(0, np.array([0]), np.array([.5]), np.array([.6]), .2)
        self.assertEqual(t.count.dtype, np.int64)
        self.assertEqual(t.count[0, 0], 2147483648)
        self.assertEqual(t.hit_ice[0, 0], 2147483648)
        self.assertEqual(t.lead(0).metrics()["PCT"][0], 1)

    def test_weighted_reduction_and_zero_error(self):
        t = Totals.zeros((1, 2))
        t.accumulate(0, np.array([0, 0, 0, 1, -1]),
                     np.array([.5, .5, .5, .5, .5]),
                     np.array([.5, .5, .5, 0., 1.]), .2)
        m = t.metrics()
        self.assertEqual(m["mean_diff"][0, 0], 0)
        self.assertEqual(m["rms_diff"][0, 0], 0)
        self.assertEqual(t.reduce(axis=-1).metrics()["PCT"][0], .75)
        self.assertEqual(t.reduce(axis=-1).metrics()["mean_diff"][0], -.125)


if __name__ == "__main__":
    unittest.main()
