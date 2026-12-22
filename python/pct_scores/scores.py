"""Accumulation of sufficient statistics; all ratios are calculated afterwards."""

from dataclasses import dataclass

import numpy as np



def valid_concentration(value):
    """CLASS4 concentrations are fractions; reject missing/invalid values."""
    value = np.asarray(value)
    return np.isfinite(value) & (value >= 0) & (value <= 1)


def divide(numerator, denominator):
    """A score with a zero denominator is undefined, not zero."""
    numerator, denominator = np.broadcast_arrays(numerator, denominator)
    result = np.full(numerator.shape, np.nan, dtype=np.float64)
    np.divide(numerator, denominator, out=result, where=denominator > 0)
    return result


@dataclass
class Totals:
    """Raw additive quantities; the last dimension may represent grid cells."""

    count: np.ndarray
    error: np.ndarray
    square: np.ndarray
    hit_ice: np.ndarray
    miss: np.ndarray
    false_alarm: np.ndarray
    hit_water: np.ndarray

    @classmethod
    def zeros(cls, shape, *, count_dtype=np.int64):
        return cls(
            np.zeros(shape, count_dtype),
            np.zeros(shape, np.float64),
            np.zeros(shape, np.float64),
            *(np.zeros(shape, count_dtype) for _ in range(4)),
        )

    def widen_counts(self):
        """Promote compact counters before an input could overflow int32."""
        for name in ("count", "hit_ice", "miss", "false_alarm", "hit_water"):
            setattr(self, name, getattr(self, name).astype(np.int64, copy=False))

    def lead(self, index):
        """One lead, as views of existing accumulators."""
        return Totals(*(getattr(self, name)[index] for name in self.__dataclass_fields__))

    def add(self, other):
        for name in self.__dataclass_fields__:
            getattr(self, name)[:] += getattr(other, name)

    def reduce(self, axis):
        return Totals(*(getattr(self, name).sum(axis=axis)
                        for name in self.__dataclass_fields__))

    def accumulate(self, lead, cells, observed, predicted, threshold):
        """Bin one valid model/observation pair in exactly one category.

        cells contains flattened (y,x) grid indices; -1 means outside.
        One independent accumulation is performed per forecast lead. Return
        raw regional sums for this block, so daily regional metrics need no
        duplicate grid-sized accumulator.
        """
        cells = np.asarray(cells)
        observed = np.asarray(observed, dtype=np.float64)
        predicted = np.asarray(predicted, dtype=np.float64)
        n = self.count.shape[-1]
        if cells.shape != observed.shape or observed.shape != predicted.shape:
            raise ValueError("Cell, observation and prediction arrays must match")
        eligible = ((cells >= 0) & (cells < n) &
                    valid_concentration(observed) & valid_concentration(predicted))
        c = cells[eligible].astype(np.intp, copy=False)
        if not len(c):
            return (0, 0., 0., 0, 0, 0, 0)
        obs, pred = observed[eligible], predicted[eligible]
        error = pred - obs
        square = error * error
        # Fortran uses REAL(KIND=4) for concentrations and the threshold.
        # Compare at that precision so e.g. a stored 0.2 is not counted as > 0.2.
        ice_obs = obs.astype(np.float32) > np.float32(threshold)
        ice_pred = pred.astype(np.float32) > np.float32(threshold)
        self.count[lead] += np.bincount(c, minlength=n)
        self.error[lead] += np.bincount(c, weights=error, minlength=n)
        self.square[lead] += np.bincount(c, weights=square, minlength=n)
        regional_counts = []
        for array, condition in (
            (self.hit_ice, ice_obs & ice_pred),
            (self.miss, ice_obs & ~ice_pred),
            (self.false_alarm, ~ice_obs & ice_pred),
            (self.hit_water, ~ice_obs & ~ice_pred),
        ):
            array[lead] += np.bincount(c[condition], minlength=n)
            regional_counts.append(int(np.count_nonzero(condition)))
        return (len(c), float(error.sum()), float(square.sum()), *regional_counts)

    def add_summary(self, lead, values):
        """Accumulate the regional sufficient statistics returned by accumulate."""
        for name, value in zip(self.__dataclass_fields__, values):
            getattr(self, name)[lead] += value

    def metrics(self):
        h, m, f, w = self.hit_ice, self.miss, self.false_alarm, self.hit_water
        return {
            "mean_diff": divide(self.error, self.count),
            "rms_diff": np.sqrt(divide(self.square, self.count)),
            "sum": self.count,
            "PCI": divide(h, h + m),
            "PCW": divide(w, f + w),
            "PCT": divide(h + w, h + m + f + w),
            "BIAS": divide(h + f, h + m),
            "Hitice": h,
            "Miss": m,
            "FalseAlarm": f,
            "Hitwater": w,
        }
