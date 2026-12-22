"""Reusable, headless sea-ice verification time-series plotting helpers.

Refactored from timeseries_plot_aice.py (C. Szczypta, 2017).
The data are PCT_scores regional summaries; no gridded fields are loaded.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import date
import calendar

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.collections import PolyCollection
import numpy as np


METRICS = ("PCT", "PCI", "BIAS", "PCW", "RMSD")
METRIC_NAMES = {
    "PCT": "Overall correct classification (PCT)",
    "PCI": "Correct ice classification (PCI)",
    "PCW": "Correct water classification (PCW)",
    "BIAS": "Ice frequency bias (BIAS)",
    "RMSD": "Concentration RMSD and mean difference",
    "MD": "Mean concentration difference",
}
PREDICTION_NAMES = {"fcst": "Forecast", "pers": "Persistence", "best": "Best estimate"}
ZONES = {"ARC": "Arctic", "ANT": "Antarctic"}
VALUE_FIELDS = ("PCT", "PCI", "PCW", "BIAS", "rms_diff", "mean_diff", "sum")


@dataclass(frozen=True)
class SeriesKey:
    model: str
    zone: str
    prediction: str
    lead_index: int | None
    leadtime: float | None
    leadtime_units: str

    @property
    def lead_label(self):
        if self.lead_index is None:
            return ""
        if self.leadtime is None:
            return f"Lead {self.lead_index}"
        unit = "h" if self.leadtime_units == "hours" else self.leadtime_units
        return f"{self.leadtime:g} {unit}".strip() if unit else f"Lead {self.lead_index} (offset {self.leadtime:g})"

    @property
    def label(self):
        head = f"{self.model} · {PREDICTION_NAMES[self.prediction]}"
        return f"{head} · {self.lead_label}" if self.lead_index is not None else head


@dataclass
class Series:
    key: SeriesKey
    dates: np.ndarray
    values: dict[str, np.ndarray]


def calendar_dates(start, end, frequency):
    """Complete time axis, ensuring absent observations are gaps rather than bridges."""
    if frequency == "daily":
        return np.arange(np.datetime64(start), np.datetime64(end) + np.timedelta64(1, "D"),
                         dtype="datetime64[D]")
    if frequency == "monthly":
        first, last = np.datetime64(start, "M"), np.datetime64(end, "M")
        return np.arange(first, last + np.timedelta64(1, "M"), dtype="datetime64[M]").astype("datetime64[D]")
    raise ValueError(f"Unknown frequency {frequency!r}")


def align_series(key, rows, dates):
    """Reindex a date->row mapping; missing scores remain NaN, including zeros vs blanks."""
    values = {name: np.full(len(dates), np.nan) for name in VALUE_FIELDS}
    for i, t in enumerate(dates):
        row = rows.get(date.fromisoformat(str(t)))
        if row is not None:
            for name in VALUE_FIELDS:
                values[name][i] = row[name]
    return Series(key, dates, values)


def median_smooth(values, window):
    """Centered calendar-period median; retain missing periods and valid zero scores.

    Even windows use one more period before than after the center. Edges
    use available values, and missing centers are never interpolated.
    """
    if window < 1:
        raise ValueError("Smoothing window must be positive")
    a = np.asarray(values, dtype=float)
    if window == 1:
        return a.copy()
    result = np.full(a.shape, np.nan)
    left, right = window // 2, (window - 1) // 2
    for i in np.flatnonzero(np.isfinite(a)):
        section = a[max(0, i-left):min(len(a), i+right+1)]
        result[i] = np.median(section[np.isfinite(section)])
    return result


def _colors(series):
    """Use original forecast/persistence/best colors for a single model."""
    models = {s.key.model for s in series}
    if len(models) == 1 and len({s.key.prediction for s in series}) == len(series):
        palette = {"fcst": "#C92835", "pers": "#2368B2", "best": "#202833"}
        return [palette[s.key.prediction] for s in series]
    palette = plt.get_cmap("tab20")
    return [palette(i % 20) for i in range(len(series))]


def plot_metric(ax, series, metric, frequency, window=1, show_counts=True):
    """One metric panel. BIAS is frequency bias; dashed RMSD companion is MD."""
    if not series:
        raise ValueError("At least one score series is required")
    if metric not in METRIC_NAMES:
        raise ValueError(f"Unknown metric {metric}")
    colors = _colors(series)
    handles = []
    for s, color in zip(series, colors):
        field = "rms_diff" if metric == "RMSD" else "mean_diff" if metric == "MD" else metric
        line, = ax.plot(s.dates, median_smooth(s.values[field], window),
                        color=color, linewidth=1.35, label=s.key.label,
                        marker="o" if frequency == "monthly" else None,
                        markersize=3 if frequency == "monthly" else 0)
        handles.append(line)
        if metric == "RMSD":
            ax.plot(s.dates, median_smooth(s.values["mean_diff"], window),
                    color=color, linestyle="--", linewidth=1.1)
    if metric in ("PCT", "PCI", "PCW"):
        ax.set_ylim(0, 1.02)
        ax.set_ylabel("Fraction")
    elif metric == "BIAS":
        ax.axhline(1, color="#666666", lw=.9, ls=":")
        ax.set_ylim(bottom=0)
        ax.set_ylabel("Ratio")
    elif metric in ("RMSD", "MD"):
        ax.axhline(0, color="#666666", lw=.8, ls=":")
        ax.set_ylabel("Concentration fraction")
    ax.set_title(METRIC_NAMES[metric], loc="left", fontsize=11, fontweight="semibold")
    ax.grid(True, color="#dce1e6", linestyle="--", linewidth=.55, alpha=.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)
    locator = mdates.AutoDateLocator(minticks=4, maxticks=12)
    ax.xaxis.set_major_locator(locator)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))

    if show_counts:
        # Counts can differ by prediction/lead; show only the explicitly named
        # first series, never implying identical denominators across curves.
        source = series[0]
        secondary = ax.twinx()
        # One vectorized polygon collection instead of thousands of individual
        # Rectangle artists, fast enough for multi-year daily plots.
        x = mdates.date2num(source.dates)
        y = source.values["sum"]
        if frequency == "monthly":
            widths = np.array([calendar.monthrange(t.astype(object).year, t.astype(object).month)[1] * .8
                               for t in source.dates])
            left, right = x, x + widths
        else:
            left, right = x - .425, x + .425
        valid = np.isfinite(y) & (y >= 0)
        left, right, y = left[valid], right[valid], y[valid]
        zero = np.zeros_like(y)
        vertices = np.stack((np.column_stack((left, zero)),
                             np.column_stack((left, y)),
                             np.column_stack((right, y)),
                             np.column_stack((right, zero))), axis=1)
        secondary.add_collection(PolyCollection(vertices, facecolor="#9CA3AF",
                                                alpha=.20, edgecolor="none"))
        secondary.set_ylim(0, max(1., float(np.max(y, initial=0.)) * 1.05))
        secondary.set_ylabel(f"Valid pairs\n{source.key.label}", fontsize=8, color="#6B7280")
        secondary.tick_params(axis="y", labelsize=8, colors="#6B7280")
        secondary.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
        secondary.spines[["top", "left"]].set_visible(False)
        secondary.spines["right"].set_color("#C6CBD3")
        # Draw score curves in front of the count bars.
        ax.set_zorder(secondary.get_zorder() + 1)
        ax.patch.set_visible(False)

    if metric == "RMSD":
        style_handles = [Line2D([0], [0], color="#444444", lw=1.3, label="RMSD"),
                         Line2D([0], [0], color="#444444", lw=1.1, ls="--", label="Mean difference")]
        ax.legend(handles=style_handles, loc="upper right", fontsize=8, framealpha=.90)
    return handles


def make_figure(series, metrics, *, frequency, start, end, lead_title, window=1,
                show_counts=True):
    """A single panel or a strictly aligned multi-panel score figure."""
    n = len(metrics)
    if not n:
        raise ValueError("Select at least one metric")
    height = 4.9 if n == 1 else 2.45*n + 1.5
    fig, axes = plt.subplots(n, 1, sharex=True, squeeze=False, figsize=(13.2, height))
    axes = axes[:, 0]
    subtitle = f"{frequency.capitalize()} scores"
    if window > 1:
        subtitle += f" · {window}-period centered median"
    fig.suptitle(f"{ZONES.get(series[0].key.zone, series[0].key.zone)} · Sea-ice concentration · {lead_title}\n{subtitle}",
                 fontsize=14, fontweight="semibold", y=.98)
    handles = []
    for ax, metric in zip(axes, metrics):
        handles = plot_metric(ax, series, metric, frequency, window, show_counts)
    # A figure-level legend in an explicitly reserved bottom strip avoids
    # clipping and leaves the RMSD/mean-difference style legend in its panel.
    nch = min(4, len(handles))
    nrows = (len(handles) + nch - 1) // nch
    bottom = (.60 + .25*nrows) / height
    fig.subplots_adjust(left=.085, right=.865 if show_counts else .97,
                        bottom=bottom, top=1 - 1.02/height, hspace=.27)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .012),
               ncol=nch, fontsize=9, frameon=False)
    if frequency == "monthly":
        last = date(end.year, end.month, calendar.monthrange(end.year, end.month)[1])
    else:
        last = end
    left, right = np.datetime64(start), np.datetime64(last) + np.timedelta64(1, "D")
    axes[-1].set_xlim(left, right)
    return fig
