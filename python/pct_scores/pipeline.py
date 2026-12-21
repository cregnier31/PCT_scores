"""Run the three Fortran statistics workflows using the shared Python core."""

from contextlib import contextmanager, ExitStack
from pathlib import Path
import logging
import os
import tempfile

import numpy as np

from .grid import PolarGrid
from .io import Output, TIME_UNITS, date_label, load_daily, load_grid
from .scores import Totals, valid_concentration

LOG = logging.getLogger(__name__)
LATITUDE_LIMITS = {"ARC": (45.0, 90.0), "ANT": (-77.0, -55.0)}
DESCRIPTIONS = {
    "mean_diff": "Mean model minus observation sea-ice concentration",
    "rms_diff": "Root mean square model minus observation sea-ice concentration",
    "sum": "Valid model-observation pairs",
    "PCI": "Proportion of observed ice correctly predicted",
    "PCW": "Proportion of observed water correctly predicted",
    "PCT": "Proportion of correctly classified pairs",
    "BIAS": "Frequency bias for ice occurrence (predicted / observed)",
    "Hitice": "Observed ice and predicted ice",
    "Miss": "Observed ice and predicted water",
    "FalseAlarm": "Observed water and predicted ice",
    "Hitwater": "Observed water and predicted water",
}
COUNT_FIELDS = {"sum", "Hitice", "Miss", "FalseAlarm", "Hitwater"}


@contextmanager
def output_file(path, dims, attributes, overwrite):
    """Write a temporary file before publishing a completed result."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; use --overwrite to replace it")
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    os.close(fd)
    try:
        out = Output(tmp, dims, attributes)
        try:
            yield out
        finally:
            out.close()
        if path.exists() and not overwrite:
            raise FileExistsError(path)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def grid_fields(out, data, grid, *, legacy=False, with_canvas=False):
    out.put("longitude", ("y", "x"), data.longitude, units="degrees_east")
    out.put("latitude", ("y", "x"), data.latitude, units="degrees_north")
    if legacy:
        for name in ("x", "y"):
            value = getattr(data, name)
            if value is not None:
                out.put(name, ("y", "x"), value)
    if with_canvas:
        out.put("Canvas", ("y", "x"), grid.canvas, dtype="i4", fill=False)


def metric_fields(out, metrics, dims, *, timeseries=False):
    for name, value in metrics.items():
        key = name + ("_timeserie" if timeseries else "")
        out.put(key, dims, value, dtype="f8" if name in COUNT_FIELDS else "f4",
                units="1", description=DESCRIPTIONS[name])


def time_field(out, times):
    v = out.put("time", ("time",), times, dtype="f8", units=TIME_UNITS)
    v.calendar = "standard"


def write_leadtime(path, data, grid, totals, daily, times, attributes, overwrite,
                   *, best=False):
    ny, nx = grid.shape
    nlead = totals.count.shape[0]
    dims = {"y": ny, "x": nx, "time": len(times)}
    if not best:
        dims["z"] = nlead
    with output_file(path, dims, attributes, overwrite) as out:
        grid_fields(out, data, grid)
        time_field(out, times)
        metrics = totals.metrics()
        metric_fields(out, {name: (value[0].reshape(grid.shape) if best else
                                   value.reshape(nlead, ny, nx))
                            for name, value in metrics.items()},
                      ("y", "x") if best else ("z", "y", "x"))
        # Domain averages are computed from raw paired samples, not from an
        # unweighted average of per-cell ratios.
        series = {key: np.stack([record[key] for record in daily], axis=1)
                  for key in metrics}
        metric_fields(out, {key: value[0] if best else value for key, value in series.items()},
                      ("time",) if best else ("z", "time"), timeseries=True)
        if best:
            out.put("box", ("y", "x"),
                    np.where(totals.count[0].reshape(grid.shape) > 0, grid.canvas, 0),
                    dtype="i4", fill=False)
            out.put("indice", ("y", "x"), np.arange(1, grid.size+1).reshape(grid.shape),
                    dtype="i4", fill=False)
        else:
            out.put("z", ("z",), np.arange(1, nlead+1), dtype="i4", fill=False,
                    description="One-based lead index (not necessarily days)")


def write_legacy_map(path, data, grid, totals, attributes, overwrite):
    nlead = totals.count.shape[0]
    with output_file(path, {"z": nlead, "y": grid.ny, "x": grid.nx},
                     attributes, overwrite) as out:
        grid_fields(out, data, grid, legacy=True, with_canvas=True)
        metric_fields(out, {key: value.reshape(nlead, *grid.shape)
                            for key, value in totals.metrics().items()}, ("z", "y", "x"))
        out.put("z", ("z",), np.arange(1, nlead+1), dtype="i4", fill=False)


class DailyWriter:
    """Stream daily sufficient statistics instead of keeping a month in RAM."""

    def __init__(self, out, data, grid, nlead, kind):
        self.out, self.grid, self.kind = out, grid, kind
        grid_fields(out, data, grid, legacy=True)
        out.put("z", ("z",), np.arange(1, nlead+1), dtype="i4", fill=False)
        self.time = out.create("time", ("time",), dtype="f8", units=TIME_UNITS)
        self.time.calendar = "standard"
        dims = ("z", "time", "y", "x")
        self.count = out.create("nb_cumul", dims, dtype="f8", description="Daily paired count")
        self.error = out.create("mean_diff_cumul_" + kind, dims, dtype="f8",
                                description="Daily sum of signed errors (not a mean)")
        self.square = out.create("rms_diff_cumul_" + kind, dims, dtype="f8",
                                 description="Daily sum of squared errors (not RMS)")
        if kind == "fcst":
            bd = ("time", "y", "x")
            self.best_count = out.create("nb_cumul_best", bd, dtype="f8")
            self.best_error = out.create("mean_diff_cumul_best", bd, dtype="f8",
                                         description="Daily sum of signed best-estimate errors")
            self.best_square = out.create("rms_diff_cumul_best", bd, dtype="f8",
                                          description="Daily sum of squared best-estimate errors")

    def append(self, index, time, totals, best):
        self.out.write(self.time, time, index)
        index4 = (slice(None), index, slice(None), slice(None))
        for v, a in ((self.count, totals.count), (self.error, totals.error),
                     (self.square, totals.square)):
            self.out.write(v, a.reshape(-1, *self.grid.shape), index4)
        if self.kind == "fcst":
            for v, a in ((self.best_count, best.count), (self.best_error, best.error),
                         (self.best_square, best.square)):
                self.out.write(v, a[0].reshape(self.grid.shape), index)


def selected_cells(daily, grid, zone, selection_threshold, include_water):
    lo, hi = LATITUDE_LIMITS[zone]
    keep = ((daily.latitude >= lo) & (daily.latitude <= hi) &
            (daily.qc02 == 0) & (daily.qc07 == 0) &
            valid_concentration(daily.observation))
    if not include_water:
        keep &= daily.observation.astype(np.float32) > np.float32(selection_threshold)
    indices = np.flatnonzero(keep)
    cells = grid.locate(daily.longitude[indices], daily.latitude[indices])
    return indices, cells


def _check_targets(paths, overwrite):
    if not overwrite:
        for path in paths:
            if path.exists():
                raise FileExistsError(f"{path} exists; use --overwrite")


def run(config, zone, kinds=("fcst",), *, mode="leadtime", mask_path=None,
        nlead=None, include_open_water=False, workers=1, overwrite=False):
    """Process daily CLASS4 data once, preserving independent lead statistics."""
    if zone not in LATITUDE_LIMITS or mode not in ("leadtime", "legacy-map", "legacy-daily"):
        raise ValueError(f"Unknown zone or mode: {zone}, {mode}")
    if not 0 <= config.threshold <= 1 or not 0 <= config.selection_threshold <= 1:
        raise ValueError("Both concentration thresholds must be between zero and one")
    if not config.files:
        raise ValueError("No CLASS4 input files")
    if any(kind not in ("fcst", "pers") for kind in kinds) or len(set(kinds)) != len(kinds) or not kinds:
        raise ValueError("Choose fcst and/or pers")
    mask_path = Path(mask_path) if mask_path else config.mask_dir / f"Stereopolar_{zone}_msk.nc"
    data = load_grid(mask_path)
    grid = PolarGrid(data.longitude, data.latitude, data.mask, workers=workers)
    threshold = config.selection_threshold if mode == "legacy-map" else config.threshold
    include_water = include_open_water or mode == "legacy-map"
    attributes = {
        "model": config.model,
        "zone": zone,
        "classification_threshold": float(threshold),
        "observation_selection_threshold": float(config.selection_threshold),
        "include_open_water": int(include_water),
        "source": "PCT_scores Python port; finite paired concentrations in [0,1]",
        "sample_selection": "QC02=0, QC07=0, zone latitude limits; "
                            + ("all valid concentrations" if include_water else
                               "observed concentration strictly above selection threshold"),
    }
    outdir = Path(config.output_dir)
    times = []
    counts = None
    totals, series, writers = {}, {}, {}
    paths = []
    all_kinds = ("best", *kinds)
    with ExitStack() as stack:
        for index, file in enumerate(config.files):
            LOG.info("[%d/%d] %s", index+1, len(config.files), file)
            try:
                daily = load_daily(file, config.model, kinds, require_time=mode != "legacy-map")
            except (OSError, ValueError, IndexError, KeyError) as exc:
                raise ValueError(f"{file}: {exc}") from exc
            times.append(daily.time)
            actual = {kind: daily.leads[kind].shape[0] for kind in kinds}
            actual["best"] = 1
            if counts is None:
                requested = nlead if nlead is not None else (6 if mode.startswith("legacy") else None)
                counts = {kind: (requested if requested is not None else actual[kind])
                          for kind in kinds}
                counts["best"] = 1
                if any(counts[kind] <= 0 or counts[kind] > actual[kind] for kind in kinds):
                    raise ValueError(f"{file}: requested lead count exceeds available leads {actual}")
                if mode == "leadtime" and nlead is None and config.nlead is not None:
                    for kind in kinds:
                        if config.nlead != actual[kind]:
                            LOG.warning("Configured %d leads but %s has %d; using file dimension",
                                        config.nlead, kind, actual[kind])
                if mode != "legacy-daily":
                    totals = {kind: Totals.zeros((counts[kind], grid.size)) for kind in all_kinds}
                    series = {kind: [] for kind in all_kinds}
                else:
                    date = config.date or date_label(daily.time)[:7].replace("-", "_")
                    paths = [outdir / (f"Stats_contable_{zone}_{config.model}_{date}_timeseries_aice_{kind}"
                                       f"_seuil_{config.threshold:.1f}.nc") for kind in kinds]
                    _check_targets(paths, overwrite)
                    for kind, path in zip(kinds, paths):
                        dims = {"z": counts[kind], "time": len(config.files), "y": grid.ny, "x": grid.nx}
                        out = stack.enter_context(output_file(path, dims, attributes, overwrite))
                        writers[kind] = DailyWriter(out, data, grid, counts[kind], kind)
            else:
                for kind in kinds:
                    if actual[kind] < counts[kind] or (nlead is None and mode == "leadtime" and actual[kind] != counts[kind]):
                        raise ValueError(f"{file}: inconsistent lead-time dimension for {kind}: "
                                         f"{actual[kind]} vs expected {counts[kind]}")
            indices, cells = selected_cells(daily, grid, zone, config.selection_threshold, include_water)
            obs = daily.observation[indices]
            LOG.info("  %d QC/latitude-selected profiles; %d collocated", len(indices), int((cells >= 0).sum()))
            raw = {}
            for kind in all_kinds:
                if mode == "legacy-map" and kind == "best":
                    continue
                daily_totals = Totals.zeros((counts[kind], grid.size))
                prediction = daily.best[None, :] if kind == "best" else daily.leads[kind]
                for lead in range(counts[kind]):
                    daily_totals.accumulate(lead, cells, obs, prediction[lead, indices], threshold)
                if mode == "legacy-daily":
                    raw[kind] = daily_totals
                else:
                    totals[kind].add(daily_totals)
                    if mode == "leadtime":
                        series[kind].append(daily_totals.reduce(axis=-1).metrics())
            if mode == "legacy-daily":
                for kind in kinds:
                    writers[kind].append(index, daily.time, raw[kind], raw["best"])
        if mode == "legacy-daily":
            return paths

    if mode == "leadtime":
        prefix = f"Stats_contable_timeseries_{zone}_{date_label(times[0])}_{date_label(times[-1])}_seuil{config.threshold:.2f}"
        paths = [outdir / f"{prefix}_{kind}.nc" for kind in all_kinds]
        _check_targets(paths, overwrite)
        for kind, path in zip(all_kinds, paths):
            write_leadtime(path, data, grid, totals[kind], series[kind], times,
                           {**attributes, "prediction": kind}, overwrite, best=kind == "best")
    else:
        date = config.date
        if not date:
            if np.isfinite(times[0]):
                date = date_label(times[0])[:7].replace("-", "_")
            else:
                raise ValueError("legacy-map needs --date (YYYY_MM) if obs_time is missing")
        paths = [outdir / f"Stats_contable_{zone}_{config.model}_{date}_{'forecast' if kind == 'fcst' else 'pers'}_aice.nc"
                 for kind in kinds]
        _check_targets(paths, overwrite)
        for kind, path in zip(kinds, paths):
            write_legacy_map(path, data, grid, totals[kind], {**attributes, "prediction": kind}, overwrite)
    return paths
