"""Run the three Fortran statistics workflows using the shared Python core."""

from contextlib import contextmanager, ExitStack
from pathlib import Path
import logging
import os
import tempfile

import numpy as np

from .grid import PolarGrid
from .io import Output, TIME_UNITS, date_label, open_class4, load_grid, resolve_output_format, open_input, read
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
def output_file(path, dims, attributes, overwrite, *, output_format="classic"):
    """Write a temporary file before publishing a completed result."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; use --overwrite to replace it")
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    os.close(fd)
    try:
        LOG.info("Writing %s (%s)", path, output_format)
        out = Output(tmp, dims, attributes, file_format=output_format)
        try:
            yield out
        finally:
            LOG.info("Closing output: %s", path)
            out.close()
        if path.exists() and not overwrite:
            raise FileExistsError(path)
        os.replace(tmp, path)
        LOG.info("Completed output: %s", path)
    except (OSError, RuntimeError, ValueError) as exc:
        raise OSError(f"{path}: {output_format} output failed: {exc}") from exc
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def probe_output(outdir, output_format):
    """Check that the chosen backend can write, close and reopen on this filesystem."""
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".output-check-", dir=outdir) as directory:
        path = Path(directory) / "check.nc"
        try:
            out = Output(path, {"n": 2}, {}, file_format=output_format)
            try:
                out.put("test", ("n",), [1., 2.])
            finally:
                out.close()
            with open_input(path) as ds:
                if not np.array_equal(read(ds.variables["test"]), [1., 2.]):
                    raise OSError("Output verification failed")
        except (OSError, RuntimeError, ValueError) as exc:
            raise OSError(f"NetCDF output preflight in {outdir} ({output_format}): {exc}") from exc
    LOG.info("NetCDF output preflight passed (%s)", output_format)


def grid_fields(out, data, grid, *, with_canvas=False):
    out.put("longitude", ("y", "x"), data.longitude, dtype="f8", units="degrees_east")
    out.put("latitude", ("y", "x"), data.latitude, dtype="f8", units="degrees_north")
    for name in ("x", "y"):
        value = getattr(data, name)
        if value is not None:
            v = out.put(name, ("y", "x"), value, units=getattr(data, name + "_units"))
            v.standard_name = f"projection_{name}_coordinate"
    if with_canvas:
        out.put("Canvas", ("y", "x"), grid.canvas, dtype="i4", fill=False)


def lead_fields(out, axis):
    """Retain the old z index, plus the real leadtime coordinate if present."""
    out.put("z", ("z",), np.arange(1, axis.length+1), dtype="i4", fill=False,
            description="One-based lead index")
    if axis.values is not None:
        v = out.put("leadtime", ("z",), axis.values, dtype="f8", units=axis.units,
                    description="Model forecast offset from the input CLASS4 file")
        if axis.units == "hours":
            v.standard_name = "forecast_period"


def create_metric(out, name, dims, *, timeseries=False, axis=None):
    key = name + ("_timeserie" if timeseries else "")
    v = out.create(key, dims, dtype="f8" if name in COUNT_FIELDS else "f4",
                   units="1", description=DESCRIPTIONS[name])
    coords = ["latitude", "longitude"] if "y" in dims and "x" in dims else []
    if "z" in dims and axis is not None and axis.values is not None:
        coords.insert(0, "leadtime")
    if coords:
        v.coordinates = " ".join(coords)
    return v


def metric_fields(out, metrics, dims, *, timeseries=False, axis=None):
    for name, value in metrics.items():
        v = create_metric(out, name, dims, timeseries=timeseries, axis=axis)
        out.write(v, value)


def expand_map(values, grid, wet_indices, *, fill):
    """Expand only one lead to the full output grid (land remains zero/NaN)."""
    full = np.full(grid.size, fill, dtype=values.dtype)
    full[wet_indices] = values
    return full.reshape(grid.shape)


def write_maps(out, totals, grid, wet_indices, *, best=False, axis=None):
    """Write maps one forecast lead at a time rather than making 3-D metric copies."""
    dims = ("y", "x") if best else ("z", "y", "x")
    variables = {name: create_metric(out, name, dims, axis=axis) for name in DESCRIPTIONS}
    for lead in range(totals.count.shape[0]):
        metrics = totals.lead(lead).metrics()
        for name, value in metrics.items():
            full = expand_map(value, grid, wet_indices, fill=0 if name in COUNT_FIELDS else np.nan)
            out.write(variables[name], full, slice(None) if best else lead)


def time_field(out, times, validity):
    v = out.put("time", ("time",), times, dtype="f8", units=TIME_UNITS,
                description="First observation inversion time of each input file")
    v.calendar = "standard"
    if np.isfinite(validity).any():
        v = out.put("validity_time", ("time",), validity, dtype="f8", units=TIME_UNITS,
                    description="Daily product validity from the CLASS4 global attribute")
        v.calendar = "standard"


def write_leadtime(path, data, grid, totals, daily, times, validity, attributes, overwrite,
                   *, best=False, axis=None, output_format="classic",
                   wet_indices=None, regional_only=False):
    ny, nx = grid.shape
    nlead = totals.count.shape[0]
    dims = {"time": len(times)}
    if not regional_only:
        dims.update({"y": ny, "x": nx})
    if not best:
        dims["z"] = nlead
    if wet_indices is None:
        wet_indices = np.arange(grid.size)
    with output_file(path, dims, attributes, overwrite, output_format=output_format) as out:
        if not regional_only:
            grid_fields(out, data, grid)
            write_maps(out, totals, grid, wet_indices, best=best, axis=axis)
        time_field(out, times, validity)
        # Domain averages are computed from raw paired samples, not from an
        # unweighted average of per-cell ratios.
        series = {key: np.stack([record[key] for record in daily], axis=1)
                  for key in DESCRIPTIONS}
        metric_fields(out, {key: value[0] if best else value for key, value in series.items()},
                      ("time",) if best else ("z", "time"), timeseries=True, axis=axis)
        if best and not regional_only:
            count = expand_map(totals.count[0], grid, wet_indices, fill=0)
            out.put("box", ("y", "x"), np.where(count > 0, grid.canvas, 0),
                    dtype="i4", fill=False)
            out.put("indice", ("y", "x"), np.arange(1, grid.size+1).reshape(grid.shape),
                    dtype="i4", fill=False)
        elif not best:
            lead_fields(out, axis)


def write_legacy_map(path, data, grid, totals, attributes, overwrite, axis, *,
                     output_format="classic", wet_indices=None):
    nlead = totals.count.shape[0]
    if wet_indices is None:
        wet_indices = np.arange(grid.size)
    with output_file(path, {"z": nlead, "y": grid.ny, "x": grid.nx},
                     attributes, overwrite, output_format=output_format) as out:
        grid_fields(out, data, grid, with_canvas=True)
        write_maps(out, totals, grid, wet_indices, axis=axis)
        lead_fields(out, axis)


class DailyWriter:
    """Stream daily sufficient statistics instead of keeping a month in RAM."""

    def __init__(self, out, data, grid, axis, kind):
        self.out, self.grid, self.kind = out, grid, kind
        grid_fields(out, data, grid)
        lead_fields(out, axis)
        self.time = out.create("time", ("time",), dtype="f8", units=TIME_UNITS,
                               description="First observation inversion time")
        self.time.calendar = "standard"
        self.validity_time = out.create("validity_time", ("time",), dtype="f8", units=TIME_UNITS,
                                        description="Daily CLASS4 product validity (when available)")
        self.validity_time.calendar = "standard"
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

    def append(self, index, time, validity_time, totals, best):
        self.out.write(self.time, time, index)
        self.out.write(self.validity_time, validity_time, index)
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
        nlead=None, include_open_water=False, workers=1, overwrite=False, chunk_size=50_000,
        output_format=None, regional_only=False):
    """Process daily CLASS4 data once, preserving independent lead statistics."""
    if regional_only and mode != "leadtime":
        raise ValueError("--regional-only is only available in leadtime mode")
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")
    if zone not in LATITUDE_LIMITS or mode not in ("leadtime", "legacy-map", "legacy-daily"):
        raise ValueError(f"Unknown zone or mode: {zone}, {mode}")
    if not 0 <= config.threshold <= 1 or not 0 <= config.selection_threshold <= 1:
        raise ValueError("Both concentration thresholds must be between zero and one")
    if not config.files:
        raise ValueError("No CLASS4 input files")
    if any(kind not in ("fcst", "pers") for kind in kinds) or len(set(kinds)) != len(kinds) or not kinds:
        raise ValueError("Choose fcst and/or pers")
    mask_path = Path(mask_path) if mask_path else config.mask_dir / f"Stereopolar_{zone}_msk.nc"
    LOG.info("Reading grid mask: %s", mask_path)
    data = load_grid(mask_path)
    LOG.info("Grid mask closed")
    grid = PolarGrid(data.longitude, data.latitude, data.mask, workers=workers)
    wet_indices = np.flatnonzero(grid.wet.ravel())
    # Legacy daily arrays retain their original full-grid indexing.
    # Monthly accumulators store only wet cells, or just a regional bin.
    compact = mode != "legacy-daily"
    accumulator_size = 1 if regional_only else (len(wet_indices) if compact else grid.size)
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
    output_format = resolve_output_format(output_format, mode=mode)
    probe_output(outdir, output_format)
    if regional_only:
        attributes["spatial_output"] = "regional time series only (no gridded maps)"
    LOG.info("Memory settings: %d profiles/block; %d accumulator cells (grid: %d)",
             chunk_size, accumulator_size, grid.size)
    times, validity, labels = [], [], []
    profile_budget = 0
    counts, axes = None, {}
    totals, series, writers = {}, {}, {}
    paths = []
    all_kinds = (*kinds,) if mode == "legacy-map" else ("best", *kinds)
    with ExitStack() as stack:
        for index, file in enumerate(config.files):
            LOG.info("[%d/%d] %s", index+1, len(config.files), file)
            try:
                with open_class4(file, config.model, kinds, require_time=mode != "legacy-map") as reader:
                    times.append(reader.time)
                    validity.append(reader.validity_time)
                    labels.append(reader.label_time)
                    profile_budget += reader.nobs
                    # A cell's count per lead cannot exceed all profiles read.
                    # Retain exact counts and promote if the rigorous bound
                    # exceeds the compact counter capacity.
                    count_dtype = np.int32 if profile_budget <= np.iinfo(np.int32).max else np.int64
                    actual = {kind: reader.axes[kind].length for kind in kinds}
                    actual["best"] = 1
                    if counts is None:
                        if reader.configuration:
                            attributes["first_input_configuration"] = str(reader.configuration)
                            if str(reader.configuration).upper() != config.model.upper():
                                LOG.warning("Input configuration attribute %s differs from requested model %s; retaining configured model",
                                            reader.configuration, config.model)
                        if reader.system:
                            attributes["first_input_system"] = str(reader.system)
                        requested = nlead if nlead is not None else (6 if mode.startswith("legacy") else None)
                        counts = {kind: (requested if requested is not None else actual[kind])
                                  for kind in kinds}
                        counts["best"] = 1
                        axes = {kind: reader.axes[kind].subset(counts[kind]) for kind in kinds}
                        if mode == "leadtime" and nlead is None and config.nlead is not None:
                            for kind in kinds:
                                if config.nlead != actual[kind]:
                                    LOG.warning("Configured %d leads but %s has %d; using file dimension",
                                                config.nlead, kind, actual[kind])
                        if mode != "legacy-daily":
                            totals = {kind: Totals.zeros((counts[kind], accumulator_size), count_dtype=count_dtype)
                                      for kind in all_kinds}
                            LOG.info("Monthly accumulator arrays: %.1f MiB",
                                     sum(a.nbytes for t in totals.values() for a in vars(t).values()) / 1024**2)
                            series = {kind: [] for kind in all_kinds}
                        else:
                            date = config.date or date_label(reader.label_time, legacy_offset=False)[:7].replace("-", "_")
                            paths = [outdir / (f"Stats_contable_{zone}_{config.model}_{date}_timeseries_aice_{kind}"
                                               f"_seuil_{config.threshold:.1f}.nc") for kind in kinds]
                            _check_targets(paths, overwrite)
                            for kind, path in zip(kinds, paths):
                                dims = {"z": counts[kind], "time": len(config.files), "y": grid.ny, "x": grid.nx}
                                out = stack.enter_context(output_file(path, dims, attributes, overwrite, output_format=output_format))
                                writers[kind] = DailyWriter(out, data, grid, axes[kind], kind)
                    else:
                        for kind in kinds:
                            if actual[kind] < counts[kind] or (nlead is None and mode == "leadtime" and actual[kind] != counts[kind]):
                                raise ValueError(f"Inconsistent lead-time dimension for {kind}: "
                                                 f"{actual[kind]} vs expected {counts[kind]}")
                            if not axes[kind].equivalent(reader.axes[kind].subset(counts[kind])):
                                raise ValueError(f"Inconsistent leadtime coordinate or units for {kind}")
                    if count_dtype == np.int64 and totals and totals[all_kinds[0]].count.dtype == np.int32:
                        for total in totals.values():
                            total.widen_counts()
                    raw = ({kind: Totals.zeros((counts[kind], grid.size), count_dtype=count_dtype) for kind in all_kinds}
                           if mode == "legacy-daily" else totals)
                    # In lead-time mode, retain only regional daily sums in
                    # addition to the accumulated monthly maps. This avoids
                    # a second grid-sized copy of all forecasting statistics.
                    summaries = {kind: Totals.zeros((counts[kind],)) for kind in all_kinds} if mode == "leadtime" else {}
                    eligible_count = matched_count = 0
                    for block in reader.blocks(chunk_size):
                        observations = reader.observations(block)
                        indices, cells = selected_cells(observations, grid, zone, config.selection_threshold, include_water)
                        eligible_count += len(indices)
                        matched = cells >= 0
                        matched_count += int(matched.sum())
                        if not matched.any():
                            continue
                        cells, indices = cells[matched], indices[matched]
                        if regional_only:
                            cells = np.zeros_like(cells)
                        elif compact:
                            cells = grid.canvas.ravel()[cells] - 1
                        obs = observations.observation[indices]
                        # Read only one prediction kind at a time, and only
                        # for blocks with at least one collocated observation.
                        for kind in all_kinds:
                            prediction = reader.prediction(kind, block, counts[kind])
                            for lead in range(counts[kind]):
                                summary = raw[kind].accumulate(lead, cells, obs, prediction[lead, indices], threshold)
                                if mode == "leadtime":
                                    summaries[kind].add_summary(lead, summary)
                            del prediction
                    nobs = reader.nobs
                    if mode == "leadtime":
                        for kind in all_kinds:
                            series[kind].append(summaries[kind].metrics())
                    elif mode == "legacy-daily":
                        for kind in kinds:
                            writers[kind].append(index, reader.time, reader.validity_time, raw[kind], raw["best"])
                        del raw
                    LOG.info("  Closing CLASS4 input")
                LOG.info("  %d total profiles; %d QC/latitude-selected; %d collocated (input closed)",
                         nobs, eligible_count, matched_count)
            except FileExistsError:
                raise
            except (OSError, ValueError, IndexError, KeyError, RuntimeError) as exc:
                raise ValueError(f"{file}: {exc}") from exc
        if mode == "legacy-daily":
            return paths

    LOG.info("All %d CLASS4 inputs closed; writing statistics", len(config.files))
    if mode == "leadtime":
        dates = [date_label(value, legacy_offset=False) for value in (labels[0], labels[-1])]
        prefix = f"Stats_contable_timeseries_{zone}_{dates[0]}_{dates[1]}_seuil{config.threshold:.2f}"
        paths = [outdir / f"{prefix}_{kind}.nc" for kind in all_kinds]
        _check_targets(paths, overwrite)
        for kind, path in zip(all_kinds, paths):
            write_leadtime(path, data, grid, totals.pop(kind), series.pop(kind), times, np.asarray(validity),
                           {**attributes, "prediction": kind}, overwrite, best=kind == "best",
                           axis=axes.get(kind), output_format=output_format,
                           wet_indices=wet_indices, regional_only=regional_only)
    else:
        date = config.date
        if not date:
            if np.isfinite(labels[0]):
                date = date_label(labels[0], legacy_offset=False)[:7].replace("-", "_")
            else:
                raise ValueError("legacy-map needs --date (YYYY_MM) if obs_time is missing")
        paths = [outdir / f"Stats_contable_{zone}_{config.model}_{date}_{'forecast' if kind == 'fcst' else 'pers'}_aice.nc"
                 for kind in kinds]
        _check_targets(paths, overwrite)
        for kind, path in zip(kinds, paths):
            write_legacy_map(path, data, grid, totals.pop(kind), {**attributes, "prediction": kind}, overwrite,
                             axes[kind], output_format=output_format, wet_indices=wet_indices)
    return paths
