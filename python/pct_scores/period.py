"""Resumable monthly CLASS4 processing and regional period summaries."""

from dataclasses import dataclass, replace
from datetime import date
from pathlib import Path
import calendar
import csv
import json
import logging
import os
import re
import tempfile

import numpy as np

from .io import attr, date_label, open_input, read, read_config
from .pipeline import run

LOG = logging.getLogger(__name__)
METRICS = ("sum", "mean_diff", "rms_diff", "PCI", "PCW", "PCT", "BIAS",
           "Hitice", "Miss", "FalseAlarm", "Hitwater")
COUNT_NAMES = ("Hitice", "Miss", "FalseAlarm", "Hitwater")
BASE_COLUMNS = ("model", "zone", "month", "prediction", "lead_index", "leadtime", "leadtime_units")
DAILY_COLUMNS = BASE_COLUMNS + ("source_date", "validity_date") + METRICS
MONTHLY_COLUMNS = BASE_COLUMNS + ("files_used", "expected_days", "coverage_fraction") + METRICS
COVERAGE_COLUMNS = ("model", "zone", "month", "status", "files_found", "expected_days",
                    "coverage_fraction", "missing_dates", "message")


def parse_month(value):
    """Parse the YYYY-MM inclusive month boundary."""
    match = re.fullmatch(r"(\d{4})-(\d{2})", value)
    if not match:
        raise ValueError(f"{value!r} must use YYYY-MM (e.g. 2024-01)")
    y, m = map(int, match.groups())
    date(y, m, 1)
    return y, m


def months_inclusive(start, end):
    y, m = parse_month(start)
    last = parse_month(end)
    if (y, m) > last:
        raise ValueError("Period start must not be after end")
    while (y, m) <= last:
        yield y, m
        if m == 12:
            y, m = y + 1, 1
        else:
            m += 1


def input_dates(files, year, month):
    """Reject duplicate daily products so they cannot double-weight the scores."""
    result = []
    for path in files:
        found = re.match(r"class4_(\d{4})(\d{2})(\d{2})", path.name)
        if not found:
            raise ValueError(f"Cannot determine date from {path.name}")
        d = date(*map(int, found.groups()))
        if (d.year, d.month) != (year, month):
            raise ValueError(f"{path.name} is outside {year:04d}-{month:02d}")
        result.append(d.isoformat())
    if len(set(result)) != len(result):
        raise ValueError(f"Multiple CLASS4 inputs have the same date in {year:04d}-{month:02d}; "
                         "choose a single product per day before processing")
    return result


def file_identity(path):
    path = Path(path).resolve()
    st = path.stat()
    return {"path": str(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def signature(config, zone, kinds, mask, nlead, include_open_water, regional_only=False):
    """Do not reuse results if the inputs or scoring options have changed."""
    return {
        "schema_version": 1,
        "model": config.model, "zone": zone, "kinds": list(kinds),
        "threshold": config.threshold, "selection_threshold": config.selection_threshold,
        "nlead": nlead, "include_open_water": include_open_water,
        "inputs": [file_identity(p) for p in config.files],
        "mask": file_identity(mask),
        **({"regional_only": True} if regional_only else {}),
    }


def atomic_text(path, write):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix="." + path.name + ".", dir=path.parent, text=True)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as stream:
            write(stream)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def write_csv(path, columns, rows):
    def writer(stream):
        w = csv.DictWriter(stream, fieldnames=columns)
        w.writeheader()
        for row in rows:
            w.writerow({k: ("" if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v)
                        for k, v in row.items()})
    atomic_text(path, writer)


def _ratio(num, den):
    return float(num / den) if den > 0 else np.nan


def score_rows(path, *, model, zone, month, kind, dates, expected_days):
    """Read only the small regional time-series variables, not the maps.

    Sum contingency counts and weight errors by valid-pair counts rather
    than taking an unweighted mean of daily score ratios.
    """
    with open_input(path) as ds:
        values = {name: np.atleast_2d(read(ds.variables[name + "_timeserie"]))
                  for name in METRICS}
        shape = values["sum"].shape
        if shape[1] != len(dates) or any(v.shape != shape for v in values.values()):
            raise ValueError(f"{path}: inconsistent time-series dimensions")
        if "leadtime" in ds.variables:
            leads = read(ds.variables["leadtime"])
            units = attr(ds.variables["leadtime"], "units", "")
            if leads.shape != (shape[0],):
                raise ValueError(f"{path}: inconsistent leadtime shape")
        else:
            leads = np.full(shape[0], np.nan)
            units = ""
        if "validity_time" in ds.variables:
            t = read(ds.variables["validity_time"])
        else:
            t = np.full(len(dates), np.nan)
        if t.shape != (len(dates),):
            raise ValueError(f"{path}: inconsistent validity_time shape")

    daily, monthly = [], []
    for i in range(shape[0]):
        meta = {"model": model, "zone": zone, "month": month, "prediction": kind,
                "lead_index": "" if kind == "best" else i+1,
                "leadtime": leads[i], "leadtime_units": units}
        for j, d in enumerate(dates):
            daily.append({**meta, "source_date": d,
                          "validity_date": date_label(t[j], legacy_offset=False) if np.isfinite(t[j]) else "",
                          **{k: float(v[i,j]) for k,v in values.items()}})
        n = values["sum"][i]
        if np.any(~np.isfinite(n)) or np.any(n < 0):
            raise ValueError(f"{path}: invalid paired counts")
        paired = n > 0
        total = float(n.sum())
        mean = values["mean_diff"][i, paired]
        rms = values["rms_diff"][i, paired]
        if not np.isfinite(mean).all() or not np.isfinite(rms).all():
            raise ValueError(f"{path}: missing error scores with nonzero sample counts")
        h, m, f, w = (float(values[k][i].sum()) for k in COUNT_NAMES)
        if not np.isclose(total, h+m+f+w, rtol=0, atol=1e-6):
            raise ValueError(f"{path}: contingency totals do not equal paired counts")
        monthly.append({
            **meta, "files_used": len(dates), "expected_days": expected_days,
            "coverage_fraction": len(dates)/expected_days, "sum": total,
            "mean_diff": _ratio(np.dot(n[paired], mean), total),
            "rms_diff": np.sqrt(_ratio(np.dot(n[paired], rms*rms), total)),
            "PCI": _ratio(h, h+m), "PCW": _ratio(w, f+w),
            "PCT": _ratio(h+w, total), "BIAS": _ratio(h+f, h+m),
            "Hitice": h, "Miss": m, "FalseAlarm": f, "Hitwater": w,
        })
    return daily, monthly


@dataclass
class PeriodResult:
    daily: Path
    monthly: Path
    coverage: Path
    completed: int
    failed: int


def run_period(config_path, start, end, zone, kinds, *, output_dir=None, data_dir=None,
               mask_path=None, threshold=None, selection_threshold=None, nlead=None,
               include_open_water=False, workers=1, chunk_size=50_000, resume=False,
               overwrite=False, require_complete=False, continue_on_error=False,
               summary_only=False, output_format=None, regional_only=False):
    """Process each available month, then consolidate daily/monthly CSV scores."""
    months = list(months_inclusive(start, end))
    if resume and overwrite:
        raise ValueError("--resume and --overwrite cannot be combined")
    if summary_only and overwrite:
        raise ValueError("--summary-only and --overwrite cannot be combined")
    first = read_config(config_path, *months[0], data_dir=data_dir, allow_empty=True)
    model = first.model
    mask = Path(mask_path) if mask_path else first.mask_dir / f"Stereopolar_{zone}_msk.nc"
    if not mask.is_file():
        raise FileNotFoundError(f"Grid mask does not exist: {mask}")
    default_dir = "python_period_regional" if regional_only else "python_period"
    root = (Path(output_dir) if output_dir else first.output_dir/default_dir) / model / zone
    root.mkdir(parents=True, exist_ok=True)
    tag = f"{start}_{end}"
    daily_path = root/f"daily_scores_{tag}.csv"
    monthly_path = root/f"monthly_scores_{tag}.csv"
    coverage_path = root/f"coverage_{tag}.csv"
    daily_rows, monthly_rows, coverage_rows = [], [], []
    completed = failed = 0

    for year, month in months:
        label = f"{year:04d}-{month:02d}"
        expected = calendar.monthrange(year, month)[1]
        all_dates = [date(year, month, day).isoformat() for day in range(1, expected+1)]
        row = {"model": model, "zone": zone, "month": label,
               "status": "pending", "files_found": 0, "expected_days": expected,
               "coverage_fraction": 0., "missing_dates": ";".join(all_dates), "message": ""}
        try:
            config = read_config(config_path, year, month, data_dir=data_dir, allow_empty=True)
            directory = root/label
            config = replace(config, output_dir=directory,
                             threshold=config.threshold if threshold is None else threshold,
                             selection_threshold=config.selection_threshold if selection_threshold is None else selection_threshold)
            dates = input_dates(config.files, year, month)
            missing = sorted(set(all_dates) - set(dates))
            row.update(files_found=len(dates), coverage_fraction=len(dates)/expected,
                       missing_dates=";".join(missing))
            if not dates:
                row.update(status="no_files", message="No input files found")
                LOG.warning("%s: no files found", label)
                if require_complete:
                    failed += 1
            elif require_complete and missing:
                row.update(status="incomplete_skipped", message="Incomplete month was not processed")
                failed += 1
                LOG.warning("%s: %d/%d files; skipping incomplete month", label, len(dates), expected)
            else:
                LOG.info("%s: %d/%d daily files", label, len(dates), expected)
                if missing:
                    LOG.warning("%s: %d missing days; scores describe available inputs only", label, len(missing))
                directory.mkdir(parents=True, exist_ok=True)
                manifest_path = directory/"completed.json"
                sig = signature(config, zone, kinds, mask, nlead, include_open_water, regional_only)
                kinds_written = ("best", *kinds)
                month_daily, month_scored = [], []

                def validate_outputs(paths):
                    for kind, path in zip(kinds_written, paths):
                        LOG.info("Reading regional scores: %s", path)
                        try:
                            d, m = score_rows(path, model=model, zone=zone, month=label,
                                              kind=kind, dates=dates, expected_days=expected)
                        except (OSError, RuntimeError, ValueError, KeyError, IndexError) as exc:
                            raise ValueError(f"{path}: regional score read/validation failed: {exc}") from exc
                        month_daily.extend(d)
                        month_scored.extend(m)

                if (resume or summary_only) and manifest_path.is_file():
                    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                    if manifest["signature"] != sig:
                        raise ValueError(f"{directory}: saved inputs/options differ; rerun this month "
                                         "with --overwrite or use a new --output-dir")
                    names = manifest["outputs"]
                    if set(names) != set(kinds_written) or any(Path(n).name != n for n in names.values()):
                        raise ValueError(f"{manifest_path}: unexpected output manifest")
                    paths = [directory/names[k] for k in kinds_written]
                    if not all(p.is_file() for p in paths):
                        raise ValueError(f"{directory}: a completed output file is missing")
                    validate_outputs(paths)
                    row["status"] = "reused"
                elif summary_only:
                    raise FileNotFoundError(f"No completed monthly results: {directory}")
                else:
                    if manifest_path.exists() and not overwrite:
                        raise FileExistsError(f"{directory}: month already processed; use --resume")
                    # Stage the individual NetCDF outputs; an interrupted run
                    # does not leave partially published monthly results.
                    with tempfile.TemporaryDirectory(prefix=".staging-", dir=directory) as tmp:
                        staged = run(replace(config, output_dir=Path(tmp)), zone, kinds,
                                     mask_path=mask, nlead=nlead, include_open_water=include_open_water,
                                     workers=workers, chunk_size=chunk_size, output_format=output_format,
                                     regional_only=regional_only)
                        validate_outputs(staged)
                        paths = [directory/p.name for p in staged]
                        if not overwrite and any(p.exists() for p in paths):
                            raise FileExistsError(f"{directory}: output exists without a matching manifest; "
                                                  "inspect it or use --overwrite")
                        if manifest_path.exists():
                            manifest_path.unlink()
                        for source, target in zip(staged, paths):
                            os.replace(source, target)
                        atomic_text(manifest_path, lambda f: json.dump(
                            {"signature": sig, "outputs": dict(zip(kinds_written, (p.name for p in paths)))}, f, indent=2))
                    row["status"] = "processed"
                    LOG.info("%s: validated and published monthly results", label)
                daily_rows.extend(month_daily)
                monthly_rows.extend(month_scored)
                completed += 1
        except (OSError, ValueError, KeyError, IndexError, RuntimeError) as exc:
            failed += 1
            row.update(status="failed", message=str(exc))
            LOG.error("%s: %s", label, exc)
            coverage_rows.append(row)
            if not continue_on_error:
                break
            continue
        coverage_rows.append(row)

    reported = {r["month"] for r in coverage_rows}
    for year, month in months:
        label = f"{year:04d}-{month:02d}"
        if label not in reported:
            coverage_rows.append({"model": model, "zone": zone, "month": label,
                                  "status": "not_attempted", "files_found": "",
                                  "expected_days": calendar.monthrange(year, month)[1],
                                  "coverage_fraction": "", "missing_dates": "",
                                  "message": "Stopped after a processing failure"})
    if not completed:
        LOG.warning("No months produced scores; see the coverage report")
        failed = max(1, failed)
    if failed:
        # Keep a prior successful summary intact when a retry fails or a
        # summary-only job discovers incomplete months.
        daily_path = daily_path.with_stem(daily_path.stem + "_partial")
        monthly_path = monthly_path.with_stem(monthly_path.stem + "_partial")
        coverage_path = coverage_path.with_stem(coverage_path.stem + "_partial")
    write_csv(daily_path, DAILY_COLUMNS, daily_rows)
    write_csv(monthly_path, MONTHLY_COLUMNS, monthly_rows)
    write_csv(coverage_path, COVERAGE_COLUMNS, coverage_rows)
    return PeriodResult(daily_path, monthly_path, coverage_path, completed, failed)
