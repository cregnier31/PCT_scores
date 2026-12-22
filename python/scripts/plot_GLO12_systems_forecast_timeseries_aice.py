#!/usr/bin/env python3
"""Plot daily or weighted monthly CLASS4 scores from consolidated PCT_scores CSVs.

Refactored from plot_GLO12_systems_forecast_timeseries_aice.py (C. Szczypta,
2017). Run directly on a login node; no Slurm, NetCDF, pandas, or private
lib_pyt utilities are required for plotting.
"""
from __future__ import annotations

import argparse
import calendar
import csv
from collections import defaultdict
from datetime import date
import logging
import math
from pathlib import Path
import re
import sys

from timeseries_plot_aice import (
    METRICS, METRIC_NAMES, PREDICTION_NAMES, VALUE_FIELDS, SeriesKey,
    align_series, calendar_dates, make_figure, plt,
)

LOG = logging.getLogger(__name__)
DEFAULT_LEADS = (1, 3, 5, 7, 9)


def parse_date(value, *, end=False):
    """ISO YYYY-MM or YYYY-MM-DD, with inclusive month boundaries."""
    try:
        if re.fullmatch(r"\d{4}-\d{2}", value):
            y, m = map(int, value.split("-"))
            return date(y, m, calendar.monthrange(y, m)[1] if end else 1)
        return date.fromisoformat(value)
    except ValueError as exc:
        raise ValueError(f"Invalid date {value!r}; use YYYY-MM or YYYY-MM-DD") from exc


def number(value, name):
    """CSV blanks encode undefined values; valid zeros remain meaningful."""
    if value is None or value.strip() == "":
        return math.nan
    try:
        val = float(value)
    except ValueError as exc:
        raise ValueError(f"Invalid numeric {name}: {value!r}") from exc
    return val if math.isfinite(val) else math.nan


def load_csvs(paths, *, labels=None, zones=("ARC",), start=None, end=None):
    """Load exact files once, rather than glob overlapping consolidated periods."""
    groups = defaultdict(dict)
    frequency = None
    columns = {"model", "zone", "prediction", "month", "lead_index", "leadtime",
               "leadtime_units", *VALUE_FIELDS}
    if labels is not None and len(labels) != len(paths):
        raise ValueError("Supply one --label per --input or omit --label")
    for idx, path in enumerate(paths):
        path = Path(path)
        with path.open(newline="", encoding="utf-8-sig") as stream:
            reader = csv.DictReader(stream)
            header = set(reader.fieldnames or [])
            missing = columns - header
            if missing:
                raise ValueError(f"{path}: missing CSV columns: {', '.join(sorted(missing))}")
            source_frequency = "daily" if "source_date" in header else "monthly" if "files_used" in header else None
            if source_frequency is None:
                raise ValueError(f"{path}: expected daily_scores or monthly_scores CSV")
            if frequency is not None and frequency != source_frequency:
                raise ValueError("Do not mix daily and monthly score files in one plot")
            frequency = source_frequency
            models = set()
            for line, row in enumerate(reader, 2):
                try:
                    if row["zone"] not in zones:
                        continue
                    when = date.fromisoformat(row["source_date"] if frequency == "daily"
                                              else row["month"] + "-01")
                    # Monthly aggregates are indexed by month, not by an individual day.
                    lower = start if frequency == "daily" or start is None else start.replace(day=1)
                    upper = end if frequency == "daily" or end is None else end.replace(day=1)
                    if (lower is not None and when < lower) or (upper is not None and when > upper):
                        continue
                    models.add(row["model"])
                    if labels and len(models) > 1:
                        raise ValueError("An explicit --label requires a single model per CSV")
                    pred = row["prediction"]
                    if pred not in PREDICTION_NAMES:
                        raise ValueError(f"Unknown prediction {pred!r}")
                    lead = int(row["lead_index"]) if pred != "best" else None
                    if lead is not None and lead < 1:
                        raise ValueError("lead_index must be positive")
                    offset = number(row["leadtime"], "leadtime")
                    units = (row["leadtime_units"] or "").strip().lower()
                    if units in ("h", "hour", "hours", "hr", "hrs"):
                        units = "hours"
                    # Best estimates are not forecast lead zero.
                    offset = offset if pred != "best" and math.isfinite(offset) else None
                    key = SeriesKey(labels[idx] if labels else row["model"], row["zone"],
                                    pred, lead, offset, units if offset is not None else "")
                    values = {name: number(row[name], name) for name in VALUE_FIELDS}
                    if values["sum"] < 0:
                        raise ValueError("Negative valid-pair count")
                    if when in groups[key]:
                        raise ValueError(f"Duplicate series/date ({key.label}, {when}); "
                                         "select one consolidated period per system or use separate labels")
                    groups[key][when] = values
                except (ValueError, TypeError, KeyError) as exc:
                    raise ValueError(f"{path}:{line}: {exc}") from exc
        LOG.info("Read %s", path)
    if not groups:
        raise ValueError("No matching rows for the selected zone(s) and dates")
    actual_start = min(min(rows) for rows in groups.values())
    actual_end = max(max(rows) for rows in groups.values())
    start = start or actual_start
    end = end or actual_end
    if frequency == "monthly":
        start = start.replace(day=1)
        end = end.replace(day=calendar.monthrange(end.year, end.month)[1])
    dates = calendar_dates(start, end, frequency)
    return frequency, start, end, [align_series(k, rows, dates) for k, rows in groups.items()]


def select_groups(series, *, zones, predictions, lead_indices=None, lead_hours=None):
    """Yield groups per zone and actual lead selection, overlaying best if requested."""
    for zone in zones:
        available = [s for s in series if s.key.zone == zone and s.key.prediction in predictions]
        if not available:
            LOG.warning("%s: no matching predictions", zone)
            continue
        absent = set(predictions) - {s.key.prediction for s in available}
        if absent:
            LOG.warning("%s: selected prediction(s) unavailable: %s", zone, ", ".join(sorted(absent)))
        model_order = list(dict.fromkeys(s.key.model for s in available))
        order = lambda s: (model_order.index(s.key.model), predictions.index(s.key.prediction),
                           s.key.lead_index or 0, s.key.leadtime or 0)
        best = [s for s in available if s.key.prediction == "best"]
        other = [s for s in available if s.key.prediction != "best"]
        if not other:
            if best:
                if any(p != "best" for p in predictions):
                    LOG.warning("%s: only best-estimate scores available", zone)
                yield zone, "best", "Best estimate", sorted(best, key=order)
            continue
        selectors = lead_hours if lead_hours is not None else lead_indices or DEFAULT_LEADS
        for lead in dict.fromkeys(selectors):
            if lead_hours is not None:
                selected = [s for s in other if s.key.leadtime_units == "hours"
                            and s.key.leadtime is not None and math.isclose(s.key.leadtime, lead, abs_tol=1e-8)]
                title, tag = f"Forecast offset {lead:g} h", f"offset_{lead:g}h"
            else:
                selected = [s for s in other if s.key.lead_index == lead]
                offsets = {s.key.lead_label for s in selected}
                suffix = f" ({next(iter(offsets))})" if len(offsets) == 1 and not next(iter(offsets)).startswith("Lead ") else ""
                title, tag = f"Lead {lead}{suffix}", f"lead_{lead:02d}"
            if not selected:
                LOG.warning("%s: no scores for %s", zone, title)
                continue
            missing = (set(predictions) - {"best"}) - {s.key.prediction for s in selected}
            if missing:
                LOG.warning("%s %s: missing prediction(s): %s", zone, title, ", ".join(sorted(missing)))
            # First prediction is forecast by default so count bars have a meaningful reference.
            # Best estimate stays a distinguishable reference rather than a fake forecast lead.
            yield zone, tag, title, sorted(selected, key=order) + sorted(best, key=order)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, action="append", required=True,
                   help="One consolidated daily_scores or monthly_scores CSV per run/model; repeat to compare")
    p.add_argument("--label", action="append", help="Optional display label per --input (repeat in input order)")
    p.add_argument("--zone", choices=("ARC", "ANT"), nargs="+", default=["ARC"])
    p.add_argument("--start", help="Inclusive YYYY-MM or YYYY-MM-DD; default first available period")
    p.add_argument("--end", help="Inclusive YYYY-MM or YYYY-MM-DD; default last available period")
    p.add_argument("--predictions", choices=tuple(PREDICTION_NAMES), nargs="+", default=["fcst", "pers", "best"])
    select = p.add_mutually_exclusive_group()
    select.add_argument("--lead-indices", type=int, nargs="+", help="One-based lead indices (default 1 3 5 7 9)")
    select.add_argument("--lead-hours", type=float, nargs="+", help="Exact forecast offsets in hours from the CSV")
    p.add_argument("--metrics", choices=tuple(METRIC_NAMES), nargs="+", default=list(METRICS))
    p.add_argument("--window", type=int, default=1,
                   help="Centered median window in days (daily CSV) or months (monthly CSV); 1 = raw")
    p.add_argument("--layout", choices=("single", "multi", "both"), default="single",
                   help="Separate metric plots, one multi-panel plot per lead, or both")
    p.add_argument("--no-counts", action="store_true", help="Hide secondary valid-pair count bars")
    p.add_argument("--output-dir", type=Path, default=Path("imgs/aice/timeseries"))
    p.add_argument("--format", choices=("png", "pdf", "svg"), default="png")
    p.add_argument("--dpi", type=int, default=200)
    p.add_argument("--overwrite", action="store_true", help="Allow replacing plots with the same filename")
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if args.window < 1 or args.dpi < 1:
        p.error("--window and --dpi must be positive")
    if args.lead_indices and any(x < 1 for x in args.lead_indices):
        p.error("--lead-indices must be positive")
    if args.lead_hours and any(not math.isfinite(x) for x in args.lead_hours):
        p.error("--lead-hours must be finite")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        start = parse_date(args.start) if args.start else None
        end = parse_date(args.end, end=True) if args.end else None
        if start is not None and end is not None and start > end:
            raise ValueError("--start must not be after --end")
        frequency, start, end, series = load_csvs(args.input, labels=args.label, zones=args.zone,
                                                  start=start, end=end)
        groups = list(select_groups(series, zones=list(dict.fromkeys(args.zone)), predictions=args.predictions,
                                    lead_indices=args.lead_indices, lead_hours=args.lead_hours))
        if not groups:
            raise ValueError("No matching forecast leads or best-estimate series")
        args.output_dir.mkdir(parents=True, exist_ok=True)
        written = 0
        for zone, tag, title, selected in groups:
            models = "-vs-".join(dict.fromkeys(s.key.model for s in selected))
            model_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", models)
            pred_tag = "-".join(dict.fromkeys(s.key.prediction for s in selected))
            prefix = f"{zone}_{model_tag}_{frequency}_{tag}_{pred_tag}_{start:%Y%m%d}-{end:%Y%m%d}_w{args.window}"
            if args.no_counts:
                prefix += "_nocounts"
            panels = []
            if args.layout in ("single", "both"):
                panels.extend((metric, [metric]) for metric in dict.fromkeys(args.metrics))
            if args.layout in ("multi", "both"):
                panels.append(("panel_" + "-".join(dict.fromkeys(args.metrics)), list(dict.fromkeys(args.metrics))))
            for panel_tag, metrics in panels:
                path = args.output_dir / f"{prefix}_{panel_tag}.{args.format}"
                if path.exists() and not args.overwrite:
                    raise FileExistsError(f"{path} exists; use --overwrite or another --output-dir")
                fig = make_figure(selected, metrics, frequency=frequency, start=start, end=end,
                                  lead_title=title, window=args.window, show_counts=not args.no_counts)
                try:
                    fig.savefig(path, dpi=args.dpi, facecolor="white", bbox_inches="tight")
                finally:
                    plt.close(fig)
                LOG.info("Saved %s", path)
                written += 1
        print(f"Generated {written} figure(s) in {args.output_dir}")
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(f"plot_aice: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
