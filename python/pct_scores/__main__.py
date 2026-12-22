"""Command line replacement for the Python launchers and Fortran binaries."""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
import logging
import os
import sys

from .io import read_config, read_namelist
from .pipeline import run
from .period import run_period


def parser():
    p = ArgumentParser(description="CLASS4 sea-ice statistics on Arctic/Antarctic polar grids")
    p.add_argument("-n", "--namelist", type=Path, help="Existing Liste_aice namelist")
    p.add_argument("--config", type=Path, help="Existing model cfg (monthly, explicit files, or a period)")
    p.add_argument("--year", type=int)
    p.add_argument("--month", type=int, choices=range(1, 13))
    p.add_argument("--start", help="First month of a period (YYYY-MM)")
    p.add_argument("--end", help="Last month of a period, inclusive (YYYY-MM)")
    p.add_argument("--resume", action="store_true", help="Reuse completed months with identical inputs and scoring options")
    p.add_argument("--summary-only", action="store_true", help="Consolidate completed monthly results without computing new scores")
    p.add_argument("--require-complete-months", action="store_true", help="Do not score calendar months with missing daily files")
    p.add_argument("--continue-on-error", action="store_true", help="Record failed months and continue the period")
    p.add_argument("--input", type=Path, action="append",
                   help="Process an explicit CLASS4 file; repeat for multiple files")
    p.add_argument("--data-dir", type=Path, help="Override the CLASS4 monthly input directory in config")
    p.add_argument("-z", "--zone", choices=("ARC", "ANT"), required=True)
    p.add_argument("-f", "--leadtype", choices=("fcst", "pers", "both"), default="fcst")
    p.add_argument("--mode", choices=("leadtime", "legacy-map", "legacy-daily"), default="leadtime")
    p.add_argument("--mask", type=Path, help="Explicit stereopolar mask path")
    p.add_argument("--output-dir", type=Path, help="Override output directory in config")
    p.add_argument("--threshold", type=float, help="Override rl_seuil")
    p.add_argument("--selection-threshold", type=float, help="Override rl_seuil2")
    p.add_argument("--date", help="Override legacy filename date, e.g. 2024_04")
    p.add_argument("--nlead", type=int, help="Select the first N lead indices")
    p.add_argument("--include-open-water", action="store_true",
                   help="Do not apply the observation concentration selection threshold")
    p.add_argument("-p", "--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")),
                   help="Spatial search workers; -1 uses all available cores")
    p.add_argument("--chunk-size", type=int, default=50_000,
                   help="Number of profiles per I/O block (default: 50000)")
    p.add_argument("--output-format", choices=("classic", "netcdf4"),
                   help="Default: classic NetCDF (64-bit offset), except legacy-daily when netCDF4 is available")
    p.add_argument("--regional-only", action="store_true",
                   help="Calculate regional daily/monthly scores without gridded maps (lower memory and disk usage)")
    p.add_argument("--overwrite", action="store_true")
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if bool(args.namelist) == bool(args.config):
        p.error("specify exactly one of --namelist or --config")
    if (args.year is None) != (args.month is None):
        p.error("specify both --year and --month, or neither")
    period = args.start is not None or args.end is not None
    if period:
        if not (args.start and args.end and args.config):
            p.error("period processing requires --config, --start and --end")
        if args.year is not None or args.input or args.date or args.mode != "leadtime":
            p.error("period processing is incompatible with --year/--month, --input, --date, and legacy modes")
        if args.resume and args.overwrite:
            p.error("--resume and --overwrite cannot be combined")
        if args.summary_only and args.overwrite:
            p.error("--summary-only and --overwrite cannot be combined")
    elif args.resume or args.summary_only or args.require_complete_months or args.continue_on_error:
        p.error("period options require --start and --end")
    if args.config and not args.input and args.year is None and not period:
        p.error("--config requires --year/--month, --start/--end or an explicit --input")
    if args.input and args.data_dir:
        p.error("--input and --data-dir cannot be combined")
    if args.namelist and (args.year is not None or args.input or args.data_dir):
        p.error("--year/--month, --input and --data-dir are only for --config")
    if args.regional_only and args.mode != "leadtime":
        p.error("--regional-only requires --mode leadtime")
    if args.chunk_size < 1:
        p.error("--chunk-size must be positive")
    if args.nlead is not None and args.nlead < 1:
        p.error("--nlead must be positive")
    if args.workers != -1 and args.workers < 1:
        p.error("--workers must be -1 or a positive integer")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        kinds = ("fcst", "pers") if args.leadtype == "both" else (args.leadtype,)
        if period:
            result = run_period(args.config, args.start, args.end, args.zone, kinds,
                                output_dir=args.output_dir, data_dir=args.data_dir,
                                mask_path=args.mask, threshold=args.threshold,
                                selection_threshold=args.selection_threshold, nlead=args.nlead,
                                include_open_water=args.include_open_water, workers=args.workers,
                                chunk_size=args.chunk_size, resume=args.resume,
                                overwrite=args.overwrite, require_complete=args.require_complete_months,
                                continue_on_error=args.continue_on_error, summary_only=args.summary_only,
                                output_format=args.output_format, regional_only=args.regional_only)
            print(f"Completed/reused {result.completed} months; {result.failed} failed or skipped")
            print(result.daily, result.monthly, result.coverage, sep="\n")
            return int(result.failed != 0)
        config = read_namelist(args.namelist) if args.namelist else read_config(
            args.config, args.year, args.month, input_files=args.input, data_dir=args.data_dir)
        config = replace(config, **{key: value for key, value in
                                    (("output_dir", args.output_dir), ("threshold", args.threshold),
                                     ("selection_threshold", args.selection_threshold), ("date", args.date))
                                    if value is not None})
        results = run(config, args.zone, kinds, mode=args.mode, mask_path=args.mask,
                      nlead=args.nlead, include_open_water=args.include_open_water,
                      workers=args.workers, overwrite=args.overwrite, chunk_size=args.chunk_size,
                      output_format=args.output_format, regional_only=args.regional_only)
        for path in results:
            print(path)
    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as exc:
        print(f"pct_scores: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
