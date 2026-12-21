"""Command line replacement for the Python launchers and Fortran binaries."""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
import logging
import os
import sys

from .io import read_config, read_namelist
from .pipeline import run


def parser():
    p = ArgumentParser(description="CLASS4 sea-ice statistics on Arctic/Antarctic polar grids")
    p.add_argument("-n", "--namelist", type=Path, help="Existing Liste_aice namelist")
    p.add_argument("--config", type=Path, help="Existing model cfg (use --year/--month or --input)")
    p.add_argument("--year", type=int)
    p.add_argument("--month", type=int, choices=range(1, 13))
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
    p.add_argument("--chunk-size", type=int, default=250_000,
                   help="Number of profiles per I/O block (default: 250000)")
    p.add_argument("--overwrite", action="store_true")
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if bool(args.namelist) == bool(args.config):
        p.error("specify exactly one of --namelist or --config")
    if (args.year is None) != (args.month is None):
        p.error("specify both --year and --month, or neither")
    if args.config and not args.input and args.year is None:
        p.error("--config requires --year/--month or an explicit --input")
    if args.input and args.data_dir:
        p.error("--input and --data-dir cannot be combined")
    if args.namelist and (args.year is not None or args.input or args.data_dir):
        p.error("--year/--month, --input and --data-dir are only for --config")
    if args.chunk_size < 1:
        p.error("--chunk-size must be positive")
    if args.nlead is not None and args.nlead < 1:
        p.error("--nlead must be positive")
    if args.workers != -1 and args.workers < 1:
        p.error("--workers must be -1 or a positive integer")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        config = read_namelist(args.namelist) if args.namelist else read_config(
            args.config, args.year, args.month, input_files=args.input, data_dir=args.data_dir)
        config = replace(config, **{key: value for key, value in
                                    (("output_dir", args.output_dir), ("threshold", args.threshold),
                                     ("selection_threshold", args.selection_threshold), ("date", args.date))
                                    if value is not None})
        kinds = ("fcst", "pers") if args.leadtype == "both" else (args.leadtype,)
        results = run(config, args.zone, kinds, mode=args.mode, mask_path=args.mask,
                      nlead=args.nlead, include_open_water=args.include_open_water,
                      workers=args.workers, overwrite=args.overwrite, chunk_size=args.chunk_size)
        for path in results:
            print(path)
    except (OSError, ValueError, KeyError, IndexError) as exc:
        print(f"pct_scores: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
