# PCT_scores — Python implementation

This is a Python port of the CLASS4 sea-ice verification programs in `src/`.
It does not require the Fortran compiler, the MFT/MIOL/MCAL libraries,
the old `utilities.load_db` module, or an OpenMP executable.
The original launchers and sources are retained for comparison.

## Installation

From the repository root, in your Python environment:

```bash
python -m pip install -e ./python
```

Requirements: Python 3.10+, NumPy, SciPy and netCDF4.
Classic NetCDF inputs (CDF-1 and CDF-2) are read using SciPy, without
loading HDF5; NetCDF4/HDF5 and CDF-5 inputs use the netCDF4 dependency.
Monthly outputs default to classic NetCDF (CDF-2, 64-bit offset,
uncompressed). Use `--output-format netcdf4` to opt into compressed NetCDF4.
Legacy daily gridded output defaults to NetCDF4 when available to stream
large files; the SciPy backend keeps the output arrays in RAM.

## Run

### Monthly processing (recommended)

Reuse the existing model configuration; no namelist generation is necessary.
For the operational GLO12V4 files in the CLASS4 GODAE OPER directory, use
the current `cfg/GLO12V4.cfg`, not the obsolete config under `aice/cfg/`.
Use the current site paths, including `cl_dirmask=/data/rd_exchange/cregnier/static/`.
For example:

```bash
pct-scores --config cfg/GLO12V4.cfg --year 2026 --month 11 \
  -z ARC -f both --workers 8
```

Use `-f fcst` for forecasts only, `-f pers` for persistence only,
or `-f both` to calculate both from each input file in one pass.
Best-estimate statistics are always written in the default lead-time mode.
Use `-z ANT` for the Antarctic.

The config uses `DIRDATA` to discover
`class4_YYYYMM*MODEL*aice.nc`, `cl_dirmask` to locate
`Stereopolar_ARC_msk.nc` or `Stereopolar_ANT_msk.nc`,
`cl_path` for outputs, and the two thresholds.
The standard ConfigParser resolves `%(model)s` interpolation.
Adjust your existing config paths if your CLASS4 data have moved, or
override them with `--data-dir`, `--mask` and `--output-dir`.

### Single-file validation

Before running a whole month, try one operational file:

```bash
pct-scores --config cfg/GLO12V4.cfg \
  --input /sortref/calval/DATA_COLOCATIONS/T_S_data_new/GLO12V4/data_CLASS4_GODAE/OPER/class4_20261128_GLO12V4_orca12_aice.nc \
  -z ARC -f both --mask /path/to/static/Stereopolar_ARC_msk.nc \
  --output-dir ./stats_python --workers 8 --chunk-size 50000
```

Set `--mask` to your actual static-grid location; omit it if the config
path is correct. Repeat `--input` for an explicit list of files.

The operational file header reports 3,998,264 observations and ten forecast
leads. Data are read in profile blocks (50,000 by default, configurable
with `--chunk-size`), and forecast/persistence predictions are read one
kind at a time only for blocks having collocated samples. Monthly maps
are accumulated directly and regional daily statistics need only small
per-lead arrays. There is no need to load all forecasts and persistence
values into memory at once.

The number of leads is read from the actual variable dimensions; a differing
configuration count produces a warning in the default mode. If needed, use
`--nlead N` to select the first N leads. Changes in the selected lead
coordinates or their units from one file to the next are rejected.
The output retains the one-based `z` index and copies the real
`leadtime(z)` offset from the input coordinate; recognized duration units
are normalized to hours. The ten values themselves are read from the file,
not assumed to be 24-hour increments.

### Multi-year period (2024–2026)

For the complete requested calendar interval, use the inclusive month flags:

```bash
pct-scores --config cfg/GLO12V4.cfg \
  --start 2024-01 --end 2026-12 --zone ARC --leadtype both \
  --output-dir ./stats_python --workers 8 --resume --continue-on-error
```

This processes one month at a time. Every month produces its best estimate,
forecast and persistence maps and daily regional NetCDF time series. Only
available daily files are scored. The coverage CSV explicitly records missing
days, incomplete months, months without input, failures, and completed months.
Use `--require-complete-months` if incomplete months should be skipped instead.

For the operational dataset (nearly four million profiles per day), a
Slurm job array is preferable to a very long login-node process:

```bash
PCT_MAX_PARALLEL=3 PCT_CPUS=8 PCT_MEM=4G PCT_TIME=03:00:00 \
bash python/scripts/submit_period.sh \
  2024-01 2026-12 cfg/GLO12V4.cfg ARC ./stats_python
```

If the mask configured in your CFG is not the correct location, add its
absolute path as the last argument. Set `PCT_DATA_DIR` to override the
input directory and `PCT_PARTITION` if your cluster requires a particular
partition. The script submits one job per month containing data (up to three
concurrent jobs by default), followed by an automatic consolidation job.
The memory/time requests are configurable starting estimates, not measured
requirements. The script prints both job IDs; inspect `squeue` and the logs
under `./stats_python/slurm-logs/`. The activated Python installation is
used for both jobs. Replace ARC by ANT for a separate Antarctic run.

The period's output layout is:

```text
stats_python/GLO12V4/ARC/
    2024-01/                       # monthly NetCDF files and completed.json
    2024-02/
    ...
    daily_scores_2024-01_2026-12.csv
    monthly_scores_2024-01_2026-12.csv
    coverage_2024-01_2026-12.csv
```

Monthly PCI, PCW, PCT and BIAS are calculated from the summed contingency
counts; mean difference and RMS use valid-pair-weighted daily errors
(with the precision of the saved daily score variables). Daily and monthly
tables identify the model, prediction type, actual lead offset and number
of valid pairs. These CSVs can be plotted directly with pandas or xarray
downstream. For best estimates, the lead fields are blank. The coverage
fraction is the number of daily source files divided by the calendar days
in the month, not the fraction of ocean observations matched.

`--resume` reuses a completed month only if its input-file identities, mask,
thresholds, and prediction options match the manifest; it does not silently
reuse stale data. If new or revised daily files arrive, rerun the affected
month using the same output directory with `--overwrite`, then consolidate
again:

```bash
pct-scores --config cfg/GLO12V4.cfg \
  --start 2024-01 --end 2026-12 -z ARC -f both \
  --output-dir ./stats_python --summary-only --continue-on-error
```

This consolidation reads only the stored regional time series and never
recalculates the spatial statistics. When there are month failures, the
combined CSVs have a `_partial` suffix and the command exits nonzero; an
earlier successful summary is preserved. Missing-input months are
explicitly reported but do not by themselves fail a run containing other
successful months. All period mode settings must be identical between the
monthly jobs and the consolidation job (including data directory, mask,
thresholds and lead type). A single output directory is intended for one
scoring configuration per model and zone.

### Plot regional sea-ice score time series (daily or monthly)

The refactored plotting scripts are in `python/scripts/`:

* `plot_GLO12_systems_forecast_timeseries_aice.py` — select CSV inputs,
  dates, model labels, zones, forecast offsets and the desired figures.
* `timeseries_plot_aice.py` — reusable Matplotlib figure and smoothing code.

They run headlessly (Agg) without Slurm, reading only the consolidated CSV
summaries. No CLASS4 or gridded NetCDF files are reopened. Install Matplotlib
if not already available (`python -m pip install "matplotlib>=3.6"`),
or install the package with its optional plotting dependency
(`python -m pip install -e './python[plot]'`).

From the repository root, for completed GLO12V4 Arctic results from
January 2024 to November 2026:

```bash
SCORES=stats_python/python_period/GLO12V4/ARC
python python/scripts/plot_GLO12_systems_forecast_timeseries_aice.py \
  --input "$SCORES/daily_scores_2024-01_2026-11.csv" \
  --zone ARC --start 2024-01 --end 2026-11 \
  --lead-indices 1 3 5 7 9 --predictions fcst pers best \
  --window 7 --layout multi --output-dir imgs/aice/GLO12V4/daily
```

The example writes one five-panel PNG per lead (PCT, PCI, frequency BIAS,
PCW, and RMSD with signed mean difference shown dashed). Forecast,
persistence and best estimate are compared, and the gray background bars
show valid-pair counts for the first labeled series. The lead labels
come from the input CSV offsets, so index 1 need not correspond to 24 h.

Use the weighted monthly CSV for the unsmoothed longer-term evolution:

```bash
python python/scripts/plot_GLO12_systems_forecast_timeseries_aice.py \
  --input "$SCORES/monthly_scores_2024-01_2026-11.csv" \
  --zone ARC --start 2024-01 --end 2026-11 \
  --lead-indices 1 3 5 7 9 --predictions fcst pers best \
  --window 1 --layout multi --output-dir imgs/aice/GLO12V4/monthly
```

Weighted monthly scores are already calculated from the daily sufficient
statistics by the scoring pipeline; the plotting program does not average
daily scores to construct monthly metrics. Incomplete months describe only
the available files: inspect the matching coverage CSV. Missing periods
remain gaps; legitimate zero scores are retained. Frequency BIAS can
exceed 1 (the reference line is 1), whereas PCT, PCI and PCW are fractions.
The concentration mean difference (MD) is a signed model-minus-observation
error, not the frequency BIAS.

Other options:

* `--layout single` (default) yields one file per metric and lead, matching
  the original single-plot workflow. `--layout both` writes both forms.
* `--metrics PCT PCI PCW BIAS RMSD MD` selects individual metrics;
  RMSD always includes the corresponding signed mean difference.
* `--window 1` (default) leaves scores unsmoothed. For daily inputs
  `--window 2` resembles the original median filter, or `--window 30`
  gives a longer centered median. For monthly inputs the window is in
  months. The original observation counts are not smoothed.
* `--lead-hours 12 60 108` selects exact offsets instead of one-based
  indices, when those offsets are present in the CSV.
* `--predictions fcst` plots forecasts only; `--predictions best` plots
  the best-estimate time series once without a forecast lead dimension.
* `--input other_model.csv` can be repeated to compare models for the same
  zone/frequency; optionally repeat `--label` once per input to distinguish
  runs with identical model names. Use `--lead-hours` when comparing
  forecasts at the same physical time rather than the same lead index.
  Select just one consolidated period per system so overlapping summaries
  cannot double-count dates.
* Use `--zone ANT` with Antarctic results, `--no-counts` for line-only
  plots, `--format pdf` or `--format svg` for vector export, or
  `--overwrite` to replace existing figures.

### Lower RAM requirements (no Slurm)

The default lead-time workflow stores accumulators only at wet grid cells,
uses exact 32-bit counters when the cumulative number of profiles guarantees
they fit (automatically widens to 64 bits before an overflow is possible),
and retains double precision for error sums. Score maps are expanded and
written one lead at a time. Input blocks default to 50,000 profiles;
the collocation kernel uses bounded 4,096-point batches. Native NetCDF4
read caches for chunked variables are bounded to 4 MiB each.

Keep every forecast/persistence map and daily regional series:

```bash
/usr/bin/time -v python -X faulthandler -m pct_scores \
  --config cfg/GLO12V4.cfg --start 2024-05 --end 2024-05 \
  -z ARC -f both --output-format classic --chunk-size 50000 \
  --workers 2 --resume
```

If needed, reduce `--chunk-size` to 20000; smaller batches may increase
I/O/CPU time, especially with compressed inputs. Keep any existing
output-directory override and scientific options. The `time -v` report's
maximum resident set size is the process peak (including resident pages
from memory-mapped classic input files).

If only the regional forecast/persistence score time series and CSV tables
are needed, use `--regional-only`. This still performs the same latitude,
QC, threshold and ocean-grid collocation checks for every input profile
and lead, but produces no spatial maps. It works with `--resume` and
`--summary-only` and uses `cl_path/python_period_regional` by default,
separate from the existing mapped results. If overriding the output
directory, choose a separate location.

```bash
python -X faulthandler -m pct_scores --config cfg/GLO12V4.cfg \
  --start 2024-01 --end 2026-12 -z ARC -f both --regional-only \
  --output-format classic --workers 2 --resume --continue-on-error
```

A local synthetic benchmark with the ARC grid dimensions (559 x 379,
25% masked land), a single classic NetCDF CLASS4 file containing 4 million
profiles (800,000 QC-selected), 10 leads, both prediction types, and one
worker measured peak process RSS of approximately 574 MiB before the
optimization, 350 MiB with all maps, and 218 MiB in regional-only mode.
All 81 full-output variables and all 33 regional time-series score
variables matched the earlier output within numerical tolerance.
Actual RAM and run time depend on file layout, grid mask, number of
workers, backend caches and data; this is not a measurement on px-167
or a complete operational month.

### Recovering from a NetCDF HDF error or segmentation fault

For a failure near monthly output, run the affected months directly
(without Slurm) using classic NetCDF and Python's fault handler:

```bash
python -X faulthandler -m pct_scores --config cfg/GLO12V4.cfg \
  --start 2024-05 --end 2024-06 -z ARC -f both \
  --output-format classic --workers 8 --resume --continue-on-error
```

Keep the original output directory, mask, thresholds and other scoring
options. If you previously supplied `--output-dir`, pass the same value.
The output backend does not change the computation of the score formulas.
Classic monthly files are uncompressed and may require more disk space.
A small write/close/reopen test is run before reading the day's data;
logs then distinguish input close, monthly output close and regional
score validation. Only validated new monthly outputs receive a completion
manifest. `--resume` reuses valid previously completed results regardless
of output format; a month without a manifest is recomputed. If a previous
run already published unreadable files or a manifest, inspect the affected
month and rerun that month explicitly with `--overwrite` instead of
`--resume`, or choose a fresh output directory.

An HDF5 input can still fail within the native library. Use
`ncdump -k <CLASS4-file>` and `ncdump -k <mask-file>` to check the file
formats. If the error persists, capture the complete error or fault
handler traceback, along with the last input/output log line and the
netCDF4/HDF5 library versions. The workaround does not establish the
original cause of the native failure.

### Existing namelist

The format generated by `Launch_stats_omp_month_generic_lir.py` is accepted:

```bash
pct-scores -n aice/NAMELIST/namelist_aice_ARC_GLO12V4_202404.nml \
  -z ARC -f fcst
```

The example requires that all the listed data files and mask exist on your
machine. Many committed namelists are zero-byte files; use a nonempty one.

The original executable's `-n`, `-z`, and `-f` arguments are kept.
You can run on a login node or within a Slurm job as appropriate. For example,
after activating the Python environment on the cluster:

```bash
sbatch --job-name=PCT_ARC --cpus-per-task=8 --time=03:00:00 \
  --wrap='pct-scores --config cfg/GLO12V4.cfg --year 2024 --month 4 -z ARC -f both'
```

The Python CLI automatically uses `SLURM_CPUS_PER_TASK` for the spatial
KD-tree search unless `--workers` is supplied. Statistics are accumulated
deterministically with NumPy rather than shared OpenMP writes. The example
does not select a partition or request memory; adapt these to your cluster.
Existing output files are protected unless you explicitly add `--overwrite`.

### Older workflows

The other two Fortran programs are represented by optional modes.

| Fortran source | Python equivalent |
| --- | --- |
| `Compute_seaice_stats_leadtime.F90` | `--mode leadtime` (default) |
| `Compute_stats_CL4_aice_omp_conttable.F90` | `--mode legacy-map` |
| `Compute_stats_CL4_aice_omp_conttable_timeseries.F90` | `--mode legacy-daily` |
| `module/Canvas.F90`, `geomlibcha_arc.F90`, program IDW routines | `pct_scores/grid.py` |
| MIOL and MCAL calls | `pct_scores/io.py` |
| Existing Python launchers | `pct_scores/__main__.py` and config/namelist readers |

For example, with an explicit old grid (the older Fortran programs used
different hard-coded mask paths):

```bash
pct-scores -n /path/to/old_namelist.nml -z ARC -f both \
  --mode legacy-map --mask /path/to/Stereopolar_ARC_msk_new.nc \
  --date 2024_04

pct-scores -n /path/to/old_namelist.nml -z ARC -f both \
  --mode legacy-daily --mask /path/to/low_res/Stereopolar_ARC_msk.nc \
  --date 2024_04
```

Both legacy modes default to the original first six leads. Legacy map uses
all QC-valid concentrations and classifies at `rl_seuil2` as in its Fortran
source. Legacy daily writes per-file sums of errors, squared errors and
counts (the historic names contain "mean" and "rms", but they are not means or
RMS values). It streams data to NetCDF rather than building a 4-D month in RAM.

## Inputs and outputs

### Confirmed operational input schema

* Mask NetCDF: 2-D `longitude(y,x)`, `latitude(y,x)`,
  `x(y,x)`, `y(y,x)` in km, and `mask(depth,y,x)`. The first
  depth level is selected. The reported ARC grid is 379 × 559, ANT
  is 632 × 664, with 43 depth levels in both. Nonzero mask values other
  than 9999 are ocean; the outer grid edges are excluded as in Canvas.
  Longitude and latitude are written in double precision, with the
  optional projected coordinates and their input units retained.
* Operational GLO12V4 CLASS4 dimensions: `numobs`, `numvars=1`,
  `numdeps=1`, `numfcsts=10`. Profile vectors are
  `longitude(numobs)`, `latitude(numobs)`, `obs_time(numobs)`.
  `QC02` and `QC07` are short integers with fill value -99.
  `observation(numobs,numvars,numdeps)` has fill 99999,
  `best_estimate(numobs,numvars,numdeps)` has fill 9.96921e36,
  and `forecast(numobs,numvars,numfcsts,numdeps)` and
  `persistence(numobs,numvars,numfcsts,numdeps)` have the same model
  fill value. The `leadtime(numfcsts)` coordinate has units Hours.
  The reader handles the exact layout, reads the surface/first variable,
  masks missing observations and model values, and also supports the
  previous aliases `fcst` and `pers`.
* The domain latitude range is [45, 90] for ARC; [-77, -55] for ANT, matching
  the Fortran. Both QC flags must be zero. In lead-time and legacy-daily modes,
  observations must also be strictly greater than `rl_seuil2` (typically
  0.15); `--include-open-water` explicitly disables that selection filter.
  This changes the verification population, so do not compare it directly with
  runs using the original threshold.
* Concentrations are assumed to be fractions in [0,1], not percentages.
  Missing, non-finite, negative and >1 concentrations are rejected on a
  pair-by-pair basis. Input time is converted to seconds since 1950-01-01
  from standard CF metadata where present (including the operational
  `Seconds since 1950-01-01 00:00:00 utc`); without units, HYCOM is treated
  as days since that epoch and other models as seconds, as in the main Fortran.
  The input `validity_time` global attribute is recorded separately from
  inversion time. The input file has a float32 observation-time variable:
  conversion to float64 does not restore precision already lost in the source.
* The supplied header has `configuration="GIOPS"` even though the filename
  is GLO12V4 and `system="GLO12_ng"`. The configured model remains authoritative
  for processing and the first input configuration/system are recorded in
  output metadata; a configuration mismatch emits a warning. The header also
  describes AMSR3 in the observation long_name but AMSR2 in obs_type; this
  metadata inconsistency should be checked with the producer.

### Main outputs

Files are named like
`Stats_contable_timeseries_ARC_2024-04-01_2024-04-30_seuil0.20_best.nc`,
with suffixes `_fcst.nc` and/or `_pers.nc`. When available,
the daily `validity_time` attribute defines filename date labels; otherwise,
the original first-observation +12-hour date convention is retained.
The `time` coordinate still represents the first observation inversion time;
`validity_time(time)` records product validity when available. The first/last
inputs define the dates. Grids are ordered (y,x) in Python
and NetCDF, lead grids (z,y,x), and lead time series (z,time), following
the reversal of the Fortran array order. The auxiliary `leadtime(z)` coordinate
contains actual offsets in hours for the operational data (not inferred days).
The exact MIOL output headers
must still be checked with a real Fortran reference file.

| Quantity | Formula |
| --- | --- |
| Mean difference | sum(model - observation) / N |
| RMS difference | sqrt(sum((model - observation)^2) / N) |
| PCI | H / (H + M) |
| PCW | W / (F + W) |
| PCT | (H + W) / N |
| BIAS | (H + F) / (H + M) |

H = Hitice; M = Miss; F = FalseAlarm; W = Hitwater;
N = H + M + F + W. Classification is strict concentration > threshold.
The ratios are fractions, not percentages; BIAS is a frequency ratio.
Regional daily time series aggregate raw errors and counts before taking
ratios, not unweighted spatial averages. Undefined ratios are missing values.

## Implementation analysis and intentional differences

The original main program:
1. Reads a list of colocated CLASS4 files and a stereopolar grid mask.
2. Selects profiles by hemisphere, QC02/QC07 and concentration.
3. Finds the containing quadrilateral, selects the maximum IDW ocean vertex,
   and assigns the observation to that grid point.
4. Accumulates differences, squared differences, counts and contingency
   tables for best estimate and each lead independently.
5. Writes a period-aggregate map and regional daily time series to NetCDF.

This port implements the same scientific intent, not bit-for-bit bug
compatibility. Identified discrepancies in the original implementation:

* **Lead classification**: `ll_ice_model_2` was set to true in the lead loop
  without being reset on the next lead. Python classifies each lead afresh.
* **Time-series labels**: in the Fortran lead-time program PCI/PCT/PCW/BIAS
  time-series arrays were assigned formulas that do not match the same
  named spatial maps. Python uses the spatial definitions above for both.
  This is a material change to outputs, not just a rename of source code.
* **Missing values**: Fortran excluded some missing values from continuous
  statistics but still classified them into contingency counts. Python uses
  the same valid-pair population for both. Empty cells have zero counts and
  undefined scores (NetCDF fill value), rather than a mixture of zeros,
  infinities and proprietary fill values.
* **Parallel updates**: the main Fortran OpenMP loop updates shared grid
  accumulators and some shared logical variables without safe synchronization.
  Python uses vectorized bins and independent accumulators per lead.
* **Zero error**: older code treated zero sums as missing. Valid perfectly
  matching samples now produce zero mean/RMS.
* **Geometry**: a spatial KD-tree indexes cell centers once. Candidate cells
  are tested using wrapped longitude/latitude cross products, with a spherical
  tangent-plane test near the poles. The closest ocean vertex is equivalent
  to selecting maximum inverse-distance weight. If every vertex is land,
  a bounded two-index coastal search implements the intent of the old
  fallback. Boundary ties, degenerate polar cells and the old buggy fallback
  may produce different bins from the original spiral/dichotomy routine.
  Grid sizes and canvas IDs are inferred from the mask, not compiled in.
* **Numeric representation**: Python uses float64 for sums and time, and
  writes compatible float32 map scores and float64 counts; classification
  thresholds are compared at the original REAL(4) precision. Extra z/count
  fields are included where helpful. The dedicated grid lookup and file
  metadata are new implementations, not exact MIOL byte-level reproductions.

The library modules for generic ocean profile binning and unused grid
configurations are not individually translated: the active sea-ice workflows
do not call their unrelated functionality. The Python version replaces
only the three available programs' used computational paths.

## Tests and validation

From the repository root:

```bash
PYTHONPATH=python python -m unittest discover -s python/tests -v
```

Tests create synthetic classic-NetCDF CLASS4 and mask files, including the
exact operational dimension names, data types, fill values and lead coordinate
from the supplied headers. They cover
each contingency category, missing predictions, lead independence, exact
thresholds, zero errors, weighted regional metrics, ARC/ANT and dateline
collocation, bounded coastal fallback, both input configuration formats,
both old output modes, chunk-size invariance, inconsistent lead offsets,
the explicit single-file CLI for Antarctica, and multi-month coverage,
weighted monthly scores, safe resumption, duplicate dates and consolidation.

Real CLASS4 and stereopolar mask file contents, the proprietary MFT libraries and
reference Fortran outputs are not present in the repository. On the local
cluster, before using this for production comparisons:

1. Run the Python and Fortran code on a small identical set of daily files
   with the same mask, model, thresholds and lead type.
2. Compare time coordinates, the assigned grid cell IDs, valid counts,
   and summed errors and squared errors first.
3. Compare contingency counts and formulas; expect corrections for problems
   described above (especially lead state and time-series labels).
4. Repeat for ARC and ANT, and for forecasts/persistence at different leads.
   Check the actual CLASS4 dimension names and time attributes if they differ
   from the confirmed GLO12V4 schema. Confirm downstream readers accept the NetCDF
   dimension order and metadata.

The synthetic tests validate the implementation logic; they do not prove
numerical equivalence on your operational datasets or MFT outputs.

