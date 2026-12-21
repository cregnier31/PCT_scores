#!/usr/bin/env bash
# Submit independent monthly CLASS4 jobs, followed by a consolidation job.
# Run on a Slurm login node with the pct-scores Python environment activated.
set -euo pipefail

usage() {
    cat <<'HELP'
Usage: bash python/scripts/submit_period.sh START END CONFIG ZONE OUTPUT_DIR [MASK]
  START/END: inclusive YYYY-MM (e.g. 2024-01 2026-12)
  CONFIG:    existing model .cfg
  ZONE:      ARC or ANT
  MASK:      optional explicit mask NetCDF path (otherwise config default)

Environment overrides:
  PCT_MAX_PARALLEL=3  PCT_CPUS=8  PCT_MEM=4G  PCT_TIME=03:00:00
  PCT_PARTITION=     PCT_LEADTYPE=both  PCT_CHUNK_SIZE=250000
  PCT_DATA_DIR=      PCT_PYTHON=python
HELP
}

die() { echo "submit_period: $*" >&2; exit 1; }

mode=submit
case "${1:-}" in
    --month-task|--summary-task) mode="$1"; shift ;;
    -h|--help) usage; exit 0 ;;
esac
[[ $# -ge 5 && $# -le 6 ]] || { usage >&2; exit 2; }
start="$1"; end="$2"; config="$3"; zone="$4"; out="$5"; mask="${6:-}"
[[ "$zone" == ARC || "$zone" == ANT ]] || die "ZONE must be ARC or ANT"

export PCT_PYTHON="${PCT_PYTHON:-python}"
export PCT_LEADTYPE="${PCT_LEADTYPE:-both}"
export PCT_CHUNK_SIZE="${PCT_CHUNK_SIZE:-250000}"
export PCT_CPUS="${PCT_CPUS:-8}"
export PCT_DATA_DIR="${PCT_DATA_DIR:-}"
base=("$PCT_PYTHON" -m pct_scores --config "$config" --zone "$zone" --leadtype "$PCT_LEADTYPE"
      --output-dir "$out" --chunk-size "$PCT_CHUNK_SIZE")
[[ -z "$mask" ]] || base+=(--mask "$mask")
[[ -z "$PCT_DATA_DIR" ]] || base+=(--data-dir "$PCT_DATA_DIR")

if [[ "$mode" == --month-task ]]; then
    [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || die "SLURM_ARRAY_TASK_ID is required"
    month=$("$PCT_PYTHON" - "$start" "$end" "$SLURM_ARRAY_TASK_ID" <<'PY'
import sys
from pct_scores.period import months_inclusive
year, month = list(months_inclusive(sys.argv[1], sys.argv[2]))[int(sys.argv[3])]
print(f"{year:04d}-{month:02d}")
PY
)
    exec "${base[@]}" --start "$month" --end "$month" \
        --workers "${SLURM_CPUS_PER_TASK:-$PCT_CPUS}" --resume
fi

if [[ "$mode" == --summary-task ]]; then
    exec "${base[@]}" --start "$start" --end "$end" --summary-only --continue-on-error
fi

command -v sbatch >/dev/null || die "sbatch is unavailable; run directly with pct-scores --start/--end"
[[ "$PCT_LEADTYPE" == both || "$PCT_LEADTYPE" == fcst || "$PCT_LEADTYPE" == pers ]] || die "Invalid PCT_LEADTYPE"
max_parallel="${PCT_MAX_PARALLEL:-3}"
[[ "$max_parallel" =~ ^[1-9][0-9]*$ && "$PCT_CPUS" =~ ^[1-9][0-9]*$ && "$PCT_CHUNK_SIZE" =~ ^[1-9][0-9]*$ ]] ||
    die "Parallelism, CPU count and chunk size must be positive integers"

config=$(realpath -e "$config")
out=$(realpath -m "$out")
[[ -z "$mask" ]] || mask=$(realpath -e "$mask")
if [[ -n "$PCT_DATA_DIR" ]]; then
    PCT_DATA_DIR=$(realpath -e "$PCT_DATA_DIR")
fi
script=$(realpath -e "$0")
# Submit jobs only for months that currently have inputs; the summary
# still reports coverage for every requested calendar month.
indices=$("$PCT_PYTHON" - "$start" "$end" "$config" "$zone" "$mask" "$PCT_DATA_DIR" <<'PY'
import sys
from pathlib import Path
from pct_scores.io import read_config
from pct_scores.period import months_inclusive
start, end, cfg, zone, mask, data = sys.argv[1:]
indices = []
for i, (year, month) in enumerate(months_inclusive(start, end)):
    c = read_config(cfg, year, month, data_dir=data or None, allow_empty=True)
    mask_path = Path(mask) if mask else c.mask_dir/f"Stereopolar_{zone}_msk.nc"
    if not mask_path.is_file():
        raise FileNotFoundError(f"Grid mask does not exist: {mask_path}")
    if c.files:
        indices.append(str(i))
print(",".join(indices))
PY
)
[[ -n "$indices" ]] || die "no CLASS4 files found for requested period"

mkdir -p "$out/slurm-logs"
common=(--parsable --export=ALL)
[[ -z "${PCT_PARTITION:-}" ]] || common+=(--partition="$PCT_PARTITION")
array_job=$(sbatch "${common[@]}" --job-name="PCT_${zone}" \
    --array="${indices}%${max_parallel}" --cpus-per-task="$PCT_CPUS" \
    --mem="${PCT_MEM:-4G}" --time="${PCT_TIME:-03:00:00}" \
    --output="$out/slurm-logs/${zone}_%A_%a.out" --error="$out/slurm-logs/${zone}_%A_%a.err" \
    "$script" --month-task "$start" "$end" "$config" "$zone" "$out" "$mask")
array_job="${array_job%%;*}"
[[ "$array_job" =~ ^[0-9]+$ ]] || die "Unexpected sbatch job ID: $array_job"
echo "Monthly jobs submitted: $array_job"
summary_job=$(sbatch "${common[@]}" --job-name="PCT_summary_${zone}" \
    --dependency="afterany:$array_job" --cpus-per-task=1 --mem=2G --time=00:20:00 \
    --output="$out/slurm-logs/${zone}_summary_%j.out" --error="$out/slurm-logs/${zone}_summary_%j.err" \
    "$script" --summary-task "$start" "$end" "$config" "$zone" "$out" "$mask")
echo "Summary job submitted: ${summary_job%%;*}"
echo "Logs: $out/slurm-logs"
