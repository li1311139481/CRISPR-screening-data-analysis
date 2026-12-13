#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Demo script for pooled CRISPR screen analysis pipeline
# ============================================================
#
# Usage:
#   Run from the repository root directory:
#
#     cd /path/to/CRISPR-screening-data-analysis
#     bash examples/demo_run.sh /path/to/your/project
#
#   where <project> is a directory containing:
#     - rawdata/<sample_number>/<sample_number>_1.fq.gz
#     - meta.data.csv
#     (edit config/TF_library.csv and config/TF_library_control_id.txt
#      with your actual library sequences and gene annotations)
#
#   Example:
#     DIR=$(pwd)                        # project = the repo itself
#     bash examples/demo_run.sh ${DIR}
#
# Optional knobs: THREADS / PARALLEL can be overridden by setting
#   THREADS=8 PARALLEL=8 bash examples/demo_run.sh ${DIR}
# Both default to a thread budget of min(16, half the CPUs) so the run does
# not monopolise a shared machine. MAGeCK jobs are single-threaded, so
# PARALLEL concurrent jobs consume PARALLEL threads in total.
# ============================================================

# Project directory (data) is passed as the first argument.
if [ $# -lt 1 ]; then
    echo "Error: missing project directory argument." >&2
    echo "Usage: bash examples/demo_run.sh /path/to/your/project" >&2
    exit 1
fi
DIR="${1}"

THREADS="${THREADS:-}"
PARALLEL="${PARALLEL:-8}"

# Thread budget: the smaller of 16 and half of the available CPUs. Half leaves
# room for the rest of the machine, and 16 is already more than enough for
# cutadapt to saturate a single input file.
AVAILABLE=$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
HALF=$(( AVAILABLE / 2 ))
if (( HALF < 1 )); then
    HALF=1
fi
BUDGET=$(( HALF < 16 ? HALF : 16 ))

# cutadapt runs one file at a time, so THREADS alone is its footprint.
if [[ -z "${THREADS}" ]]; then
    THREADS="${BUDGET}"
elif [[ "${THREADS}" -gt "${BUDGET}" ]]; then
    echo "Requested ${THREADS} threads; using ${BUDGET} instead (thread budget)."
    THREADS="${BUDGET}"
fi

# The MAGeCK stage runs PARALLEL concurrent jobs, and mageck.py does not pass
# --threads to MAGeCK, so each job is single-threaded: PARALLEL jobs use
# PARALLEL threads in total and must fit inside the same budget.
if [[ "${PARALLEL}" -gt "${BUDGET}" ]]; then
    echo "Requested ${PARALLEL} parallel jobs; using ${BUDGET} instead (thread budget)."
    PARALLEL="${BUDGET}"
fi

echo "Thread budget: ${BUDGET} (smaller of 16 and half of ${AVAILABLE} CPUs)"
echo "  cutadapt:  ${THREADS} threads"
echo "  MAGeCK:    ${PARALLEL} concurrent jobs x 1 thread = ${PARALLEL} threads"

# The scripts below reference ./scripts, ./config and ./rawdata,
# so the repository root must be the current working directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${SCRIPT_DIR}"

mkdir -p "${DIR}/cutadapt"

# Step 1: Trim adapters and extract sgRNA spacers from raw FASTQ (R1 reads)
bash scripts/run_cutadapt.sh "${DIR}" "${THREADS}"

# Step 2: Generate pairwise MAGeCK comparison commands and Slurm script
#   All pairwise comparisons among groups in meta.data.csv will be generated.
#   Comparisons that already have VolcanoView.pdf are skipped.
#   Add --submit to automatically submit the Slurm job.
#   --with-postprocess makes run.slurm additionally auto-generate the merged
#   count table, per-sample library QC, and per-comparison MAGeCKFlute reports
#   after count/test finish (the full one-command end-to-end run).
python3 scripts/screening_run_all.py \
    -d "${DIR}" \
    -l config/TF_library.csv \
    -c config/TF_library_control_id.txt \
    -p "${PARALLEL}" \
    -n TF \
    --with-postprocess

# After Slurm finishes, results are in:
#   ${DIR}/TF_<treatment>.vs.<control>/
