#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: bash scripts/run_cutadapt.sh <PROJECT_DIR> [THREADS]"
    echo "       THREADS defaults to the thread budget: the smaller of 16 and half the CPUs."
    exit 1
fi

DIR="$1"
THREADS="${2:-}"

# Thread budget: the smaller of 16 and half the available CPUs. Taking half
# leaves room for the rest of the machine, and the cap of 16 is already far
# more than cutadapt needs to saturate a single input file.
AVAILABLE=$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
HALF=$(( AVAILABLE / 2 ))
if (( HALF < 1 )); then
    HALF=1
fi
MAX_THREADS=$(( HALF < 16 ? HALF : 16 ))

if [[ -z "${THREADS}" ]]; then
    THREADS="${MAX_THREADS}"
elif [[ "${THREADS}" -gt "${MAX_THREADS}" ]]; then
    echo "Requested ${THREADS} threads; using ${MAX_THREADS} instead (smaller of 16 and half of ${AVAILABLE} CPUs)."
    THREADS="${MAX_THREADS}"
fi
echo "Using ${THREADS} threads."

mkdir -p "${DIR}/cutadapt"

ADAPTER='TTGTGGAAAGGACGAAACACCG...GTTTTAGAGCTAGAAATAGCAA'

ls ${DIR}/rawdata/*/*_1.f*q.gz | sort --version-sort | while read -r id; do
    echo "Processing ${id}"
    RAWDATA=${id%.f*q.gz}
    BASE=${RAWDATA##*/}
    cutadapt -j "${THREADS}" \
        -g "${ADAPTER}" \
        --discard-untrimmed \
        --minimum-length 10 \
        -e 0.1 \
        -q 20 \
        -o "${DIR}/cutadapt/${BASE}.trm.fq.gz" \
        "${id}" > "${DIR}/cutadapt/${BASE}_trimlog.txt"
done
