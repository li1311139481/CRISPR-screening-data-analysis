#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: bash scripts/run_cutadapt.sh <PROJECT_DIR> [THREADS]"
    echo "       THREADS defaults to 32, or to the CPU count if the machine has fewer."
    exit 1
fi

DIR="$1"
THREADS="${2:-32}"

# Never ask for more threads than the machine has.
AVAILABLE=$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
if [[ "${THREADS}" -gt "${AVAILABLE}" ]]; then
    echo "Requested ${THREADS} threads but only ${AVAILABLE} CPUs are available; using ${AVAILABLE}."
    THREADS="${AVAILABLE}"
fi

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
