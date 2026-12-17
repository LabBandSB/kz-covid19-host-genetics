#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Runs the scan over all samples.
W=$WORK; S=$W/sensitivity
grep -v '^#' $W/analysis/qc.psam | cut -f1 > $S/ids_263.txt
echo "samples: $(wc -l < $S/ids_263.txt)"
xargs -a $S/ids_263.txt -P 6 -n 1 bash $S/s2_scan.sh
echo "scanned: $(ls $S/scan/*.tsv 2>/dev/null | wc -l)"
