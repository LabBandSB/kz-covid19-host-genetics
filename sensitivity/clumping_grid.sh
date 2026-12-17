#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Secondary score recomputed over a grid of clumping r2 and window settings.
# Reviewer 3 comment 12: sensitivity of the secondary score to clumping parameters
W=$WORK; O=$W/sensitivity/clumping
cd $O; cp -n $W/scores/keep.id .
P2="plink2 --threads 12"
for R2 in 0.05 0.1 0.2 0.5; do
  for KB in 100 250 500; do
    tag=r${R2}_kb${KB}
    [ -f prs_$tag.sscore ] && { echo "$tag already done"; continue; }
    $P2 --pfile $W/analysis/qc --keep keep.id --clump $W/analysis/hgi_A2.tsv --clump-id-field ID \
        --clump-p-field P --clump-p1 0.05 --clump-p2 0.05 --clump-r2 $R2 --clump-kb $KB \
        --out clump_$tag > /dev/null 2>&1
    awk 'NR==FNR { if (FNR>1) k[$3]=1; next } FNR==1 || (($1 in k) && $4+0 < 1e-3)' \
        clump_$tag.clumps $W/analysis/hgi_A2.tsv | cut -f1-3 > score_$tag.tsv
    $P2 --pfile $W/analysis/qc --keep keep.id --score score_$tag.tsv 1 2 3 header \
        cols=+scoresums list-variants --out prs_$tag > /dev/null 2>&1
    echo "$tag: $(( $(wc -l < score_$tag.tsv) - 1 )) weights, $(wc -l < prs_$tag.sscore.vars) scored"
  done
done
echo "sweep done"
