#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Polygenic scores from the HGI A2 and B2 meta-analyses: clumping on the study LD in unrelated
# samples, four p-value thresholds. Samples listed in exclude_ids.txt (sex check) are left out.
A=$WORK/analysis; O=$WORK/scores
[ -e "$O" ] && { echo "$O exists"; exit 1; }
mkdir -p "$O"; cd "$O"
P2="plink2 --threads $THREADS"
if [ -s "$WORK/exclude_ids.txt" ]; then
  grep -vxF -f "$WORK/exclude_ids.txt" "$A/unrel.king.cutoff.in.id" > keep.id
else
  cp "$A/unrel.king.cutoff.in.id" keep.id
fi

for P in A2 B2; do
  F=$(ls "$WORK"/genotypes/hgi_*_${P}_b37.txt.gz)
  python3 "$(dirname "$0")/helpers.py" hgi "$A/qc.pvar" "$F" "hgi_${P}.tsv"
  $P2 --pfile "$A/qc" --keep keep.id --clump "hgi_${P}.tsv" --clump-id-field ID --clump-p-field P \
      --clump-p1 0.05 --clump-p2 0.05 --clump-r2 0.1 --clump-kb 250 --out "clump_${P}"
  for T in 5e-8 1e-5 1e-3 0.05; do
    awk -v t=$T 'NR==FNR { if (FNR>1) k[$3]=1; next } FNR==1 || (($1 in k) && $4+0 < t)' \
      "clump_${P}.clumps" "hgi_${P}.tsv" | cut -f1-3 > "score_${P}_${T}.tsv"
    $P2 --pfile "$A/qc" --keep keep.id --score "score_${P}_${T}.tsv" 1 2 3 header \
        cols=+scoresums list-variants --out "prs_${P}_${T}"
  done
done
