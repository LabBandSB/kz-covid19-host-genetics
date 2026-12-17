#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Score positions and the 10 kb bins around them.
W=$WORK; S=$W/sensitivity; mkdir -p "$S"; cd "$S"
PV=$W/analysis/qc.pvar


for p in A2 B2; do for t in 5e-8 1e-5 1e-3 0.05; do
  f=$W/scores/prs_${p}_${t}.sscore.vars
  [ -f "$f" ] && printf "%-6s %-6s %7d\n" "$p" "$t" "$(wc -l < "$f")"
done; done

cat $W/scores/prs_A2_5e-8.sscore.vars $W/scores/prs_A2_1e-5.sscore.vars $W/scores/prs_A2_1e-3.sscore.vars \
    $W/scores/prs_B2_5e-8.sscore.vars $W/scores/prs_B2_1e-5.sscore.vars $W/scores/prs_B2_1e-3.sscore.vars \
  | sort -u > ids_target.txt
echo "unique target IDs: $(wc -l < ids_target.txt)"

awk 'NR==FNR{k[$1]=1; next} /^#/{next} ($3 in k){c=$1; sub(/^chr/,"",c); print c"\t"$2"\t"$3}' \
  ids_target.txt "$PV" | sort -k1,1 -k2,2n > target_pos.tsv
echo "positions resolved: $(wc -l < target_pos.tsv)"
echo "chromosomes: $(cut -f1 target_pos.tsv | sort -u | tr '\n' ' ')"

awk -F'\t' '{b=int($2/10000); for(i=b-1;i<=b+1;i++) print $1":"i}' target_pos.tsv | sort -u > target_bins.txt
echo "10 kb bins to scan: $(wc -l < target_bins.txt)  (~$(( $(wc -l < target_bins.txt) / 100 )) Mb of genome)"
