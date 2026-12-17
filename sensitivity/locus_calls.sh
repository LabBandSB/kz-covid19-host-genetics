#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Call records and filter status at the published candidate loci.
W=$WORK
V=$VCF_DIR
cd "$W/sensitivity"
awk -F: '{c=$1; sub(/^chr/,"",c); print "chr"c"\t"$2}' $W/analysis/cand_ids.txt | sort -k1,1 -k2,2n > cand_regions.tsv
echo "candidate positions: $(wc -l < cand_regions.tsv)"
: > s1_calls.tsv; n=0
for s in $(awk 'NR>1{print $1}' $W/analysis/pheno.tsv); do
  f=$V/$s.vcf.gz
  [ -f "$f" ] || { echo "no VCF for $s" >&2; continue; }
  bcftools view -H -R cand_regions.tsv "$f" 2>/dev/null \
    | awk -v s="$s" '{split($10,g,":"); print s"\t"$1":"$2"\t"$4">"$5"\t"$7"\t"g[1]}' >> s1_calls.tsv
  n=$((n+1)); [ $((n % 100)) -eq 0 ] && echo "$n samples"
done
echo "samples $n, records $(wc -l < s1_calls.tsv)"
