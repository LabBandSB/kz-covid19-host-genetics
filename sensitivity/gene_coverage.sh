#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Coding records and depths in the interferon genes, per sample.
W=$WORK
V=$VCF_DIR
cd "$W/sensitivity"
awk 'BEGIN{OFS="\t"} !/^#/ {c=$1; sub(/^chr/,"",c); print "chr"c,$2,$3,($4==""?"NA":$4)}' \
  $W/interferon/cds_raw.bed | sort -k1,1 -k2,2n > cds_named.bed
cut -f1-3 cds_named.bed > cds3.bed
echo "intervals $(wc -l < cds3.bed), bases $(awk '{s+=$3-$2} END{print s}' cds3.bed)"
echo "genes:"; cut -f4 cds_named.bed | sort | uniq -c | sort -rn | head -20
: > gene_records.tsv; n=0
for s in $(awk 'NR>1{print $1}' $W/analysis/pheno.tsv); do
  f=$V/$s.vcf.gz
  [ -f "$f" ] || continue
  bcftools view -H -R cds3.bed "$f" 2>/dev/null \
    | awk -v s="$s" '{dp="."; m=split($9,k,":"); split($10,vv,":");
        for(i=1;i<=m;i++) if(k[i]=="DP") dp=vv[i];
        print s"\t"$1"\t"$2"\t"$7"\t"dp}' >> gene_records.tsv
  n=$((n+1)); [ $((n % 100)) -eq 0 ] && echo "$n samples"
done
echo "samples $n, records $(wc -l < gene_records.tsv)"
