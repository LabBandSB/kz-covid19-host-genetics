#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Genome-wide biallelic SNV genotype set from per-sample variant files, and HGI summary statistics.
# Two genotype rules, applied here and in 05_interferon.sh:
#   a call that is not PASS or has GQ < 20 is set to missing, so it can never become a reference genotype;
#   a site with no record in a sample's file is written as reference by "bcftools merge -0", which does not
#   overwrite an explicit missing call. Applied only to samples with median depth >= 10.
O=$WORK/genotypes
[ -e "$O" ] && { echo "$O exists"; exit 1; }
mkdir -p "$O/ps"
CHR=(chr{1..22} chrX); CH=$(IFS=,; echo "${CHR[*]}")

# samples: median depth >= 10 and all 23 chromosomes present
awk -F'\t' 'NR>1 && $11>=10 {print $1}' "$WORK/extract/sample_qc.tsv" | sort > "$O/candidates.txt"
: > "$O/samples_keep.txt"; : > "$O/samples_dropped.txt"
while read -r s; do
  have=$( (bcftools index -s "$VCF_DIR/$s.vcf.gz" | cut -f1 | grep -xE 'chr([0-9]+|X)' || true) | sort -u | wc -l)
  if [ "$have" -eq 23 ]; then echo "$s" >> "$O/samples_keep.txt"
  else printf '%s\tchromosomes_present=%s\n' "$s" "$have" >> "$O/samples_dropped.txt"; fi
done < "$O/candidates.txt"
echo "samples kept: $(wc -l < "$O/samples_keep.txt")"

export VCF_DIR O CH
xargs -P "$THREADS" -I{} sh -c 'set -e
  bcftools view -v snps -m2 -M2 -r $CH $VCF_DIR/{}.vcf.gz -Ou |
  bcftools +setGT -Ou - -- -t q -n . -i "FILTER!=\"PASS\" || FMT/GQ<20" |
  bcftools annotate -x INFO,^FORMAT/GT -Oz -o $O/ps/{}.vcf.gz
  bcftools index -f $O/ps/{}.vcf.gz' < "$O/samples_keep.txt"

sed "s#^#$O/ps/#; s#\$#.vcf.gz#" "$O/samples_keep.txt" > "$O/ps_list.txt"
bcftools merge -0 -l "$O/ps_list.txt" --threads 8 -Oz -o "$O/merged_snv.vcf.gz"
bcftools index -f "$O/merged_snv.vcf.gz"

# genetic sex from chrX heterozygosity: > 0.3 female, < 0.1 male, otherwise unknown
awk -F'\t' 'NR==FNR {k[$1]=1; next} FNR>1 && ($1 in k) {s=($10>0.3)?2:(($10<0.1)?1:0); print $1"\t"s}' \
    "$O/samples_keep.txt" "$WORK/extract/sample_qc.tsv" | sort > "$O/sex.tsv"
(echo -e "#IID\tSEX"; cat "$O/sex.tsv") > "$O/sex.psam"

plink2 --vcf "$O/merged_snv.vcf.gz" --psam "$O/sex.psam" --split-par b37 \
       --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 --max-alleles 2 \
       --make-pgen --out "$O/gw" --threads 8
plink2 --pfile "$O/gw" --missing --freq --out "$O/gw_qc" --threads 8

# COVID-19 HGI release 7, GRCh37, leave-out 23andMe
cd "$O"
R7=https://storage.googleapis.com/covid19-hg-public/freeze_7/results/20220403/main/sumstats
for P in A2 B2; do
  wget -q -O "hgi_r7_${P}_b37.txt.gz" \
    "$R7/COVID19_HGI_${P}_ALL_leave_23andme_20220403_GRCh37.tsv.gz"
  gzip -t "hgi_r7_${P}_b37.txt.gz"
done
