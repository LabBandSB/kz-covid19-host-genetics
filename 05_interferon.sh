#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Rare variants in 14 type I interferon pathway genes: coding exons +-10 bp from the per-sample
# files, annotated with snpEff GRCh37.75, gnomAD v2.1.1 exomes and ClinVar. Also extracts three
# published variants absent from the SNV set, and looks up the top scan hits in the HGI results.

W=$WORK; O=$W/interferon
A=$VCF_DIR
[ -e $O ] && { echo "$O exists - remove it first"; exit 1; }
mkdir -p $O/ps; cd $O

command -v snpEff >/dev/null || conda install -y -n gen -c conda-forge -c bioconda snpeff
ls -d $CONDA_PREFIX/share/snpeff*/data/GRCh37.75 >/dev/null 2>&1 || snpEff -Xmx8g download -v GRCh37.75
echo "snpEff ready"

zcat $W/gencode.v19.annotation.gtf.gz | awk -F'\t' -v OFS='\t' 'NR==FNR {g[$1]=1; next}
  $3=="CDS" { match($9,/gene_name "[^"]+"/); n=substr($9,RSTART+11,RLENGTH-12); if (n in g) print $1,$4-11,$5+10,n }' \
  $W/ifn_genes.txt - | sort -k1,1 -k2,2n -k3,3n -u > cds_labelled.bed
# dedup on the whole interval, not on chromosome and start alone: GENCODE transcripts share
# exon starts, and keying on start drops the longer interval. Then merge to a non-overlapping set.
sort -k1,1 -k2,2n cds_labelled.bed | awk -v OFS='\t' '
  { if ($1==c && $2<=e) { if ($3>e) e=$3 } else { if (c) print c,b,e; c=$1; b=$2; e=$3 } }
  END { if (c) print c,b,e }' > cds_raw.bed
printf 'chr9\t136132890\t136132930\trs8176719_ABO\nchr3\t45876440\t45876480\trs11385942_3p21\nchrX\t15610330\t15610370\trs2285666_ACE2\n' > known.bed
cat cds_raw.bed known.bed | sort -k1,1 -k2,2n > regions.bed
echo "genes with coding regions: $(cut -f4 cds_labelled.bed | sort -u | wc -l) of $(wc -l < $W/ifn_genes.txt); regions: $(wc -l < regions.bed)"

export A O
xargs -P 12 -I{} sh -c 'set -e
  bcftools view -R $O/regions.bed $A/{}.vcf.gz -Ou |
  bcftools norm -m -any -Ou |
  bcftools +setGT -Ou - -- -t q -n . -i "FILTER!=\"PASS\" || FMT/GQ<20" |
  bcftools annotate -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ -Oz -o $O/ps/{}.vcf.gz
  bcftools index -f $O/ps/{}.vcf.gz' < $W/genotypes/samples_keep.txt 2>&1 | grep -v '^Filled\|^Lines' || true
for s in $(cat $W/genotypes/samples_keep.txt); do [ -s $O/ps/$s.vcf.gz.csi ] || { echo "MISSING output for $s"; exit 1; }; done
sed "s#^#$O/ps/#; s#\$#.vcf.gz#" $W/genotypes/samples_keep.txt > ps_list.txt
bcftools merge -0 -l ps_list.txt -Ou | bcftools norm -m -any -Oz -o merged_raw.vcf.gz
bcftools index -f merged_raw.vcf.gz
echo "samples merged: $(bcftools query -l merged_raw.vcf.gz | wc -l); records: $(bcftools index -n merged_raw.vcf.gz)"

for i in {1..22} X Y; do echo -e "chr$i\t$i"; done > chr_strip.txt
for i in {1..22} X Y; do echo -e "$i\tchr$i"; done > chr_add.txt
sed 's/^chr//' regions.bed > regions_nochr.bed
GN=https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/exomes/gnomad.exomes.r2.1.1.sites.vcf.bgz
bcftools view -R regions_nochr.bed $GN -Ou | bcftools norm -m -any -Ou |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/AF_eas\t%INFO/AF_nfe\n' | sed 's/^/chr/' | bgzip > gnomad.tsv.gz
tabix -s1 -b2 -e2 gnomad.tsv.gz
echo "gnomAD records in regions: $(zcat gnomad.tsv.gz | wc -l)"
wget -q -O clinvar.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz
wget -q -O clinvar.vcf.gz.tbi https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz.tbi
bcftools view -R regions_nochr.bed clinvar.vcf.gz -Ou | bcftools norm -m -any -Ou |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CLNSIG\n' | sed 's/^/chr/' | bgzip > clinvar.tsv.gz
tabix -s1 -b2 -e2 clinvar.tsv.gz
echo "ClinVar records in regions: $(zcat clinvar.tsv.gz | wc -l)"
cat > hdr.txt <<'EOF'
##INFO=<ID=gnomAD_AF,Number=1,Type=Float,Description="gnomAD v2.1.1 exomes AF">
##INFO=<ID=gnomAD_EAS,Number=1,Type=Float,Description="gnomAD v2.1.1 exomes AF, East Asian">
##INFO=<ID=gnomAD_NFE,Number=1,Type=Float,Description="gnomAD v2.1.1 exomes AF, non-Finnish European">
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar clinical significance">
EOF

bcftools annotate -a gnomad.tsv.gz -h hdr.txt -c CHROM,POS,REF,ALT,gnomAD_AF,gnomAD_EAS,gnomAD_NFE merged_raw.vcf.gz -Ou |
  bcftools annotate -a clinvar.tsv.gz -c CHROM,POS,REF,ALT,CLNSIG -Ou |
  bcftools annotate --rename-chrs chr_strip.txt -Ov > tmp_nochr.vcf
snpEff -Xmx8g -noStats -canon GRCh37.75 tmp_nochr.vcf | bcftools annotate --rename-chrs chr_add.txt -Oz -o annotated.vcf.gz
bcftools index -f annotated.vcf.gz; rm -f tmp_nochr.vcf

bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\t%INFO/gnomAD_AF\t%INFO/gnomAD_EAS\t%INFO/gnomAD_NFE\t%INFO/CLNSIG[\t%GT]\n' \
  annotated.vcf.gz | sed '1s/\[[0-9]*\]//g; 1s/:GT//g; 1s/^# *//' > ifn_variants.tsv
echo "variant rows: $(($(wc -l < ifn_variants.tsv)-1))"

for P in A2 B2; do
  F=$(ls $W/genotypes/hgi_*_${P}_b37.txt.gz)
  cat $W/analysis/gwas_crit.top.tsv $W/analysis/gwas_sev.top.tsv | awk -F'\t' 'NR>1 && $1!="CHROM" {print $1":"$2}' | sort -u > top_keys.txt
  zcat $F | awk -F'\t' -v P=$P 'NR==FNR {k[$1]=1; next} FNR==1 {print "pheno\t"$0; next} (($1":"$2) in k) {print P"\t"$0}' top_keys.txt - \
    > hgi_lookup_${P}.tsv
  echo "HGI $P: $(($(wc -l < hgi_lookup_${P}.tsv)-1)) of $(wc -l < top_keys.txt) top-hit positions found"
done
echo "step 4 done"
