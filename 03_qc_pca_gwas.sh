#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# Variant and sample QC, relatedness, ancestry components, exploratory genome-wide scans,
# and genotypes of the published candidate variants.
G=$WORK/genotypes/gw; O=$WORK/analysis
[ -e "$O" ] && { echo "$O exists"; exit 1; }
mkdir -p "$O"; cd "$O"
H="python3 $(dirname "$0")/helpers.py"
P2="plink2 --threads $THREADS"

$P2 --pfile "$G" --autosome --maf 0.01 --geno 0.05 --hwe 1e-6 --make-pgen --out qc
$P2 --pfile qc --maf 0.05 --indep-pairwise 500kb 0.1 --out prune
$P2 --pfile qc --extract prune.prune.in --make-king-table --king-table-filter 0.0884 --out king
$P2 --pfile qc --extract prune.prune.in --king-cutoff 0.0884 --out unrel
$P2 --pfile qc --extract prune.prune.in --keep unrel.king.cutoff.in.id --pca 10 --out pca
$P2 --pfile qc --extract prune.prune.in --missing sample-only --het --out sampleqc

$H covar pca.eigenvec "$WORK/pheno_covar.tsv" covar.tsv pheno.tsv
COV="--covar covar.tsv --covar-name age,sex_clin,PC1-PC5 --covar-variance-standardize"

# severe or critical vs mild or moderate (logistic, Firth fallback); four-level severity (linear)
$P2 --pfile qc --keep pheno.tsv --maf 0.05 --pheno pheno.tsv --pheno-name crit $COV \
    --glm firth-fallback hide-covar cols=+a1freq --out gwas
$P2 --pfile qc --keep pheno.tsv --maf 0.05 --pheno pheno.tsv --pheno-name sev $COV \
    --glm hide-covar cols=+a1freq --out gwas
$H gwas gwas.crit.glm.logistic.hybrid gwas_crit
$H gwas gwas.sev.glm.linear gwas_sev

# published candidate variants
F=$(ls "$WORK"/genotypes/hgi_*_A2_b37.txt.gz)
$H rsids "$F" "$G.pvar" "$WORK/covid_snps.txt" cand_ids.txt
$P2 --pfile "$G" --extract cand_ids.txt --export A --out candidates
