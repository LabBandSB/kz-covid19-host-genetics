# kz-covid19-host-genetics

Supporting data for the manuscript
**"Host genetic risk factors associated with COVID-19 susceptibility, severity and post-COVID complications in Kazakhstani patients"**
(Journal of Clinical Medicine, manuscript ID jcm-4684125).

## Cohort
- 303 whole genomes of Kazakhstani individuals with PCR-confirmed SARS-CoV-2 infection
- Recruited at National Research Cardiac Surgery Center, Astana, Kazakhstan

## Data
| File | Description |
|---|---|
| `wgs_postcov_303.vcf.gz` (Releases, v1.0) | Multi-sample VCF, 303 individuals, sample IDs anonymized |
| `wgs_postcov_303.vcf.gz.tbi` | Tabix index |
| `wgs_postcov_303.vcf.gz.md5` | Checksum |

# Analysis code

Code for the polygenic score, candidate variant and interferon pathway analyses of the
Kazakhstani post-COVID whole-genome cohort (Journal of Clinical Medicine, jcm-4684125).

## Order

| Script | Purpose |
|---|---|
| `01_extract.py` | per-sample quality tables |
| `02_genotypes.sh` | genome-wide SNV genotype set; HGI summary statistics |
| `03_qc_pca_gwas.sh` | variant and sample QC, relatedness, ancestry components, genome-wide scans |
| `04_scores.sh` | polygenic scores at four p-value thresholds |
| `05_interferon.sh` | rare variants in 14 type I interferon pathway genes |
| `sensitivity/` | callability masks, clumping grid, locus call counts, gene coverage |

## Requirements

bcftools 1.9 or later, PLINK 2.0, snpEff GRCh37.75, Python 3 (standard library only).
Set paths in `config.sh` before running.

## Genotypes

Build GRCh37 (hg19). A call that is not PASS or has GQ < 20 is set to missing; a site with no
record in a sample's file is taken as homozygous reference.

## Ethics
Approved by the local ethics committee; written informed consent obtained from all participants.
Individual-level clinical data are available from the corresponding author upon reasonable request.

## Contact
Ainur Akilzhanova (corresponding author), National Laboratory Astana, Nazarbayev University
