#!/usr/bin/env bash
# Paths and tools. Edit before running.
VCF_DIR=/path/to/per_sample_vcfs            # bgzipped, indexed, one VCF per sample
VCF_DIR_PLAIN=/path/to/per_sample_vcfs_raw  # uncompressed copies, used by the callability scan
WORK=/path/to/working_directory
REF_GTF=$WORK/gencode.v19.annotation.gtf.gz
THREADS=12
CONDA_SH=$HOME/miniconda3/etc/profile.d/conda.sh
CONDA_ENV=gen                                # bcftools, htslib, plink2, snpEff
