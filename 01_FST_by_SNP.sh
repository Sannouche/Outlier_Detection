#!/bin/bash

# Calculated Weir & Cockerham Fst by SNPs
# Run this script from SR_popgen_analysis directory using :
# srun -c 2 --mem=10G -p small --time=1-00:00:00 -J 03_FstbySNP -o 99_log/03_FstbySNP_%j.log 01_Scripts/01_FST_by_SNP.sh VCF & 

#VARIABLES
VCF=$1

#MODULE
module load vcftools

# Perform vcf pairwise by Estuary zones
vcftools --gzvcf $VCF --weir-fst-pop 02_infos/freshwater.list --weir-fst-pop 02_infos/saltwater.list --out 03_Fst/Fresh_v_Salt