#!/bin/bash
# Keep only variants NOT in dbSNP (INFO/DB=0), i.e. remove known SNPs.
#   Usage: filter_known_snps.sh <input.vcf> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0
input_vcf=$1
output_vcf=$2
bcftools view -i 'INFO/DB=0' $input_vcf -o $output_vcf
