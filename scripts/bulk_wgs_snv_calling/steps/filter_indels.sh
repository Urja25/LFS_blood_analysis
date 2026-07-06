#!/bin/bash
# Keep SNVs only (removes indels).
#   Usage: filter_indels.sh <input.vcf> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0
input=$1
output=$2
bcftools view -v snps $input -o $output
