#!/bin/bash
# Keep only PASS variants.
#   Usage: filter_pass.sh <input.vcf[.gz]> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0
input=$1
output=$2
bcftools view -f PASS $input > $output
