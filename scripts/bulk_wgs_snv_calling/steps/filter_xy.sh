#!/bin/bash
# Remove variants on chrX / chrY.
#   Usage: filter_xy.sh <input.vcf> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0
input_vcf=$1
output_vcf=$2
bcftools view -t ^X,Y $input_vcf -o $output_vcf
