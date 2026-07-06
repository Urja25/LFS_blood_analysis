#!/bin/bash
# Keep rare variants: gnomAD AF_popmax < 0.001 (or missing).
#   Usage: filter_gnomad.sh <input.vcf> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0
input=$1
output=$2
bcftools view -i 'AF_popmax < 0.001 || AF_popmax=="."' $input > $output
