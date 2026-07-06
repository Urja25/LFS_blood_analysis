#!/bin/bash
# Fix the AF_popmax INFO header so its Type is Float (ANNOVAR writes it as
# String, which breaks numeric filtering in the gnomAD-AF step downstream).
#   Usage: modify_header_gnomad.sh <input.vcf> <output.vcf>
input_vcf=$1
output_vcf=$2
cp "$input_vcf" "$output_vcf"
sed -i '/##INFO=<ID=AF_popmax/s/Type=String/Type=Float/' "$output_vcf"
