#!/bin/bash
# Extract exonic, non-synonymous variants in blood-cancer driver genes.
#   Usage: check_blood_drivers.sh <input.vcf> <output.vcf>
module load BCFtools/1.20-GCC-14.1.0

# Gene list (one gene symbol per line); defaults to the bundled resource.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GENELIST="${GENELIST:-$SCRIPT_DIR/../resources/blood_driver_list.txt}"

input_vcf=$1
output_vcf=$2

# Read gene symbols into an array
mapfile -t genes < "$GENELIST"

# Build an OR filter across the driver genes
filter_expr=""
for gene in "${genes[@]}"; do
    filter_expr+="INFO/Gene.refGene=\"$gene\" | "
done
filter_expr="${filter_expr% | }"

# Driver-gene, exonic, non-synonymous variants
bcftools view -i "$filter_expr & INFO/Func.refGene=='exonic' & INFO/ExonicFunc.refGene!='synonymous SNV'" "$input_vcf" -o "$output_vcf"

bcftools view -i "INFO/Func.refGene=='exonic' & INFO/ExonicFunc.refGene!='synonymous_SNV'" "$output_vcf" -o "${output_vcf}_exonic"

bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/Gene.refGene\t%INFO/Func.refGene\t%INFO/ExonicFunc.refGene\t%FORMAT\n' "${output_vcf}_exonic" > "${output_vcf}_exonic_table"
