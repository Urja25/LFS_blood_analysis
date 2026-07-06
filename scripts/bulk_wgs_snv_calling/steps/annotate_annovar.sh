#!/bin/bash
# Annotate with refGene, gnomAD (v2.1.1 genome) and avsnp151 via ANNOVAR.
#   Usage: annotate_annovar.sh <input.vcf> <output_prefix>
module load Perl/5.38.2-GCCcore-14.1.0

# ANNOVAR install dir (containing table_annovar.pl) and its humandb; override via env.
ANNOVAR_DIR="${ANNOVAR_DIR:-/path/to/annovar}"
HUMANDB="${HUMANDB:-/path/to/annovar/humandb}"

input_vcf=$1
output_file=$2

perl "$ANNOVAR_DIR/table_annovar.pl" "$input_vcf" "$HUMANDB" \
  -buildver hg19 -remove \
  -protocol refGene,gnomad211_genome,avsnp151 \
  -operation g,f,f \
  -out "$output_file" -vcfinput
