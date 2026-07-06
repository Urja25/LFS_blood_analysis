#!/bin/bash
# Annotate variants with dbSNP IDs (GATK VariantAnnotator).
#   Usage: variant_annotator.sh <input.bam> <input.vcf> <output.vcf>
module load GATK/4.6.1.0-Temurin-21.0.3_9

# Whole-genome reference fasta and dbSNP; override via environment.
REF="${REF:-/path/to/hg19/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa}"
DBSNP="${DBSNP:-/path/to/hg19/dbSNP/00-All.vcf.gz}"

input_bam=$1
input_vcf=$2
output_vcf=$3

export JAVA_OPTS="-Xmx4G"   # JVM heap

gatk VariantAnnotator \
  -R "$REF" \
  -I "$input_bam" \
  -V "$input_vcf" \
  -O "$output_vcf" \
  --dbsnp "$DBSNP"
