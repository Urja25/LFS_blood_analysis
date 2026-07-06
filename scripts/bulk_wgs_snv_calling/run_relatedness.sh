#!/bin/bash
# =============================================================================
# Sample relatedness / kinship QC
# -----------------------------------------------------------------------------
#
# Collects the per-sample final filtered VCFs, merges them into one
# multi-sample VCF, and runs vcftools --relatedness2 to estimate pairwise
# kinship (sample-swap detection / family structure).
#
# INPUT: the per-sample final filtered VCFs in BASE. These are the pipeline's
# last-step output (xyFiltered.vcf) renamed per sample. Set GLOB to match the
# naming you used (e.g. '*_final.vcf' or '*_final_filtered.vcf').
#
# Usage:
#   BASE=/path/to/results GLOB='*_final.vcf' ./run_relatedness.sh
#   (or edit the defaults below)
# =============================================================================

set -euo pipefail

module load SAMtools/1.20-GCC-14.1.0
module load VCFtools/0.1.16-GCC-14.1.0
module load HTSlib/1.20-GCC-14.1.0
module load BCFtools/1.20-GCC-14.1.0

# Parent dir holding the per-sample final VCFs; override via environment.
BASE="${BASE:-/path/to/output/allSamples}"

# Filename pattern for the per-sample final VCFs (set to your naming).
GLOB="${GLOB:-*_final.vcf}"

KINSHIP_DIR=${BASE}/kinship
mkdir -p "$KINSHIP_DIR"
cd "$KINSHIP_DIR"

echo "[INFO] Working in $KINSHIP_DIR"

########################
# 1) Collect final VCFs
########################
for vcf in "${BASE}"/$GLOB; do
  [ -s "$vcf" ] || continue
  echo "[INFO] Linking $(basename "$vcf")"
  ln -s "$vcf" .
done

num=$(ls $GLOB 2>/dev/null | wc -l)
if [ "$num" -eq 0 ]; then
  echo "[ERROR] No files matching '$GLOB' in $BASE." >&2
  echo "        (Have you renamed each sample's final filtered VCF into $BASE?)" >&2
  exit 1
fi

########################
# 2) Compress + index
########################
for vcf in $GLOB; do
  echo "[INFO] bgzip + tabix $vcf"
  bgzip -f "$vcf"
  tabix -p vcf "${vcf}.gz"
done

########################
# 3) Merge into one multi-sample VCF
########################
echo "[INFO] Merging VCFs into all_merged.vcf.gz"
bcftools merge ${GLOB}.gz -Oz -o all_merged.vcf.gz
tabix -p vcf all_merged.vcf.gz

########################
# 4) Run relatedness
########################
echo "[INFO] Running vcftools --relatedness2"
vcftools \
  --gzvcf all_merged.vcf.gz \
  --relatedness2 \
  --out all_relatedness

echo "[INFO] Kinship done. Output:"
echo "  $KINSHIP_DIR/all_relatedness.relatedness2"
