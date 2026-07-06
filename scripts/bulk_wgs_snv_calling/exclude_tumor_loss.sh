#!/bin/bash
# =============================================================================
# Exclude tumour copy-number loss regions from a blood-vs-tumour VCF
# -----------------------------------------------------------------------------
# Author : Urja  <YEAR>
#
# Builds a BED of tumour copy-number loss regions from an ichorCNA .seg.txt,
# then removes variants that fall in those regions from a blood-vs-tumour VCF
# (bedtools intersect -v). This avoids artefactual blood-tumour differences
# driven by copy-number loss in the tumour. Applied to the blood-vs-tumour
# comparisons (LFS01, GBM, INFORM).
#
# Loss definition (strictCN, clonal loss only):
#   subclone.status == FALSE  AND  Corrected_Copy_Number <= 1.5
#   -> keeps subclonal losses and neutral/gain regions.
#
# ichorCNA .seg.txt columns used:
#   $2 = chr   $3 = start   $4 = end
#   $9 = subclone.status (FALSE = clonal)   $11 = Corrected_Copy_Number
#
# Usage:
#   ./exclude_tumor_loss.sh <tumor.seg.txt> <blood_vs_tumor.vcf> <output.vcf>
# =============================================================================

set -euo pipefail
module load BEDTools/2.31.1-GCC-14.1.0

seg="${1:-}"
vcf="${2:-}"
out="${3:-}"
if [[ -z "$seg" || -z "$vcf" || -z "$out" ]]; then
  echo "Usage: $0 <tumor.seg.txt> <blood_vs_tumor.vcf> <output.vcf>" >&2
  exit 1
fi
if [[ ! -f "$seg" || ! -f "$vcf" ]]; then
  echo "ERROR: seg file or VCF not found" >&2
  exit 1
fi

bed="${out%.vcf}.tumorLoss.bed"

# ---- Define tumour loss regions (strictCN: clonal loss only) -----------------
awk 'NR>1 && $9=="FALSE" && $11<=1.5 {print $2"\t"$3"\t"$4}' "$seg" > "$bed"

# ---- Remove variants in loss regions ----------------------------------------
bedtools intersect -v -header -a "$vcf" -b "$bed" > "$out"

echo "[INFO] Loss regions BED : $bed"
echo "[INFO] Filtered VCF     : $out"
