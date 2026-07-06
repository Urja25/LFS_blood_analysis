#!/bin/bash
# =============================================================================
# Per-cell clean-BAM + binned readcounts (scDNA / HIPSD-seq)
# -----------------------------------------------------------------------------
#
# For one cell: filters + sorts its sliced BAM, runs flagstat (before/after),
# and generates binned read counts with HMMcopy readCounter. Runs as an LSF
# array job, one cell per array index.
#
# Usage (LSF array over cells):
#   bsub ... -J "[1-N]" ./hmmcopy_prepare.sh -o <outs_dir> -b <bin_kb>
# =============================================================================

while getopts o:b: option; do
  case "${option}" in
    o) directory=${OPTARG};;
    b) binsize=${OPTARG};;
  esac
done

module load samtools/1.9

# HMMcopy readCounter binary (build from shahcompbio/hmmcopy_utils); override via env.
READCOUNTER="${READCOUNTER:-/path/to/hmmcopy_utils/bin/readCounter}"

working_dir=$directory
cell_numb=${LSB_JOBINDEX}
bin_kb=$binsize
bin=${bin_kb}000

# Barcodes file (one per line; from the cell-definition step).
barcodes="${BARCODES:-$working_dir/barcodes.tsv}"
cell_id=$(awk "NR==$cell_numb {print}" "$barcodes")

echo "Cell number = $cell_numb"
echo "Cell id = $cell_id"

clean_bam_FOLDER="$working_dir/clean_bam"
FLAGSTAT_FOLDER="$working_dir/flagstat"
mkdir -p "$clean_bam_FOLDER" "$FLAGSTAT_FOLDER"

CELL_BAM="${working_dir}/bam_sliced/${cell_id}/outs/subsets/${cell_id}.bam"
CLEAN_BAM="${working_dir}/clean_bam/${cell_id}.filtered.bam"
CLEAN_SAM="${working_dir}/clean_bam/${cell_id}.filtered.sam"
CLEAN_SORT_BAM="${working_dir}/clean_bam/${cell_id}.filtered.sorted.bam"

# Keep header + reads passing -F 3844 (drop unmapped, secondary, QC-fail,
# duplicate, supplementary) with MAPQ >= 30.
samtools view -H "$CELL_BAM" > "$CLEAN_SAM"
samtools view -F 3844 -q 30 "$CELL_BAM" >> "$CLEAN_SAM"
samtools view -bS "$CLEAN_SAM" > "$CLEAN_BAM"
samtools sort "$CLEAN_BAM" -o "$CLEAN_SORT_BAM"
samtools index "$CLEAN_SORT_BAM"
samtools flagstat "$CLEAN_SORT_BAM" > "${FLAGSTAT_FOLDER}/flagstat.${cell_id}.filtered.txt"
samtools flagstat "$CELL_BAM"       > "${FLAGSTAT_FOLDER}/flagstat.${cell_id}.original.txt"
rm "$CLEAN_SAM"
rm "$CLEAN_BAM"

outdir="${working_dir}/readcount_filtered_bam/bin_${bin_kb}kb"
mkdir -p "$outdir"
cd "$outdir"

SEGMENT_FILE="readcounts.${bin_kb}kb.cell_bc_${cell_id}.seg"

"$READCOUNTER" -q 30 -w "${bin}" \
  -c chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY \
  "${CLEAN_SORT_BAM}" > "$SEGMENT_FILE"

echo "Done with readCounter ${bin_kb}kb window on cell ${cell_id}"
