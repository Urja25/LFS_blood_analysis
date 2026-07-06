#!/bin/bash
# =============================================================================
# Per-cell BAM slicing (scDNA / HIPSD-seq)
# -----------------------------------------------------------------------------
#
# Slices one cell's reads out of the cellranger possorted BAM by barcode, via
# cellranger-dna bamslice. Runs as an LSF array job, one cell per array index
# (LSB_JOBINDEX = line number in the barcodes file).
#
# Usage (LSF array over cells):
#   WORKING_DIR=/path/to/outs bsub ... -J "[1-N]" ./slice_bam.sh
# =============================================================================

echo + `date` $LSB_JOBNAME started on $HOSTNAME jobID=$LSB_JOBID task=$LSB_JOBINDEX

module load cellranger-dna/1.1.0

# cellranger 'outs/' directory for this sample; override via environment.
working_dir="${WORKING_DIR:-/path/to/cellranger/outs}"

# Barcodes file (one barcode per line; from the cell-definition step).
barcodes="${BARCODES:-$working_dir/barcodes.tsv}"

cell_numb=${LSB_JOBINDEX}
cell_id=$(awk "NR==$cell_numb {print}" "$barcodes")

mkdir -p "$working_dir/bam_sliced"
cd "$working_dir/bam_sliced"

echo "Cell number = $cell_numb"
echo "Cell id = $cell_id"

echo "$cell_id" > cell_id_$cell_numb.csv
echo "library_id,barcodes_csv" > path_cell_id_$cell_numb.csv
echo "${cell_id},cell_id_$cell_numb.csv" >> path_cell_id_$cell_numb.csv

cellranger-dna bamslice --id="${cell_id}" \
                        --csv=path_cell_id_$cell_numb.csv \
                        --bam="$working_dir/possorted_bam.bam" \
                        --localcores=4 \
                        --localmem=20

echo "Done with cellranger bamslice on cell $cell_numb, barcode $cell_id"
rm cell_id_$cell_numb.csv
rm path_cell_id_$cell_numb.csv
cd ..
