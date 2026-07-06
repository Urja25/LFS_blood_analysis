#!/bin/bash
# =============================================================================
# Alignment: cellranger-atac count (scDNA / HIPSD-seq)
# -----------------------------------------------------------------------------
#
# Step 1 of the scDNA workflow: aligns the renamed FASTQs for one sample with
# cellranger-atac, producing the 'outs/' directory (possorted BAM, fragments,
# etc.) consumed by the downstream steps (cell definition -> slice -> clean).
#
# Usage:
#   ./run_cellranger.sh <output_id> <fastqs_dir> <comma_separated_sample_ids>
#
# Typically submitted to LSF, e.g.:
#   bsub -R "rusage[mem=200G]" -q verylong ./run_cellranger.sh \
#        SAMPLE_output /path/to/fastq_renamed AS-000001,AS-000002
# (cellranger also self-distributes its stages via --jobmode; see JOBMODE.)
# =============================================================================

module load cellranger-atac/2.1.0

id="${1:-}"
fastqs="${2:-}"
sample_ids="${3:-}"
if [[ -z "$id" || -z "$fastqs" || -z "$sample_ids" ]]; then
  echo "Usage: $0 <output_id> <fastqs_dir> <comma_separated_sample_ids>" >&2
  exit 1
fi

# cellranger-arc GRCh38 reference (download from 10x Genomics); override via env.
REFERENCE="${REFERENCE:-/path/to/refdata-cellranger-arc-GRCh38-2020-A-2.0.0}"
# LSF jobmode template for cellranger's own job submission; override via env.
JOBMODE="${JOBMODE:-/path/to/lsf.template}"
LOCALCORES="${LOCALCORES:-20}"
LOCALMEM="${LOCALMEM:-200}"

cellranger-atac count \
  --id="$id" \
  --reference="$REFERENCE" \
  --fastqs="$fastqs" \
  --sample="$sample_ids" \
  --jobmode="$JOBMODE" \
  --localcores="$LOCALCORES" \
  --localmem="$LOCALMEM"
