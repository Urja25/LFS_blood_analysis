#!/bin/bash
# =============================================================================
# Driver: run the filtering pipeline across every sample in a sheet (LSF)
# -----------------------------------------------------------------------------
#
# Submits one filter_pipeline.sh job per sample listed in <samples.tsv>.
#
# Usage:
#   ./run_filter_pipeline_all.sh <samples.tsv>
#
# samples.tsv columns (tab/space-separated):
#   1:sampleid  2:sex  3:age  4:tumour_bam  5:normal_bam  6:depth
# Only columns 1 and 4 are used here. Keep real sheets out of version control.
# =============================================================================

set -euo pipefail

# ---- Config -----------------------------------------------------------------
# Sample sheet: positional arg, else env override, else placeholder.
filename="${1:-${TSV:-/path/to/samples.tsv}}"

# Output parent dir for per-sample filtering results.
dirpath="${OUT_BASE:-/path/to/output/allSamples}"

# Orchestrator (defaults to the one sitting next to this driver).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE="${PIPELINE:-$SCRIPT_DIR/filter_pipeline.sh}"

# LSF resources (override via environment if needed).
MEM="${MEM:-5G}"
QUEUE="${QUEUE:-verylong}"
WALLTIME="${WALLTIME:-200:00}"

# ---- Checks -----------------------------------------------------------------
if [[ ! -f "$filename" ]]; then
  echo "Usage: $0 <samples.tsv>" >&2
  echo "ERROR: sample sheet not found: $filename" >&2
  exit 1
fi

# ---- Submit -----------------------------------------------------------------
# go through each sample in the sheet
while read -r sampleid sex age samplebam refbam depth; do
  [[ -z "${sampleid:-}" ]] && continue
  # skip a header row if present
  [[ "${sampleid,,}" == sample* ]] && continue

  bsub -M "$MEM" -R "rusage[mem=${MEM}]" -q "$QUEUE" -W "$WALLTIME" \
    -J "${sampleid}_mutect_filterPipeline" \
    "bash $PIPELINE $sampleid $dirpath $samplebam"

done < "$filename"
