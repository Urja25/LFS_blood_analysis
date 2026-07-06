#!/bin/bash
# =============================================================================
# Submit wrapper: Mutect2 tumour-only calling (LSF)
# -----------------------------------------------------------------------------
#
# Submits one LSF array job per sample in <samples.tsv>, each array spanning
# chromosomes 1-24, calling mutect2_tumorOnly_array.sh as the worker.
#
# Usage:
#   ./submit_mutect2_tumor_only.sh <samples.tsv>
#
# Cohort-agnostic: pass the sample sheet for whichever cohort you're running
# (e.g. the LFS blood sheet, the INFORM sheet, ...). Keep real sample sheets
# out of version control (see samples.tsv.example).
# =============================================================================

set -euo pipefail

# ---- Config -----------------------------------------------------------------
# Sample sheet: positional arg, else env override, else placeholder.
TSV="${1:-${TSV:-/path/to/samples.tsv}}"

# Worker script (defaults to the one sitting next to this wrapper).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKER="${WORKER:-$SCRIPT_DIR/mutect2_tumor_only.sh}"

# LSF resources (override via environment if needed).
MEM="${MEM:-22G}"
QUEUE="${QUEUE:-verylong}"
MAX_CONC="${MAX_CONC:-24}"   # max concurrent chromosomes per sample

# ---- Checks -----------------------------------------------------------------
if [[ ! -f "$TSV" ]]; then
  echo "Usage: $0 <samples.tsv>" >&2
  echo "ERROR: sample sheet not found: $TSV" >&2
  exit 1
fi
if [[ ! -x "$WORKER" && ! -f "$WORKER" ]]; then
  echo "ERROR: worker script not found: $WORKER" >&2
  exit 1
fi

# ---- Submit -----------------------------------------------------------------
# loop over sample IDs in the TSV (skip header if there is one)
awk 'BEGIN{FS="\t"}
  NR==1 && tolower($1) ~ /sample/ {next}
  NF>0 {print $1}
' "$TSV" | while read -r sampleid; do
  [[ -z "$sampleid" ]] && continue
  echo "Submitting tumor-only Mutect2 array for sample $sampleid"

  bsub -M "$MEM" -R "rusage[mem=${MEM}]" -q "$QUEUE" \
    -J "mutect_Tonly_${sampleid}[1-24]%${MAX_CONC}" \
    bash "$WORKER" "$sampleid" "$TSV"
done
