#!/bin/bash
# =============================================================================
# Mutect2 somatic SNV/indel calling — matched tumour/normal (paired) mode
# -----------------------------------------------------------------------------
#
# Runs GATK Mutect2 in matched tumour-vs-normal mode, one chromosome per
# array-job index, using a panel of normals. The normal sample name (-normal)
# is read from the normal BAM's @RG SM: tag at runtime. Designed to run as an
# LSF array job (chromosomes 1-24, where 23 = X and 24 = Y).
#
# Usage:
#   bsub ... "mutect2_tumor_normal_array.sh <sampleid> <samples.tsv>"
#
# samples.tsv columns (tab-separated, optional header):
#   1:sampleid  2:sex  3:age  4:tumour_bam  5:normal_bam  6:depth
# Only columns 1, 4 and 5 are read by this script. Keep real sample sheets
# out of version control (see samples.matched.tsv.example).
# =============================================================================

set -euo pipefail

module load GATK/4.6.1.0-Temurin-21.0.3_9
module load SAMtools/1.20-GCC-14.1.0

########################
# CONFIG
########################
# Paths default to placeholders; override via environment or a submit wrapper.
OUT_BASE="${OUT_BASE:-/path/to/output/allSamples_matched}"
PON="${PON:-/path/to/somatic-b37-Mutect2-WGS-panel-b37.vcf}"
REF_DIR="${REF_DIR:-/path/to/hg19/Single_chromosomes}"   # per-chromosome <chr>.fa

########################
# INPUTS
########################
sampleid="${1:-}"
TSV="${2:-}"
if [[ -z "$sampleid" || -z "$TSV" ]]; then
  echo "Usage: $0 <sampleid> <samples.tsv>" >&2
  exit 1
fi

if [[ ! -f "$TSV" ]]; then
  echo "ERROR: TSV file not found: $TSV" >&2
  exit 1
fi

if [[ ! -f "$PON" ]]; then
  echo "ERROR: panel of normals not found: $PON" >&2
  exit 1
fi

# find TSV row (handles headerless TSV; skips a header if present)
row=$(
  awk -v s="$sampleid" 'BEGIN{FS=OFS="\t"}
    NR==1 && tolower($1) ~ /sample/ {next}
    $1==s {print; exit}
  ' "$TSV"
)

if [[ -z "$row" ]]; then
  echo "ERROR: sampleid $sampleid not found in $TSV" >&2
  exit 1
fi

# Columns: 1:sampleid 2:sex 3:age 4:tumour_bam 5:normal_bam 6:depth
tumor_bam=$(echo "$row"  | awk 'BEGIN{FS="\t"} {print $4}')
normal_bam=$(echo "$row" | awk 'BEGIN{FS="\t"} {print $5}')

if [[ -z "$tumor_bam" || -z "$normal_bam" ]]; then
  echo "ERROR: could not parse tumor/normal BAMs from TSV row:" >&2
  echo "$row" >&2
  exit 1
fi

########################
# NORMAL SAMPLE NAME (SM tag)
########################
normal_sample_name=$(
  samtools view -H "$normal_bam" \
  | awk -F'\t' '$1=="@RG"{
      for(i=1;i<=NF;i++){
        if($i ~ /^SM:/){
          sub(/^SM:/,"",$i);
          print $i; exit
        }
      }
    }'
)

if [[ -z "${normal_sample_name}" ]]; then
  normal_sample_name="${sampleid}_normal"
  echo "WARN: could not find SM tag in $normal_bam; using $normal_sample_name" >&2
fi

output_path="${OUT_BASE}/${sampleid}"
mkdir -p "$output_path"

########################
# TEMP (per task)
########################
jobtag="${LSB_JOBID:-manual}_idx${LSB_JOBINDEX:-NA}"
TMPDIR="$output_path/tmp/${jobtag}"
mkdir -p "$TMPDIR"
export TMPDIR
export USE_JDK_DEFLATER=true
export USE_JDK_INFLATER=true

########################
# CHROM INDEX
########################
chromosome="${LSB_JOBINDEX:-}"
if [[ -z "$chromosome" ]]; then
  echo "ERROR: LSB_JOBINDEX not set (this script must run as an array job)" >&2
  exit 1
fi

if [[ "$chromosome" == "23" ]]; then chromosome="X"; fi
if [[ "$chromosome" == "24" ]]; then chromosome="Y"; fi

refData="${REF_DIR}/${chromosome}.fa"
if [[ ! -f "$refData" ]]; then
  echo "ERROR: reference fasta not found: $refData" >&2
  exit 1
fi

########################
# RUN MUTECT2 (paired mode)
########################
JAVA_TMP="$TMPDIR"

gatk --java-options "-Djava.io.tmpdir=$JAVA_TMP \
  -Dsamjdk.use_async_io_read_samtools=false \
  -Dsamjdk.use_async_io_write_samtools=true \
  -Dsamjdk.use_async_io_write_tribble=false \
  -Dsamjdk.compression_level=2" \
  Mutect2 \
  --tmp-dir "$JAVA_TMP" \
  -R "$refData" \
  -L "$chromosome" \
  -I "$tumor_bam" \
  -I "$normal_bam" \
  -normal "$normal_sample_name" \
  -A ReadPosRankSumTest -A FisherStrand -A RMSMappingQuality \
  -A MappingQualityRankSumTest -A StrandOddsRatio -A Coverage \
  --f1r2-tar-gz "$output_path/${chromosome}-f1r2.tar.gz" \
  --panel-of-normals "$PON" \
  -O "$output_path/${chromosome}.mu2.vcf"
