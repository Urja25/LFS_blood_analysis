#!/bin/bash
# =============================================================================
# Mutect2 somatic-variant filtering pipeline (orchestrator)
# -----------------------------------------------------------------------------
#
# Chains the post-calling filtering steps for a single sample's Mutect2 output.
# Each step is submitted as an LSF job and waited on before the next; steps
# whose output already exists are skipped, so the pipeline is resumable.
# Used for BOTH tumour-only and matched tumour/normal calls.
#
# Steps (each a script under steps/):
#   1. FilterMutectCalls + assemble per-chromosome VCFs   (filter_mutect_calls.sh)
#   2. keep PASS variants                                 (filter_pass.sh)
#   3. annotate with dbSNP                                (variant_annotator.sh)
#   4. annotate with gnomAD + refGene (ANNOVAR)           (annotate_annovar.sh)
#   5. fix VCF header                                     (modify_header_gnomad.sh)
#   6. extract blood cancer driver-gene variants          (check_blood_drivers.sh)
#   7. remove indels                                      (filter_indels.sh)
#   8. filter known SNPs                                  (filter_known_snps.sh)
#   9. keep gnomAD AF < 0.001                             (filter_gnomad.sh)
#  10. remove chrX / chrY variants                        (filter_xy.sh)
#
# (A repeat-region filtering step exists but is intentionally omitted here.)
#
# Usage:
#   ./filter_pipeline.sh <sampleid> <output_parent_dir> <sample_bam>
# =============================================================================

id="${1:-}"
dirpath="${2:-}"
samplebam="${3:-}"
if [[ -z "$id" || -z "$dirpath" || -z "$samplebam" ]]; then
  echo "Usage: $0 <sampleid> <output_parent_dir> <sample_bam>" >&2
  exit 1
fi

# Directory holding the per-step scripts (defaults to steps/ next to this file)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEPS="${STEPS:-$SCRIPT_DIR/steps}"

if [ ! -d ${dirpath}/${id} ]; then
  mkdir ${dirpath}/${id}
fi
output_path=${dirpath}/${id}

## 1) FilterMutectCalls + assemble the per-chromosome files
if [ ! -f ${output_path}/${id}.vcf.gz ]; then
  bsub -M 5G -R "rusage[mem=5G]" -J filterMutectCalls_assemble_${id} -q verylong -W 200:00 "bash $STEPS/filter_mutect_calls.sh $output_path $id"
  bwait -w "ended(filterMutectCalls_assemble_${id})" -t 20000
fi

## 2) keep only variants with PASS
genotyped_vcf=${output_path}/${id}.vcf.gz
if [ ! -f ${output_path}/${id}_PASS.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q long -J getPass_${id} "bash $STEPS/filter_pass.sh $genotyped_vcf ${output_path}/${id}_PASS.vcf"
  bwait -w "ended(getPass_${id})" -t 20000
fi

## 3) annotate with dbSNP database
if [ ! -f ${output_path}/${id}_PASS_anno.vcf ]; then
  bsub -M 50G -R "rusage[mem=50G]" -q verylong -W 200:00 -J annoSNP_${id} "bash $STEPS/variant_annotator.sh $samplebam ${output_path}/${id}_PASS.vcf ${output_path}/${id}_PASS_anno.vcf"
  bwait -w "ended(annoSNP_${id})" -t 20000
fi

## 4) annotate with gnomAD and refGene (ANNOVAR)
if [ ! -f ${output_path}/${id}_anno.vcf.hg19_multianno.vcf ]; then
  bsub -M 50G -R "rusage[mem=50G]" -q verylong -W 200:00 -J annotate_${id} "bash $STEPS/annotate_annovar.sh ${output_path}/${id}_PASS_anno.vcf ${output_path}/${id}_anno.vcf"
  bwait -w "ended(annotate_${id})" -t 20000
fi

## 5) change header info
if [ ! -f ${output_path}/${id}_anno_changedHeader.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q verylong -W 200:00 -J changeHeader_${id} "bash $STEPS/modify_header_gnomad.sh ${output_path}/${id}_anno.vcf.hg19_multianno.vcf ${output_path}/${id}_anno_changedHeader.vcf"
  bwait -w "ended(changeHeader_${id})" -t 20000
fi

## 6) separate VCF with variants in blood cancer driver genes
if [ ! -f ${output_path}/${id}_bloodDrivers.vcf ]; then
  bsub -M 3G -R "rusage[mem=3G]" -q medium -J checkDrivers_${id} "bash $STEPS/check_blood_drivers.sh ${output_path}/${id}_anno_changedHeader.vcf ${output_path}/${id}_bloodDrivers.vcf"
  bwait -w "ended(checkDrivers_${id})" -t 20000
fi

## 7) remove indels
if [ ! -f ${output_path}/indelsFiltered.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q long -J filterIndels_${id} "bash $STEPS/filter_indels.sh ${output_path}/${id}_anno_changedHeader.vcf ${output_path}/indelsFiltered.vcf"
  bwait -w "ended(filterIndels_${id})" -t 20000
fi

## 8) filter out known SNPs
if [ ! -f ${output_path}/SNPsFiltered.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q long -J filterSNPs_${id} "bash $STEPS/filter_known_snps.sh ${output_path}/indelsFiltered.vcf ${output_path}/SNPsFiltered.vcf"
  bwait -w "ended(filterSNPs_${id})" -t 20000
fi

## 9) keep only variants with gnomAD AF < 0.001
if [ ! -f ${output_path}/gnomadFiltered.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q long -J filterGnomad_${id} "bash $STEPS/filter_gnomad.sh ${output_path}/SNPsFiltered.vcf ${output_path}/gnomadFiltered.vcf"
  bwait -w "ended(filterGnomad_${id})" -t 20000
fi

## 10) remove variants on X or Y chromosome
if [ ! -f ${output_path}/xyFiltered.vcf ]; then
  bsub -M 5G -R "rusage[mem=5G]" -q medium -J filterXY_${id} "bash $STEPS/filter_xy.sh ${output_path}/gnomadFiltered.vcf ${output_path}/xyFiltered.vcf"
  bwait -w "ended(filterXY_${id})" -t 20000
fi
