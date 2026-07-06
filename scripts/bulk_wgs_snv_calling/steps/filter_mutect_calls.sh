#!/bin/bash
# FilterMutectCalls + assemble per-chromosome VCFs into one sample VCF.
# Runs LearnReadOrientationModel on the per-chr f1r2 outputs, applies
# FilterMutectCalls per chromosome, then merges. Used for both calling modes.
#   Usage: filter_mutect_calls.sh <output_path> <sampleid>

module load GATK/4.6.1.0-Temurin-21.0.3_9
module load SAMtools/1.20-GCC-14.1.0
module load BCFtools/1.20-GCC-14.1.0
module load BEDTools/2.31.1-GCC-14.1.0

# Per-chromosome reference fastas (<chr>.fa); override via environment.
REF_DIR="${REF_DIR:-/path/to/hg19/Single_chromosomes}"

output_path=$1
id=$2
tmp_dir=$output_path/tmp
mkdir -p $tmp_dir

# Collect per-chromosome f1r2 inputs for the read-orientation model
all_f1r2_input=`for chromosome in {1..22}; do
       printf -- "-I $output_path/${chromosome}-f1r2.tar.gz "; done`

gatk LearnReadOrientationModel --tmp-dir $tmp_dir $all_f1r2_input -O $output_path/read-orientation-model.tar.gz

for chromosome in {1..22} X Y; do
  refData=${REF_DIR}/${chromosome}.fa
  gatk FilterMutectCalls --ob-priors $output_path/read-orientation-model.tar.gz -R $refData -V $output_path/${chromosome}.mu2.vcf -O $output_path/${chromosome}.filtered.vcf.gz
done

if [ -f "$output_path/vcf_files.list" ]; then
  rm $output_path/vcf_files.list
fi

touch $output_path/vcf_files.list
for chromosome in {1..22} X Y; do
  echo $output_path/${chromosome}.filtered.vcf.gz >> $output_path/vcf_files.list
done

gatk MergeVcfs -I $output_path/vcf_files.list -O $output_path/${id}.vcf.gz
