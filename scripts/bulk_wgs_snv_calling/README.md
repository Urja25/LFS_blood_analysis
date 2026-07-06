# Bulk WGS somatic SNV calling and filtering

Somatic single-nucleotide variant (SNV) and indel calling from bulk
whole-genome sequencing with GATK Mutect2, followed by a multi-step
post-calling filter. Applied to blood and cancer samples across three
cohorts (LFS, GBM, INFORM). Genome build is hg19/b37 throughout.

## Workflow

### 1. Tumour-only calling (blood)

Somatic calling in each blood sample without a matched comparator, using
Mutect2 tumour-only mode against a panel of normals.

- `mutect2_tumor_only.sh` — per-sample, per-chromosome caller (LSF array, chr 1-24)
- `submit_mutect2_tumor_only.sh <samples.tsv>` — submits one array per sample
- sheet: `samples.tsv.example` (5 columns)

### 2. Kinship / relatedness test

Merge the per-sample call sets and estimate pairwise kinship to detect related
individuals and sample swaps. Relatives identified here inform the paired
design in stage 3(b).

- `run_relatedness.sh` — merges the `<sample>_final.vcf` files and runs
  `vcftools --relatedness2`
- input: the final filtered VCFs (see stage 4)

### 3. Matched (paired) calling

Where a comparator sample is available, call in Mutect2 paired mode. The
comparator (column 5 of the matched sheet) differs by design:

- **(a) blood vs tumour** — comparator is the individual's tumour. Regions of
  clonal copy-number loss in the tumour are excluded afterwards (see
  *Tumour-loss exclusion*), to avoid artefactual blood-specific calls.
- **(b) blood vs related blood** — comparator is a related individual's blood,
  identified by the kinship test (stage 2).
- **(c) blood vs blood, longitudinal** — comparator is an earlier time point's
  blood from the same individual, where longitudinal samples exist.

- `mutect2_tumor_normal_array.sh` — paired caller (LSF array, chr 1-24)
- `submit_mutect2_tumor_normal.sh <samples.tsv>` — submits one array per sample
- sheet: `samples.matched.tsv.example` (6 columns; column 5 = comparator BAM)

### 4. Post-calling filtering

Each call set is filtered through a resumable multi-step pipeline:
FilterMutectCalls + merge, keep PASS, dbSNP annotation, gnomAD + refGene
(ANNOVAR) annotation, header fix, blood-driver-gene extraction, indel removal,
known-SNP removal, gnomAD AF < 0.001, and chrX/Y removal.

- `filter_pipeline.sh <sampleid> <output_parent_dir> <sample_bam>` — orchestrator
- `run_filter_pipeline_all.sh <samples.tsv>` — runs it across a sheet
- `steps/` — the ten step scripts

The final per-sample VCF (the last step's `xyFiltered.vcf`) is renamed to
`<sample>_final.vcf`; these feed the kinship test (stage 2).

### Tumour-loss exclusion (blood-vs-tumour only)

For the blood-vs-tumour design (3a), variants in tumour clonal copy-number
loss regions are removed. Loss regions are read from the tumour's ichorCNA
`.seg.txt` (strictCN definition: `subclone.status == FALSE` and
`Corrected_Copy_Number <= 1.5`).

- `exclude_tumor_loss.sh <tumor.seg.txt> <blood_vs_tumor.vcf> <output.vcf>`
- Requires the ichorCNA copy-number pipeline (`../bulk_wgs_cna_calling/`) to
  have been run on the tumour.
- Applies only to LFS01, GBM, and INFORM (cohorts with matched tumour CN
  profiles), not the tumour-only samples.

## Requirements

Tools (loaded via `module load` in the scripts): GATK 4.6.1.0, SAMtools 1.20,
BCFtools 1.20, BEDTools 2.31.1, HTSlib 1.20, VCFtools 0.1.16, Perl 5.38, and
ANNOVAR.

Reference files (not committed — obtain these and point the paths at them):

- Per-chromosome reference fastas `<chr>.fa` — used by Mutect2 and
  FilterMutectCalls (`REF_DIR`)
- Whole-genome reference fasta (`Homo_sapiens.GRCh37.75...`) — used by
  VariantAnnotator (`REF`)
- Mutect2 panel of normals (`somatic-b37-Mutect2-WGS-panel-b37.vcf`, ~695 MB) —
  GATK resource bundle (`PON`)
- dbSNP VCF (`00-All.vcf.gz`) (`DBSNP`)
- ANNOVAR install and humandb with `refGene`, `gnomad211_genome`, `avsnp151`
  (`ANNOVAR_DIR`, `HUMANDB`)

## Configuration

All machine-specific paths are environment-overridable placeholders
(`${VAR:-/path/to/...}`). Set them before running, or edit the defaults at the
top of each script.

| Variable | Used by | Meaning |
| --- | --- | --- |
| `REF_DIR` | callers, filter_mutect_calls | dir of per-chromosome fastas |
| `PON` | callers | Mutect2 panel of normals |
| `OUT_BASE` | callers, driver | output parent directory |
| `REF` | variant_annotator | whole-genome fasta |
| `DBSNP` | variant_annotator | dbSNP VCF |
| `ANNOVAR_DIR`, `HUMANDB` | annotate_annovar | ANNOVAR install + database |
| `GENELIST` | check_blood_drivers | blood-driver gene list (defaults to bundled) |
| `BASE`, `GLOB` | run_relatedness | dir + filename pattern of final VCFs |

LSF resources (`MEM`, `QUEUE`, `MAX_CONC`, `WALLTIME`) are likewise overridable.

## Sample sheets

Tab-separated. Keep real sheets out of version control — only the `.example`
files are committed.

- Tumour-only (`samples.tsv.example`): `sampleid, sex, age, tumour_bam, depth`
- Matched (`samples.matched.tsv.example`): `sampleid, sex, age, tumour_bam, comparator_bam, depth`
  — column 5 is the comparator (tumour / related blood / earlier-timepoint blood)

Only columns 1, 4 (and 5 for matched) are read by the callers.

## Resources

- `resources/blood_driver_list.txt` — curated blood-cancer driver gene list
  (one gene symbol per line), bundled. Derived from the intOGen Compendium of
  Cancer Genes, which is a downloaded third-party resource and is not
  redistributed here.

## Notes

- Not every sample goes through every stage: tumour-only runs for all blood
  samples; paired mode only where a comparator exists; tumour-loss exclusion
  only for the blood-vs-tumour design.
- The final-VCF naming comes from a manual rename of `xyFiltered.vcf` to
  `<sample>_final.vcf`.
- The filtering pipeline is resumable: steps whose output already exists are
  skipped.
- Job submission uses LSF (`bsub`) throughout; adapt the submission calls for
  other schedulers.
