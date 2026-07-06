# LFS blood analysis
 
Analysis code for a study of chromosomal instability (CIN) and clonal
evolution in the blood of individuals carrying pathogenic germline *TP53*
variants (Li-Fraumeni syndrome).
 
## Repository layout
 
`scripts/<analysis>/` — one folder per analysis, each with its own README
describing inputs, outputs, and how to run it.
 
| Folder | Analysis |
|--------|----------|
| `scripts/scdna_cna_calling/` | scDNA (HiPSD-seq) copy-number calling (CopyKit), per-sample CNV recurrence permutation test, and TP53 analyses. R pipeline in the `copykit/` subfolder; upstream alignment/readcount steps at the folder root |
| `scripts/bulk_wgs_cna_calling/` | Bulk WGS copy-number and tumour-fraction estimation (ichorCNA) |
| `scripts/bulk_wgs_snv_calling/` | Bulk WGS somatic SNV calling (Mutect2) and variant filtering |
 
## Conventions
 
- Each analysis folder has its own README with details and run instructions.
- **No hardcoded paths:** scripts read inputs and outputs from environment
  variables with `/path/to/...` placeholder defaults.
- **No real sample identifiers:** real sample sheets are gitignored; a
  committed `*.example` shows the format with dummy IDs.
## Requirements
 
Primarily R (with Bioconductor) and shell. Per-analysis dependencies are
listed in each folder's README.
