# scDNA copy-number calling & recurrence analysis (CopyKit)

R pipeline for single-cell DNA copy-number analysis of HiPSD-seq (and one
PTA) scDNA data at 220 kb resolution. It covers three stages:

1. **CopyKit CNA calling** — from per-cell readcounts through QC, kNN
   smoothing, and clone/consensus calling.
2. **Per-sample CNV recurrence** — a within-sample permutation test that
   identifies deletion/gain events recurring at specific loci more than
   chance, per sample.
3. **TP53 analyses & CIN figures** — a per-cell TP53 enrichment test and the
   permutation-validated CIN-burden / strict-TP53 figures.

> **Upstream steps** (alignment, barcode/cell definition, per-cell BAM
> slicing, readcount generation) live one level up in `scdna_cna_calling/`
> (`run_cellranger.sh`, `cell_definition.py`, `slice_bam.sh`,
> `hmmcopy_prepare.sh`). This folder picks up from the per-cell readcounts
> they produce.

> **Status:** first-pass README — more scripts will be added to this folder;
> this document will be expanded to match.

---

## Pipeline order

### CopyKit CNA calling (HiPSD branch)

| # | Script | Role |
|---|--------|------|
| 1 | `run_varbin_multires.R`   | CopyKit `runVarbin` across resolutions, sample-sheet-driven |
| 2 | `preprocess_one_sample.R` | Per-sample × resolution QC, aneuploid flagging, clustering, consensus |
| 3 | `qc_frip_lorenz.R`        | Extended per-cell QC: Lorenz curve, FRIP (from ATAC metrics) |
| 4 | `qc_sequential_filter.R`  | Dual-mode (resid/raw) sequential gating: depth → noise → GC → FRIP |
| 5 | `knn_smooth_final.R`      | Apply final keep set → CopyKit `knnSmooth` → smoothed objects |
| 6 | `post_knn_pca_hc.R`       | PCA → hierarchical clones → consensus → CNV/integer heatmaps → final object |

### PTA branch (non-HiPSD sample)

| Script | Role |
|--------|------|
| `qc_pta_custom.R` | Bespoke QC for the PTA sample (different chemistry; no FRIP/residuals). Flags/drops control and chrY-positive cells; writes per-cell QC with a `keep_PTA` flag |

### Downstream: recurrence & TP53

| Script | Role |
|--------|------|
| `per_sample_permutation_test.R` | Per-sample CNV recurrence permutation test (del/gain). Shuffles each cell's segments within their chromosome (1,000×), tests recurrence per sample, and reports cross-sample recurrent loci. Writes `perSample_permRecurrence_{del,gain}_min2bins_tol1_N1000/` |
| `tp53_hypergeometric_test.R`    | Per-cell hypergeometric enrichment of TP53-window loss given each cell's genome-wide loss burden. Supporting enrichment test (fold enrichment + call rate); reads no permutation output. Writes `tp53_hypergeometric_v1/` |
| `cin_permvalidated_combined.R`  | CIN-burden figures from the **per-sample** recurrence outputs + **strict** (permutation-validated) TP53 calls. Reads `perSample_permRecurrence_{del,gain}_...`, marks a cell TP53-loss if it carries a segment assigned to a within-sample FDR<0.05 event overlapping the TP53 ±2 Mb window |

---

## Sample sheet

A single gitignored TSV, `copykit_samples.tsv`, drives the whole folder.
A dummy `copykit_samples.tsv.example` is committed to show the format.

| Column | Used by | Meaning |
|--------|---------|---------|
| `sampleid`    | all              | Internal sample identifier (matches SCE object names) |
| `bam_dir`     | calling          | Per-sample BAM/readcount directory |
| `min_bincount`| calling          | Minimum bin count for CopyKit |
| `read_len`    | calling          | Read length |
| `atac_metrics`| calling, PTA flag | Path to per-cell ATAC metrics. **Blank → the sample is treated as the non-HiPSD (PTA) sample** |
| `display_name`| figures          | Axis label for the sample (e.g. `SAMPLE01_t1`) |
| `plot_order`  | figures          | Left-to-right order in figures (control first) |
| `is_control`  | figures, ref grid | `TRUE` for the healthy control; used as the default bin-grid reference |
| `is_wave`     | figures          | `TRUE` for a wave-artifact sample; excluded from figures/stats |
| `colour`      | figures          | Hex colour for the sample |

Figure-scripts read the display columns with graceful fallbacks (missing
`display_name` → `sampleid`, missing `colour` → auto palette, missing flags →
`FALSE`), so a partially filled sheet still runs.

---

## Configuration

No paths are hardcoded. Each script reads its inputs/outputs from environment
variables (with `/path/to/...` placeholder defaults) and documents its exact
set in a `CONFIGURATION` block at the top of the file. The common ones:

| Variable | Purpose |
|----------|---------|
| `COPYKIT_LIBPATH`      | Optional extra `.libPaths()` entry (e.g. a shared CopyKit R library) |
| `COPYKIT_SAMPLESHEET`  | Path to `copykit_samples.tsv` |
| `SCDNA_ANALYSIS_DIR`   | Base analysis directory; other path defaults derive from it |
| `POST_KNN_DIR`         | Directory of post-kNN objects and where analysis outputs are written |
| `PREPROCESS_DIR`       | Directory of pre-kNN objects (PTA fallback) |
| `HIPSD_QC_RDS`         | Sequential-QC keep-store RDS (HiPSD samples) |
| `PTA_QC_RDS`           | Per-cell PTA QC RDS |
| `PERM_REF_SAMPLE`      | Reference sample for the bin grid (see note below) |
| `PERM_WAVE_ARTIFACT_SAMPLES` | Comma-separated samples to flag as wave artifacts in the permutation test |
| `PERM_DEL_DIR` / `PERM_GAIN_DIR` | Per-sample recurrence output dirs (consumed by the CIN script) |

### Reproducibility notes

- **Resolution:** 220 kb throughout.
- **Event definitions** (must match across the permutation and CIN scripts):
  deletion = integer CN ≤ 1, gain = CN ≥ 3, minimum 2 contiguous bins,
  ±1-bin matching tolerance, 1,000 permutations.
- **`PERM_REF_SAMPLE` must be identical** between
  `per_sample_permutation_test.R` and `cin_permvalidated_combined.R`. Both
  build a bin grid from this sample, and the CIN script matches cell
  segments to permutation events by bin coordinate — if the two use
  different reference samples, the coordinates will not align. Set it
  explicitly (to the control sample) for both.
- Per-sample recurrence is the intended basis for the CIN and strict-TP53
  results. The cohort-level pooled permutation variant answers a different
  (genome-wide overview) question and is not used here.

---

## Running

Each script is standalone. Set the environment variables (or edit the
defaults), then either `Rscript <script>.R` or `source()` it. The permutation
test takes command-line arguments for state (`del` / `gain` / `both`) and an
optional single sample:

```bash
Rscript per_sample_permutation_test.R del
Rscript per_sample_permutation_test.R gain SAMPLE01
```
