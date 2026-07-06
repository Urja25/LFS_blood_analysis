# Bulk WGS copy-number & tumour-fraction calling

Copy-number profiling and tumour-fraction estimation from bulk whole-genome
sequencing (WGS) BAMs, using [ichorCNA](https://github.com/broadinstitute/ichorCNA)
with a panel of normals.

## Overview

The pipeline runs in a single script (`ichorcna.R`) and proceeds through four steps:

1. Locate the input BAMs for the samples listed in `samples.txt`.
2. Generate binned read-count `.wig` files with HMMcopy's `readCounter`.
3. Build a panel of normals (`Panel-of-normals.R`).
4. Run ichorCNA to produce copy-number profiles and estimate tumour fraction,
   then summarise tumour fractions across samples into `TumorFraction.txt`.

## Files

| File | Purpose |
| --- | --- |
| `ichorcna.R` | Main pipeline (steps 1–4 above). Edit the CONFIG block, then run. |
| `Panel-of-normals.R` | Defines `Panel.of.normals()`, sourced by `ichorcna.R`. |
| `samples.txt.example` | Template sample list. Copy to `samples.txt` and edit. |

## Requirements

R packages: `HMMcopy`, `GenomicRanges`, `GenomeInfoDb`, `rlang`, `data.table`,
`ichorCNA`, `tidyr`, `dplyr`, `stringr`.

External tools and references:

- `readCounter` from [hmmcopy_utils](https://github.com/shahcompbio/hmmcopy_utils)
  (build it and point `readCounter.bin` at the binary).
- GC-content and mappability `.wig` reference files matching your bin size and
  genome build. Centromere tables ship with the ichorCNA package (`extdata`).

## Usage

1. **Set up the sample list.** Copy the template and add your real sample IDs
   (one per line):

   ```bash
   cp samples.txt.example samples.txt
   # edit samples.txt with your IDs
   ```

2. **Edit the CONFIG block** at the top of `ichorcna.R`. Every machine-specific
   path is a placeholder there; set at least:

   - `path.bam` — directory containing the input BAMs
   - `bam.pattern` — regex selecting which BAMs to process
   - `path.wig`, `path.ichorCNA` — output directories
   - `gcWig`, `mapWig` — GC/mappability reference wigs
   - `readCounter.bin` — path to the `readCounter` binary
   - `bin.size`, `genome.build`, `chromosomes` — analysis parameters

3. **Run:**

   ```bash
   Rscript ichorcna.R
   ```

## Outputs

Written under `path.ichorCNA/<bin.size>kb/`:

- `PoN.rds` — the panel of normals
- one directory per sample with ichorCNA copy-number profiles, segment calls,
  parameter files, and genome-wide plots
- `TumorFraction.txt` — tumour fraction and ploidy summarised across all samples

Intermediate `.wig` files are written under `path.wig/<bin.size>kb/`.

## Notes

- Reference wigs must match both the bin size and genome build. A mismatch is a
  common source of errors.
- As currently written, the tumour and normal sample sets are drawn from the
  same BAMs, so the panel of normals is built from the same samples being
  called. Adjust the step-2 selection if your design uses separate normals.

## Attribution & license

The core ichorCNA HMM loop in `ichorcna.R` is adapted from
`runIchorCNA.R` in the [ichorCNA](https://github.com/broadinstitute/ichorCNA)
package (Broad Institute), which is distributed under the GPL-3 license; code
derived from it is subject to the same terms.
