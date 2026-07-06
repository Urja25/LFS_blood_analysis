#!/usr/bin/env python3
# =============================================================================
# Cell definition (barcode calling) for HIPSD-seq / scDNA
# -----------------------------------------------------------------------------
#
# Counts reads per barcode from the cellranger ATAC fragments file, saves a
# diagnostic barcode read-count distribution plot, applies a read-count cutoff
# to define real cells, and writes the retained barcodes to barcodes.tsv.
#
# Workflow: run once, inspect the saved distribution plot, adjust --min-reads
# if the cutoff needs moving, and rerun.
#
# Usage:
#   python cell_definition.py --outs path/to/cellranger/outs/ --min-reads 10000
#   # multiome samples use --fragments atac_fragments.tsv.gz
# =============================================================================

import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")            # non-interactive: save plots to file
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm


def count_reads_per_barcode(fragments):
    """Sum read counts per barcode from a cellranger fragments.tsv.gz."""
    read_counter = {}
    chunksize = 10 ** 6
    with pd.read_csv(fragments, chunksize=chunksize, comment="#",
                     sep="\t", header=None) as reader:
        for chunk in tqdm(reader):
            for tup in chunk.itertuples():
                bc = tup[4]      # barcode column
                n = tup[5]       # read-count column
                read_counter[bc] = read_counter.get(bc, 0) + n
    return read_counter


def plot_distribution(read_counter, min_reads, out_png):
    """Cumulative barcode read-count distribution with the cutoff marked."""
    counts = np.array(list(read_counter.values()))
    hist, bins = np.histogram(counts, bins=np.arange(1, np.max(counts) + 2))
    cumulative = np.cumsum(hist[::-1])[::-1]

    sns.scatterplot(y=bins[:-1], x=cumulative)
    plt.axhline(min_reads, c="red", label="cut-off", ls="--", alpha=0.5)
    plt.yscale("log")
    plt.xscale("log")
    plt.xlabel("Barcodes")
    plt.ylabel("Counts")
    plt.legend()
    plt.savefig(out_png, bbox_inches="tight", dpi=150)
    plt.close()


def main():
    ap = argparse.ArgumentParser(
        description="Define cells (barcodes) from cellranger ATAC fragments.")
    ap.add_argument("--outs", required=True,
                    help="cellranger 'outs/' directory for one sample")
    ap.add_argument("--fragments", default="fragments.tsv.gz",
                    help="fragments filename within outs/ "
                         "(atac_fragments.tsv.gz for multiome)")
    ap.add_argument("--min-reads", type=int, default=10000,
                    help="minimum reads per barcode to call a real cell")
    args = ap.parse_args()

    fragments = os.path.join(args.outs, args.fragments)
    read_counter = count_reads_per_barcode(fragments)

    out_png = os.path.join(args.outs, "barcode_readcount_distribution.png")
    plot_distribution(read_counter, args.min_reads, out_png)
    print(f"Saved distribution plot: {out_png}")

    valid = [bc for bc, n in read_counter.items() if n >= args.min_reads]
    print(f"Valid barcodes (>= {args.min_reads} reads): {len(valid)}")
    if valid:
        med = np.median([read_counter[bc] for bc in valid])
        print(f"Median reads among valid barcodes: {med:.0f}")

    bfile = os.path.join(args.outs, "barcodes.tsv")
    with open(bfile, "w") as out:
        for bc in valid:
            out.write(bc + "\n")
    print(f"Wrote {len(valid)} barcodes to {bfile}")


if __name__ == "__main__":
    main()
