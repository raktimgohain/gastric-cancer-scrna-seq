"""Step 1: load the 12 samples, check quality, remove rarely detected genes and doublets.

Input:  data/raw/*.csv.gz (raw UMI counts, genes in rows, cells in columns)
Output: data/processed/01_qc.h5ad, results/qc_per_sample.csv, results/qc_distributions.png

Run from the repository root:  python src/01_qc.py
"""
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scrublet as scr

sys.path.insert(0, "data")
from download_data import SAMPLES          # patient -> (tumor sample, normal sample)

MIN_CELLS_PER_GENE = 10      # keep genes detected in at least this many cells
SEED = 0
OUT = Path("results"); OUT.mkdir(exist_ok=True)
PROCESSED = Path("data/processed"); PROCESSED.mkdir(parents=True, exist_ok=True)


def load_sample(sample: str, patient: str, tissue: str) -> ad.AnnData:
    """Read one sample's CSV into an AnnData object (cells in rows, genes in columns)."""
    counts = pd.read_csv(f"data/raw/{sample}.csv.gz", index_col=0)
    adata = ad.AnnData(
        X=sp.csr_matrix(counts.values.T.astype(np.float32)),     # transpose: file has genes in rows
        obs=pd.DataFrame(index=[f"{patient}_{tissue}_{barcode}" for barcode in counts.columns]),
        var=pd.DataFrame(index=counts.index),
    )
    adata.obs["patient"] = patient
    adata.obs["tissue"] = tissue
    adata.obs["sample"] = f"{patient}_{tissue}"
    return adata


def main():
    # ---- load and combine -------------------------------------------------
    samples = []
    for patient, (tumor, normal) in SAMPLES.items():
        samples.append(load_sample(tumor, patient, "tumor"))
        samples.append(load_sample(normal, patient, "normal"))
    adata = ad.concat(samples)
    print(f"loaded {adata.n_obs:,} cells x {adata.n_vars:,} genes from {len(samples)} samples")

    # ---- quality metrics per cell -----------------------------------------
    # library size (total UMI counts), number of genes detected, mitochondrial fraction
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)

    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    panels = [("total_counts", "Library size (UMI counts per cell)", True),
              ("n_genes_by_counts", "Genes detected per cell", False),
              ("pct_counts_mt", "Mitochondrial counts (%)", False)]
    for ax, (column, label, log) in zip(axes, panels):
        for tissue, color in (("normal", "#1f4e79"), ("tumor", "#c55a11")):
            values = adata.obs.loc[adata.obs["tissue"] == tissue, column]
            values = np.log10(values) if log else values
            ax.hist(values, bins=60, histtype="step", color=color, label=tissue, density=True, lw=1.4)
        ax.set(xlabel=("log10 " + label) if log else label, ylabel="Density")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "qc_distributions.png", dpi=200); plt.close(fig)

    # ---- gene filter ------------------------------------------------------
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
    print(f"genes detected in at least {MIN_CELLS_PER_GENE} cells: {adata.n_vars:,}")

    # ---- doublets ---------------------------------------------------------
    # A doublet is two cells captured in one droplet. Scrublet simulates doublets from the
    # data and scores each real cell by how much it resembles them. It is run one sample at
    # a time because doublets form within a sample.
    adata.obs["doublet_score"] = 0.0
    adata.obs["predicted_doublet"] = False
    for sample in adata.obs["sample"].unique():
        cells = adata.obs["sample"] == sample
        scrub = scr.Scrublet(adata[cells].X, random_state=SEED)
        scores, predicted = scrub.scrub_doublets(verbose=False)
        adata.obs.loc[cells, "doublet_score"] = scores
        adata.obs.loc[cells, "predicted_doublet"] = predicted

    # ---- per-sample summary -----------------------------------------------
    summary = adata.obs.groupby("sample", observed=True).agg(
        cells=("total_counts", "size"),
        median_library_size=("total_counts", "median"),
        median_genes=("n_genes_by_counts", "median"),
        min_genes=("n_genes_by_counts", "min"),
        max_genes=("n_genes_by_counts", "max"),
        median_pct_mt=("pct_counts_mt", "median"),
        max_pct_mt=("pct_counts_mt", "max"),
        predicted_doublets=("predicted_doublet", "sum"),
    ).round(1)
    summary.to_csv(OUT / "qc_per_sample.csv")
    print(summary.to_string())

    n_doublets = int(adata.obs["predicted_doublet"].sum())
    adata = adata[~adata.obs["predicted_doublet"]].copy()
    print(f"removed {n_doublets:,} predicted doublets; {adata.n_obs:,} cells remain")

    adata.write(PROCESSED / "01_qc.h5ad")


if __name__ == "__main__":
    main()
