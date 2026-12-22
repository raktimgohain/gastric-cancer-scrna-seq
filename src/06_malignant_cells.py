"""Step 6: look for malignant epithelial cells by inferred copy number.

Not every epithelial cell in a tumor sample is a cancer cell. Cancer cells usually
carry gains and losses of large chromosome regions (copy number alterations), and
those shift the expression of many neighbouring genes together. inferCNV-style
methods read that shift from single-cell RNA data: genes are ordered along each
chromosome and expression is averaged in sliding windows, relative to a reference
of normal cells.

Design
  - Only epithelial cells are used, so that differences between cell lineages are
    not mistaken for copy number.
  - Epithelial cells from the six normal samples are split at random into two
    halves. One half is the reference. The other half is held out and gives the
    distribution of the score in normal epithelium.
  - A cell from a tumor sample is flagged when its score exceeds the 99th percentile
    of the held-out normal cells. About 1% of normal cells are flagged by
    construction, so a tumor needs clearly more than 1% to show a real signal.

Input:  data/processed/03_annotated.h5ad, data/GRCh38_refseq_genes.gtf.gz
Output: results/cnv_flagged_cells_per_sample.csv, results/cnv_score_and_profiles.png

Run from the repository root:  python src/06_malignant_cells.py
"""
import gzip
import re
from pathlib import Path

import infercnvpy as cnv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

GTF = Path("data/GRCh38_refseq_genes.gtf.gz")
WINDOW = 100                 # genes per sliding window
STEP = 10                    # genes between window starts
THRESHOLD_QUANTILE = 0.99    # of held-out normal epithelial cells
MIN_CELLS_FOR_PROFILE = 20   # flagged cells a tumor needs before its profile is drawn
SEED = 0
OUT = Path("results")
PROCESSED = Path("data/processed")


def gene_positions() -> pd.DataFrame:
    """Chromosome, start and end of every gene on chromosomes 1 to 22 (NCBI RefSeq, GRCh38)."""
    rows = []
    with gzip.open(GTF, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            # RefSeq names chromosome 1 "NC_000001", chromosome 2 "NC_000002", ...
            if fields[2] != "gene" or not fields[0].startswith("NC_0000"):
                continue
            number = int(fields[0][3:9])
            if number > 22:                                   # skip X, Y and mitochondrial DNA
                continue
            gene = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
            rows.append((gene, f"chr{number}", int(fields[3]), int(fields[4])))
    positions = pd.DataFrame(rows, columns=["gene", "chromosome", "start", "end"])
    return positions.drop_duplicates("gene").set_index("gene")


def main():
    adata = sc.read_h5ad(PROCESSED / "03_annotated.h5ad")
    epithelial = adata[adata.obs["cell_type"] == "Epithelial"].copy()
    epithelial.var = epithelial.var.join(gene_positions())
    print(f"epithelial cells: {epithelial.n_obs:,}; genes with a chromosome position: "
          f"{int(epithelial.var['chromosome'].notna().sum()):,} of {epithelial.n_vars:,}")

    # ---- split normal epithelium into reference and held-out halves -------
    rng = np.random.default_rng(SEED)
    normal = np.where(epithelial.obs["tissue"] == "normal")[0]
    reference = rng.choice(normal, len(normal) // 2, replace=False)
    group = np.full(epithelial.n_obs, "tumor sample", dtype=object)
    group[normal] = "normal, held out"
    group[reference] = "normal, reference"
    epithelial.obs["cnv_group"] = group

    # ---- inferred copy number --------------------------------------------
    cnv.tl.infercnv(epithelial, reference_key="cnv_group", reference_cat="normal, reference",
                    window_size=WINDOW, step=STEP, n_jobs=2)
    profile = epithelial.obsm["X_cnv"]
    profile = profile.toarray() if hasattr(profile, "toarray") else np.asarray(profile)      # cells x windows
    # One number per cell: root mean square of the profile. Near zero = flat, like the reference.
    epithelial.obs["cnv_score"] = np.sqrt((profile ** 2).mean(axis=1))

    obs = epithelial.obs
    held_out = obs["cnv_group"] == "normal, held out"
    tumor = obs["cnv_group"] == "tumor sample"
    threshold = obs.loc[held_out, "cnv_score"].quantile(THRESHOLD_QUANTILE)
    obs["cnv_flagged"] = obs["cnv_score"] > threshold
    print(f"threshold ({THRESHOLD_QUANTILE:.0%} of held-out normal epithelium): {threshold:.4f}")

    # ---- flagged cells per sample ----------------------------------------
    table = obs[held_out | tumor].groupby(["patient", "cnv_group"], observed=True)["cnv_flagged"].agg(
        epithelial_cells="size", flagged="sum")
    table["share_flagged"] = (table["flagged"] / table["epithelial_cells"]).round(3)
    table.to_csv(OUT / "cnv_flagged_cells_per_sample.csv")
    print(table.to_string())

    # ---- figure -----------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13, 4), gridspec_kw={"width_ratios": [1, 1.7]})

    bins = np.linspace(0, obs["cnv_score"].max(), 60)
    axes[0].hist(obs.loc[held_out, "cnv_score"], bins=bins, density=True, histtype="step", lw=1.4,
                 color="#1f4e79", label="Normal samples (held out)")
    axes[0].hist(obs.loc[tumor, "cnv_score"], bins=bins, density=True, histtype="step", lw=1.4,
                 color="#c55a11", label="Tumor samples")
    axes[0].axvline(threshold, color="grey", ls="--", lw=1)
    axes[0].text(threshold, axes[0].get_ylim()[1] * 0.6, " threshold", color="grey", fontsize=8, va="top")
    axes[0].set(xlabel="Copy number score per epithelial cell", ylabel="Density")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].spines[["top", "right"]].set_visible(False)

    # mean profile along the genome: held-out normal cells, then flagged cells of each tumor with enough of them
    rows, labels = [profile[held_out.to_numpy()].mean(axis=0)], [f"Normal, held out (n = {int(held_out.sum()):,})"]
    for patient in sorted(obs["patient"].unique()):
        cells = (tumor & obs["cnv_flagged"] & (obs["patient"] == patient)).to_numpy()
        if cells.sum() >= MIN_CELLS_FOR_PROFILE:
            rows.append(profile[cells].mean(axis=0))
            labels.append(f"{patient}, flagged (n = {int(cells.sum())})")
    limit = np.abs(np.vstack(rows)).max()
    image = axes[1].imshow(np.vstack(rows), aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit, interpolation="nearest")
    starts = list(epithelial.uns["cnv"]["chr_pos"].values()) + [profile.shape[1]]
    for start in starts[1:-1]:
        axes[1].axvline(start - 0.5, color="black", lw=0.4)
    axes[1].set_xticks([(starts[i] + starts[i + 1]) / 2 for i in range(22)])
    axes[1].set_xticklabels([str(i) for i in range(1, 23)], fontsize=7)
    axes[1].set_yticks(range(len(labels))); axes[1].set_yticklabels(labels, fontsize=8)
    axes[1].set(xlabel="Chromosome", title="Mean inferred copy number (red = gain, blue = loss)")
    axes[1].title.set_fontsize(10)
    fig.colorbar(image, ax=axes[1], fraction=0.025, pad=0.02)
    fig.tight_layout(); fig.savefig(OUT / "cnv_score_and_profiles.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
