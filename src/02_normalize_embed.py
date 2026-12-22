"""Step 2: normalize, select variable genes, reduce dimensions, correct for patient, embed.

Input:  data/processed/01_qc.h5ad
Output: data/processed/02_embedded.h5ad, results/pca_variance.png,
        results/batch_mixing.csv, results/umap_before_after_harmony.png

Run from the repository root:  python src/02_normalize_embed.py
"""
from pathlib import Path

import logging

import harmonypy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

N_HVG = 4000          # highly variable genes kept for PCA
N_PCS_COMPUTED = 100  # principal components computed
N_PCS = 30            # principal components kept
K = 30                # nearest neighbours
SEED = 0
OUT = Path("results")
PROCESSED = Path("data/processed")


logging.getLogger("harmonypy").setLevel(logging.WARNING)


def mixing_entropy(embedding: np.ndarray, labels: pd.Series, k: int = K) -> np.ndarray:
    """For each cell, the entropy of patient labels among its k nearest neighbours,
    divided by the maximum possible. 0 = all neighbours from one patient, 1 = evenly mixed."""
    _, neighbours = NearestNeighbors(n_neighbors=k).fit(embedding).kneighbors(embedding)
    codes = labels.astype("category").cat.codes.to_numpy()[neighbours]          # cells x k
    n_labels = codes.max() + 1
    shares = np.stack([(codes == label).mean(axis=1) for label in range(n_labels)], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -np.nansum(np.where(shares > 0, shares * np.log(shares), 0.0), axis=1)
    return entropy / np.log(n_labels)


def main():
    adata = sc.read_h5ad(PROCESSED / "01_qc.h5ad")

    # ---- normalization ----------------------------------------------------
    # Cells differ in how many molecules were captured. Scale every cell to the median
    # library size, then take log2(x + 1). The raw counts are kept in a layer.
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata)                       # default target: median library size
    adata.X.data = np.log2(adata.X.data + 1)           # zeros stay zero, matrix stays sparse

    # ---- highly variable genes -------------------------------------------
    # The seurat_v3 method works on raw counts. batch_key ranks genes within each sample
    # and combines the ranks, so genes that only differ between samples are not favoured.
    sc.pp.highly_variable_genes(adata, layer="counts", n_top_genes=N_HVG, flavor="seurat_v3", batch_key="sample")
    print(f"highly variable genes: {int(adata.var['highly_variable'].sum()):,}")

    # ---- PCA --------------------------------------------------------------
    sc.tl.pca(adata, n_comps=N_PCS_COMPUTED, mask_var="highly_variable", random_state=SEED)
    cumulative = np.cumsum(adata.uns["pca"]["variance_ratio"])
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    ax.plot(range(1, N_PCS_COMPUTED + 1), cumulative / cumulative[-1], color="#1f4e79")
    ax.axvline(N_PCS, color="grey", ls="--", lw=1)
    ax.set(xlabel="Number of principal components", ylabel=f"Share of variance in the first {N_PCS_COMPUTED} PCs")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(OUT / "pca_variance.png", dpi=200); plt.close(fig)
    print(f"first {N_PCS} PCs hold {cumulative[N_PCS - 1] / cumulative[-1]:.1%} of the variance in the first {N_PCS_COMPUTED}")
    adata.obsm["X_pca"] = adata.obsm["X_pca"][:, :N_PCS]

    # ---- patient effect and Harmony --------------------------------------
    # Cells from one patient can sit together for technical reasons. Harmony adjusts the
    # principal components so that cells of the same type from different patients overlap.
    harmony = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, "patient", random_state=SEED)
    corrected = np.asarray(harmony.Z_corr)
    adata.obsm["X_harmony"] = corrected if corrected.shape[0] == adata.n_obs else corrected.T

    mixing = pd.DataFrame({
        "before_harmony": mixing_entropy(adata.obsm["X_pca"], adata.obs["patient"]),
        "after_harmony": mixing_entropy(adata.obsm["X_harmony"], adata.obs["patient"]),
    }, index=adata.obs_names)
    mixing.describe().loc[["mean", "25%", "50%", "75%"]].round(3).to_csv(OUT / "batch_mixing.csv")
    print("patient mixing entropy (0 = one patient, 1 = evenly mixed):")
    print(mixing.describe().loc[["mean", "25%", "50%", "75%"]].round(3).to_string())

    # ---- neighbour graph and UMAP ----------------------------------------
    sc.pp.neighbors(adata, n_neighbors=K, use_rep="X_pca", metric="euclidean", random_state=SEED)
    sc.tl.umap(adata, min_dist=0.1, random_state=SEED)
    adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

    sc.pp.neighbors(adata, n_neighbors=K, use_rep="X_harmony", metric="euclidean", random_state=SEED)
    sc.tl.umap(adata, min_dist=0.1, random_state=SEED)

    patients = sorted(adata.obs["patient"].unique())
    colors = dict(zip(patients, ["#1f4e79", "#c55a11", "#548235", "#7030a0", "#bf9000", "#7f7f7f"]))
    order = np.random.default_rng(SEED).permutation(adata.n_obs)       # draw cells in random order
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
    for ax, key, title in ((axes[0], "X_umap_uncorrected", "Before Harmony"), (axes[1], "X_umap", "After Harmony")):
        xy = adata.obsm[key][order]
        ax.scatter(xy[:, 0], xy[:, 1], s=1, c=adata.obs["patient"].map(colors).to_numpy()[order], rasterized=True)
        ax.set(title=title, xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        ax.spines[["top", "right"]].set_visible(False)
    handles = [plt.Line2D([], [], marker="o", ls="", color=colors[p], label=p) for p in patients]
    axes[1].legend(handles=handles, frameon=False, bbox_to_anchor=(1.0, 1.0), loc="upper left", title="Patient")
    fig.tight_layout(); fig.savefig(OUT / "umap_before_after_harmony.png", dpi=200); plt.close(fig)

    adata.write(PROCESSED / "02_embedded.h5ad")


if __name__ == "__main__":
    main()
