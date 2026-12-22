"""Step 3: cluster the cells, find marker genes, and name each cluster's cell type.

Input:  data/processed/02_embedded.h5ad
Output: data/processed/03_annotated.h5ad, results/cluster_robustness.csv,
        results/cluster_markers.csv, results/cluster_annotation.csv,
        results/umap_cell_types.png, results/marker_dotplot.png

Run from the repository root:  python src/03_cluster_annotate.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import phenograph
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

K = 30                       # neighbours used for the final clustering
K_ROBUSTNESS = [20, 30, 40, 50]
SEED = 0
OUT = Path("results")
PROCESSED = Path("data/processed")

# Well-established marker genes for the major cell lineages in gastric tissue.
# LYZ is left out of the myeloid set on purpose: gastric gland cells express it strongly.
MARKERS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "CLDN18", "ELF3"],
    "T / NK cell": ["CD3D", "CD3E", "CD2", "NKG7"],
    "B cell": ["MS4A1", "CD79B", "BANK1", "CD19"],
    "Plasma cell": ["MZB1", "JCHAIN", "SDC1", "DERL3"],
    "Myeloid": ["AIF1", "CD68", "CD14", "CSF1R"],
    "Mast cell": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
    "Fibroblast": ["DCN", "LUM", "PDGFRA", "FBLN1"],
    "Endothelial": ["PECAM1", "VWF", "PLVAP", "CLDN5"],
    "Pericyte / smooth muscle": ["RGS5", "NOTCH3", "MYH11", "ACTA2"],
}
# A cluster whose second-best lineage scores at least this fraction of its best lineage
# carries two lineages' markers at once (likely doublets or damaged cells) and is set aside.
MIXED_RATIO = 0.45
MIXED = "Mixed / low quality"
COLORS = {
    "Epithelial": "#c55a11", "T / NK cell": "#1f4e79", "B cell": "#5b9bd5", "Plasma cell": "#7030a0",
    "Myeloid": "#548235", "Mast cell": "#bf9000", "Fibroblast": "#7f7f7f", "Endothelial": "#c00000",
    "Pericyte / smooth muscle": "#3b3838", MIXED: "#d9d9d9",
}


def main():
    adata = sc.read_h5ad(PROCESSED / "02_embedded.h5ad")

    # ---- clustering -------------------------------------------------------
    # PhenoGraph builds a nearest-neighbour graph on the Harmony-corrected components, weights
    # each link by how many neighbours two cells share, and finds groups of densely connected
    # cells. The Leiden algorithm is used for that last step because, with a fixed seed, it
    # returns the same clusters on every run (PhenoGraph's default, Louvain, does not).
    clusterings = {}
    for k in K_ROBUSTNESS:
        labels, _, _ = phenograph.cluster(adata.obsm["X_harmony"], k=k, clustering_algo="leiden", seed=SEED, n_jobs=2)
        clusterings[k] = labels
        print(f"k = {k}: {len(set(labels))} clusters")
    adata.obs["cluster"] = pd.Categorical(clusterings[K].astype(str),
                                          categories=[str(c) for c in sorted(set(clusterings[K]))])

    # Robustness: the adjusted Rand index compares two clusterings (1 = identical, 0 = chance).
    robustness = pd.DataFrame([[adjusted_rand_score(clusterings[a], clusterings[b]) for b in K_ROBUSTNESS]
                               for a in K_ROBUSTNESS], index=K_ROBUSTNESS, columns=K_ROBUSTNESS).round(3)
    robustness.index.name = "k"
    robustness.to_csv(OUT / "cluster_robustness.csv")
    print("adjusted Rand index between clusterings:\n", robustness.to_string())

    # ---- marker genes per cluster ----------------------------------------
    # Wilcoxon rank-sum test of each cluster against all other cells.
    sc.tl.rank_genes_groups(adata, groupby="cluster", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    top = markers.groupby("group", observed=True).head(10)
    top.to_csv(OUT / "cluster_markers.csv", index=False)

    # ---- cell type annotation --------------------------------------------
    # Score every cell for each lineage's marker genes, average the scores within each
    # cluster, and give the cluster the lineage with the highest average.
    for lineage, genes in MARKERS.items():
        sc.tl.score_genes(adata, [g for g in genes if g in adata.var_names], score_name=lineage, random_state=SEED)
    cluster_scores = adata.obs.groupby("cluster", observed=True)[list(MARKERS)].mean()
    best = cluster_scores.max(axis=1)
    second = cluster_scores.apply(lambda row: row.nlargest(2).iloc[1], axis=1)
    annotation = pd.DataFrame({
        "cell_type": cluster_scores.idxmax(axis=1),
        "best_score": best.round(2),
        "second_lineage": cluster_scores.apply(lambda row: row.nlargest(2).index[1], axis=1),
        "second_score": second.round(2),
        "cells": adata.obs["cluster"].value_counts().sort_index(),
        "top_markers": top.groupby("group", observed=True)["names"].apply(lambda g: ", ".join(g.head(5))),
    })
    annotation.loc[second >= MIXED_RATIO * best, "cell_type"] = MIXED
    annotation.to_csv(OUT / "cluster_annotation.csv")
    print(annotation.to_string())
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cluster"].map(annotation["cell_type"]),
                                            categories=list(MARKERS) + [MIXED])
    adata.obs = adata.obs.drop(columns=list(MARKERS))
    print(adata.obs["cell_type"].value_counts().to_string())

    # ---- figures ----------------------------------------------------------
    order = np.random.default_rng(SEED).permutation(adata.n_obs)
    xy = adata.obsm["X_umap"][order]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    axes[0].scatter(xy[:, 0], xy[:, 1], s=1, c=adata.obs["cell_type"].map(COLORS).to_numpy()[order], rasterized=True)
    for cell_type in MARKERS:                                           # label each cell type at its median position
        if (adata.obs["cell_type"] == cell_type).any():
            x, y = np.median(adata.obsm["X_umap"][adata.obs["cell_type"] == cell_type], axis=0)
            axes[0].text(x, y, cell_type, fontsize=8, ha="center", va="center",
                         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
    axes[0].set(title="Cell type")
    tissue_colors = {"normal": "#1f4e79", "tumor": "#c55a11"}
    axes[1].scatter(xy[:, 0], xy[:, 1], s=1, c=adata.obs["tissue"].map(tissue_colors).to_numpy()[order], rasterized=True)
    axes[1].legend(handles=[plt.Line2D([], [], marker="o", ls="", color=c, label=t) for t, c in tissue_colors.items()],
                   frameon=False, loc="best")
    axes[1].set(title="Tissue")
    for ax in axes:
        ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(OUT / "umap_cell_types.png", dpi=200); plt.close(fig)

    present = {k: v for k, v in MARKERS.items() if (adata.obs["cell_type"] == k).any()}
    dot = sc.pl.dotplot(adata[adata.obs["cell_type"] != MIXED], present, groupby="cell_type", standard_scale="var", show=False, return_fig=True)
    dot.savefig(OUT / "marker_dotplot.png", dpi=200, bbox_inches="tight"); plt.close("all")

    del adata.uns["rank_genes_groups"]
    adata.write(PROCESSED / "03_annotated.h5ad")


if __name__ == "__main__":
    main()
