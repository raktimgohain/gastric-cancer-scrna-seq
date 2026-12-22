"""Step 4: compare tumor with matched normal tissue across the six patients.

Two questions, both answered with the patient as the unit of analysis (n = 6 pairs),
not the cell. Cells from one patient are not independent observations, so testing
cell against cell would overstate the evidence.

  A. Composition: does the share of each cell type differ between tumor and normal?
     Paired Wilcoxon signed-rank test on the six within-patient differences.
  B. Expression: within a cell type, which genes differ between tumor and normal?
     Sum the counts of that cell type per sample ("pseudobulk"), then a paired
     negative-binomial model (DESeq2: ~ patient + tissue).

Input:  data/processed/03_annotated.h5ad
Output: results/composition_per_sample.csv, results/composition_test.csv,
        results/composition_paired.png, results/pseudobulk_de_summary.csv,
        results/pseudobulk_de_<cell type>.csv, results/pseudobulk_volcano_epithelial.png

Run from the repository root:  python src/04_tumor_vs_normal.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control, wilcoxon

MIXED = "Mixed / low quality"
MIN_CELLS_PER_SAMPLE = 20     # a cell type is tested only if every sample has at least this many of its cells
MIN_TOTAL_COUNT = 10          # a gene is tested only if it has at least this many counts in at least 6 pseudobulk samples
ALPHA = 0.05                  # false discovery rate
VOLCANO_CELL_TYPE = "Epithelial"
OUT = Path("results")
PROCESSED = Path("data/processed")


def composition(adata) -> None:
    obs = adata.obs[adata.obs["cell_type"] != MIXED]
    counts = pd.crosstab([obs["patient"], obs["tissue"]], obs["cell_type"].astype(str))
    shares = counts.div(counts.sum(axis=1), axis=0)
    shares.round(4).to_csv(OUT / "composition_per_sample.csv")

    tumor, normal = shares.xs("tumor", level="tissue"), shares.xs("normal", level="tissue")
    tests = pd.DataFrame({
        "median_share_normal": normal.median(),
        "median_share_tumor": tumor.median(),
        "patients_higher_in_tumor": (tumor > normal).sum(),
        "p_value": [wilcoxon(tumor[c], normal[c]).pvalue for c in shares.columns],
    })
    tests["fdr"] = false_discovery_control(tests["p_value"], method="bh")
    tests = tests.sort_values("p_value")
    tests.round(4).to_csv(OUT / "composition_test.csv")
    print("A. composition, tumor vs matched normal (paired Wilcoxon signed-rank, n = 6 patients)")
    print(tests.round(4).to_string(), "\n")

    cell_types = tests.index.tolist()
    fig, axes = plt.subplots(1, len(cell_types), figsize=(1.55 * len(cell_types), 3.4))
    for ax, cell_type in zip(axes, cell_types):
        for patient in tumor.index:
            ax.plot([0, 1], [100 * normal.loc[patient, cell_type], 100 * tumor.loc[patient, cell_type]],
                    color="grey", lw=0.8, marker="o", ms=3.5, mfc="white")
        ax.set(xticks=[0, 1], xlim=(-0.4, 1.4), ylim=(0, None))
        ax.set_xticklabels(["Normal", "Tumor"], fontsize=8)
        ax.set_title(f"{cell_type}\np = {tests.loc[cell_type, 'p_value']:.3f}", fontsize=8)
        ax.tick_params(axis="y", labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Share of the sample's cells (%)", fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "composition_paired.png", dpi=200); plt.close(fig)


def pseudobulk(adata, cell_type: str):
    """Sum raw counts over the cells of one cell type in each sample: samples x genes."""
    cells = adata[adata.obs["cell_type"] == cell_type]
    samples = sorted(cells.obs["sample"].unique())
    summed = np.vstack([np.asarray(cells[cells.obs["sample"] == s].layers["counts"].sum(axis=0)).ravel() for s in samples])
    counts = pd.DataFrame(summed.astype(int), index=samples, columns=adata.var_names)
    metadata = cells.obs.groupby("sample", observed=True)[["patient", "tissue"]].first().loc[samples]
    return counts, metadata.astype(str)


def expression(adata) -> None:
    per_sample = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"].astype(str))
    testable = [c for c in per_sample.columns if c != MIXED and per_sample[c].min() >= MIN_CELLS_PER_SAMPLE]
    skipped = [c for c in per_sample.columns if c != MIXED and c not in testable]
    print(f"B. pseudobulk differential expression; cell types with at least {MIN_CELLS_PER_SAMPLE} cells in all 12 samples:")
    print("   tested:", ", ".join(testable), "| not tested:", ", ".join(skipped))

    summary = []
    for cell_type in testable:
        counts, metadata = pseudobulk(adata, cell_type)
        counts = counts.loc[:, (counts >= MIN_TOTAL_COUNT).sum(axis=0) >= 6]
        dds = DeseqDataSet(counts=counts, metadata=metadata, design="~patient + tissue", quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=["tissue", "tumor", "normal"], alpha=ALPHA, quiet=True)
        stats.summary()
        result = stats.results_df.dropna(subset=["padj"]).sort_values("pvalue")
        name = cell_type.lower().replace(" / ", "_").replace(" ", "_")
        result.round(5).to_csv(OUT / f"pseudobulk_de_{name}.csv")
        significant = result[result["padj"] < ALPHA]
        summary.append({
            "cell_type": cell_type,
            "min_cells_per_sample": int(per_sample[cell_type].min()),
            "genes_tested": len(result),
            "higher_in_tumor": int((significant["log2FoldChange"] > 0).sum()),
            "lower_in_tumor": int((significant["log2FoldChange"] < 0).sum()),
            "top_higher_in_tumor": ", ".join(significant[significant["log2FoldChange"] > 0].index[:8]),
        })
        if cell_type == VOLCANO_CELL_TYPE:
            volcano(result, cell_type)
    summary = pd.DataFrame(summary).set_index("cell_type")
    summary.to_csv(OUT / "pseudobulk_de_summary.csv")
    print(summary.to_string())


def volcano(result: pd.DataFrame, cell_type: str) -> None:
    significant = result["padj"] < ALPHA
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    ax.scatter(result.loc[~significant, "log2FoldChange"], -np.log10(result.loc[~significant, "pvalue"]),
               s=4, color="#bfbfbf", rasterized=True)
    ax.scatter(result.loc[significant, "log2FoldChange"], -np.log10(result.loc[significant, "pvalue"]),
               s=6, color="#c55a11", rasterized=True, label=f"FDR < {ALPHA}")
    for gene, row in result[significant].head(6).iterrows():
        ax.annotate(gene, (row["log2FoldChange"], -np.log10(row["pvalue"])), fontsize=7,
                    xytext=(3, 2), textcoords="offset points")
    ax.axvline(0, color="grey", lw=0.8)
    ax.set(xlabel="log2 fold change, tumor vs matched normal", ylabel="-log10 p-value",
           title=f"{cell_type} cells: pseudobulk, paired by patient")
    ax.legend(frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / f"pseudobulk_volcano_{cell_type.lower()}.png", dpi=200); plt.close(fig)


def main():
    adata = sc.read_h5ad(PROCESSED / "03_annotated.h5ad")
    composition(adata)
    expression(adata)


if __name__ == "__main__":
    main()
