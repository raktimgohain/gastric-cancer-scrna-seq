"""Step 5: pathway analysis of the tumor vs normal expression differences.

For each cell type tested in step 4, all genes are ranked by their DESeq2 Wald
statistic (positive = higher in tumor, negative = lower in tumor). Gene set
enrichment analysis (GSEA, preranked) then asks, for each of the 50 MSigDB Hallmark
gene sets, whether its genes sit toward the top or the bottom of that ranking more
than expected by chance. This uses every gene, not only those that passed the
significance threshold on their own.

Gene sets: MSigDB Hallmark collection (Liberzon et al., Cell Systems 2015),
release 2026.1.Hs, downloaded from the Broad Institute by gseapy.

Input:  results/pseudobulk_de_<cell type>.csv
Output: results/gsea_hallmark_<cell type>.csv, results/gsea_hallmark_summary.csv,
        results/gsea_hallmark_epithelial.png

Run from the repository root:  python src/05_pathway_analysis.py
"""
from pathlib import Path

import gseapy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

MSIGDB_RELEASE = "2026.1.Hs"
CELL_TYPES = ["epithelial", "endothelial", "myeloid", "plasma_cell", "t_nk_cell"]
PLOT_CELL_TYPE = "epithelial"
FDR = 0.05
PERMUTATIONS = 1000
SEED = 0
OUT = Path("results")


def main():
    hallmark = gseapy.Msigdb().get_gmt(category="h.all", dbver=MSIGDB_RELEASE)
    print(f"Hallmark gene sets: {len(hallmark)} (MSigDB {MSIGDB_RELEASE})")

    summary = []
    for cell_type in CELL_TYPES:
        de = pd.read_csv(OUT / f"pseudobulk_de_{cell_type}.csv", index_col=0)
        ranking = de["stat"].dropna().sort_values(ascending=False)

        result = gseapy.prerank(rnk=ranking, gene_sets=hallmark, min_size=15, max_size=500,
                                permutation_num=PERMUTATIONS, seed=SEED, threads=2, outdir=None, verbose=False)
        table = result.res2d[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Tag %", "Lead_genes"]].copy()
        table["Term"] = table["Term"].str.replace("HALLMARK_", "")
        for column in ["ES", "NES", "NOM p-val", "FDR q-val"]:
            table[column] = table[column].astype(float)
        table = table.sort_values("NES", ascending=False)
        table.round(4).to_csv(OUT / f"gsea_hallmark_{cell_type}.csv", index=False)

        significant = table[table["FDR q-val"] < FDR]
        up, down = significant[significant["NES"] > 0], significant[significant["NES"] < 0]
        summary.append({
            "cell_type": cell_type,
            "gene_sets_tested": len(table),
            "higher_in_tumor": len(up),
            "lower_in_tumor": len(down),
            "top_higher_in_tumor": ", ".join(up["Term"].head(4)),
            "top_lower_in_tumor": ", ".join(down.sort_values("NES")["Term"].head(4)),
        })
        if cell_type == PLOT_CELL_TYPE:
            plot(significant, cell_type)

    summary = pd.DataFrame(summary).set_index("cell_type")
    summary.to_csv(OUT / "gsea_hallmark_summary.csv")
    print(summary.to_string())


def plot(significant: pd.DataFrame, cell_type: str) -> None:
    data = significant.sort_values("NES")
    colors = ["#c55a11" if nes > 0 else "#1f4e79" for nes in data["NES"]]
    fig, ax = plt.subplots(figsize=(7, 0.28 * len(data) + 1.2))
    ax.barh(data["Term"].str.replace("_", " "), data["NES"], color=colors)
    ax.axvline(0, color="grey", lw=0.8)
    ax.set(xlabel="Normalized enrichment score (positive = higher in tumor)",
           title=f"Hallmark gene sets, {cell_type} cells, FDR < {FDR}")
    ax.tick_params(axis="y", labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(OUT / f"gsea_hallmark_{cell_type}.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
