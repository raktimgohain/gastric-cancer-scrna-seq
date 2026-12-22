# Single-cell RNA-seq of gastric cancer: tumor vs matched normal

A complete single-cell RNA-seq analysis in Python on a public dataset: quality
control, normalization, patient correction, clustering, cell type annotation, a
paired tumor-versus-normal comparison in which the patient, not the cell, is the
unit of analysis, pathway analysis, and a search for malignant cells by inferred
copy number.

This is a personal project on public data. It is not affiliated with any employer
and contains no data from my own research.

## The question

In six patients with gastric adenocarcinoma, each with a primary tumor sample and a
matched normal stomach sample, which cell types are present, and what differs
between tumor and normal within the same patient?

## Data

GEO series [GSE183904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183904):
Kumar V, Ramnarayanan K, Sundar R, et al. Single-Cell Atlas of Lineage States,
Tumor Microenvironment, and Subtype-Specific Expression Programs in Gastric Cancer.
*Cancer Discovery.* 2022;12(3):670-691. doi:[10.1158/2159-8290.CD-21-0683](https://doi.org/10.1158/2159-8290.CD-21-0683).

10x Genomics single-cell RNA-seq, deposited as raw UMI counts with one CSV per
sample. The series has 40 samples. This project uses the six patients who have both
a primary tumor and a matched normal sample with at least 2,000 cells each:
12 samples, 34,589 cells, 26,571 genes.

No data files are stored in this repository. `data/download_data.py` downloads the
series archive from GEO (about 330 MB), checks its MD5, and extracts the 12 samples.
It also downloads the NCBI RefSeq gene annotation (GRCh38.p14, about 57 MB), which
step 6 uses to order genes along the chromosomes.

## How to run

```
pip install -r requirements.txt
python data/download_data.py         # download from GEO, extract 12 samples
python src/01_qc.py                  # quality metrics, gene filter, doublet removal
python src/02_normalize_embed.py     # normalization, variable genes, PCA, Harmony, UMAP
python src/03_cluster_annotate.py    # clustering, marker genes, cell type annotation
python src/04_tumor_vs_normal.py     # paired composition test and pseudobulk expression test
python src/05_pathway_analysis.py    # gene set enrichment analysis with MSigDB Hallmark sets
python src/06_malignant_cells.py     # inferred copy number in epithelial cells
```

The six steps take about ten minutes in total on a two-core machine with 16 GB of
memory. Seeds are fixed; a second run from a fresh download reproduced every table
in `results/` exactly.

## Pipeline

| Step | What it does | Main settings |
|---|---|---|
| 1. QC | Library size, genes detected and mitochondrial share per cell; removes rarely detected genes; Scrublet doublet detection per sample | Genes kept if detected in at least 10 cells |
| 2. Normalize and embed | Median library-size normalization, log2(x + 1), highly variable genes, PCA, Harmony correction for patient, nearest-neighbour graph, UMAP | 4,000 genes (`seurat_v3` on raw counts), 30 of 100 PCs, k = 30 |
| 3. Cluster and annotate | PhenoGraph clustering, robustness across k, Wilcoxon marker genes, lineage annotation from marker-gene scores | k = 30, Leiden with fixed seed |
| 4. Tumor vs normal | Paired Wilcoxon signed-rank on cell type shares; pseudobulk DESeq2 with `~ patient + tissue` | n = 6 pairs, FDR 0.05 |
| 5. Pathways | Preranked gene set enrichment analysis on the DESeq2 statistic | 50 MSigDB Hallmark sets (release 2026.1.Hs), 1,000 permutations, FDR 0.05 |
| 6. Malignant cells | Inferred copy number in epithelial cells against a normal-epithelium reference | Windows of 100 genes; threshold at the 99th percentile of held-out normal cells |

## Results

### Quality control

The deposited cells had already been filtered by the original authors: every cell
has between about 500 and 6,000 detected genes and at most 20% mitochondrial counts
(`results/qc_per_sample.csv`). No further cell filter was applied. Of 26,571 genes,
21,015 were detected in at least 10 cells. Scrublet flagged 388 cells (1.1%) as
doublets, leaving 34,201.

![QC distributions](results/qc_distributions.png)

### Patient correction

Before correction, cells of the same type partly separated by patient. Harmony
raised the mean patient-mixing entropy among each cell's 30 nearest neighbours from
0.56 to 0.68 (0 = all neighbours from one patient, 1 = evenly mixed across the six).

![UMAP before and after Harmony](results/umap_before_after_harmony.png)

### Cell types

PhenoGraph found 37 clusters at k = 30. Clusterings at k = 20, 30, 40 and 50 agreed
with each other at an adjusted Rand index of 0.83 to 0.91
(`results/cluster_robustness.csv`). Each cluster was assigned the lineage with the
highest average marker-gene score. Four small clusters that scored for two lineages
at once were set aside as mixed or low quality.

| Cell type | Cells |
|---|---|
| T / NK cell | 10,756 |
| Epithelial | 9,843 |
| Plasma cell | 5,643 |
| Fibroblast | 2,139 |
| Endothelial | 1,776 |
| Myeloid | 1,651 |
| Pericyte / smooth muscle | 709 |
| B cell | 683 |
| Mast cell | 675 |
| Mixed / low quality (set aside) | 326 |

![UMAP by cell type and tissue](results/umap_cell_types.png)

![Marker genes by cell type](results/marker_dotplot.png)

### Tumor vs matched normal: composition

Cell type shares per sample were compared within patient. With six pairs, the
smallest two-sided p-value a Wilcoxon signed-rank test can return is 0.031, so this
analysis can show direction and consistency but has little power.

| Cell type | Median share, normal | Median share, tumor | Patients higher in tumor | p | FDR |
|---|---|---|---|---|---|
| Plasma cell | 10.5% | 24.3% | 5 of 6 | 0.062 | 0.35 |
| Epithelial | 37.2% | 17.5% | 1 of 6 | 0.094 | 0.35 |
| Mast cell | 1.4% | 2.6% | 4 of 6 | 0.156 | 0.35 |
| Fibroblast | 5.7% | 3.8% | 1 of 6 | 0.156 | 0.35 |
| T / NK cell | 31.1% | 33.5% | 4 of 6 | 0.219 | 0.39 |
| Myeloid | 2.8% | 5.1% | 5 of 6 | 0.312 | 0.40 |
| Endothelial | 3.7% | 3.2% | 2 of 6 | 0.312 | 0.40 |
| B cell | 2.0% | 2.6% | 3 of 6 | 0.688 | 0.77 |
| Pericyte / smooth muscle | 1.5% | 1.4% | 3 of 6 | 0.844 | 0.84 |

No difference passes a 5% false discovery rate. The largest shift is a higher plasma
cell share in tumor in five of six patients. The original study reported increased
plasma cell proportions in diffuse-type tumors; this subset was not selected by
histological subtype, so the two observations are not directly comparable.

![Composition, paired by patient](results/composition_paired.png)

### Tumor vs matched normal: expression

For each cell type with at least 20 cells in all 12 samples, raw counts were summed
per sample and tested with DESeq2 using the design `~ patient + tissue`.

| Cell type | Genes tested | Higher in tumor (FDR < 0.05) | Lower in tumor (FDR < 0.05) |
|---|---|---|---|
| Epithelial | 11,516 | 39 | 8 |
| Endothelial | 7,559 | 7 | 2 |
| Plasma cell | 9,566 | 3 | 0 |
| Myeloid | 7,022 | 2 | 0 |
| T / NK cell | 10,323 | 0 | 2 |

Fibroblasts, B cells, mast cells and pericytes had too few cells in at least one
sample and were not tested. In epithelial cells, the genes lower in tumor include
the pepsinogens (PGA3, PGA4, PGA5), which mark normal gastric chief cells; the genes
higher in tumor include KRT7, S100A4, CXCL5 and the cell-cycle genes CDT1 and PKMYT1.
Full tables are in `results/pseudobulk_de_*.csv`.

![Epithelial volcano plot](results/pseudobulk_volcano_epithelial.png)

### Tumor vs matched normal: pathways

Few single genes pass the significance threshold with six pairs, but a pathway can
shift as a whole. Genes were ranked by their DESeq2 statistic and tested against the
50 MSigDB Hallmark gene sets (Liberzon et al., *Cell Systems* 2015).

| Cell type | Gene sets higher in tumor (FDR < 0.05) | Lower in tumor | Strongest higher in tumor |
|---|---|---|---|
| Epithelial | 23 | 5 | E2F targets, interferon alpha response, G2M checkpoint, interferon gamma response |
| T / NK cell | 12 | 0 | E2F targets, G2M checkpoint, interferon alpha response, interferon gamma response |
| Endothelial | 10 | 6 | MYC targets V1, epithelial-mesenchymal transition, E2F targets, MYC targets V2 |
| Myeloid | 8 | 0 | Epithelial-mesenchymal transition, inflammatory response, complement, coagulation |
| Plasma cell | 2 | 0 | Interferon alpha response, interferon gamma response |

In epithelial cells, the proliferation sets (E2F targets, G2M checkpoint, MYC targets)
and the interferon response sets are higher in tumor; bile acid metabolism and four
other sets are lower. Full tables are in `results/gsea_hallmark_*.csv`.

![Hallmark gene sets, epithelial cells](results/gsea_hallmark_epithelial.png)

### Malignant cells by inferred copy number

Not every epithelial cell in a tumor sample is a cancer cell. Cancer cells usually
carry gains and losses of large chromosome regions, which shift the expression of
neighbouring genes together; `infercnvpy` reads that shift from the RNA data. Half of
the epithelial cells from the normal samples served as the reference. The other half
was held out, and a tumor-sample cell was flagged when its score exceeded the 99th
percentile of those held-out normal cells.

| Patient | Epithelial cells, tumor sample | Flagged | Share | Share flagged in that patient's held-out normal cells |
|---|---|---|---|---|
| NGCII521 | 617 | 121 | 19.6% | 4.5% |
| NGCII525 | 400 | 30 | 7.5% | 0.6% |
| NGCII512 | 474 | 12 | 2.5% | 0.1% |
| NGCII518 | 400 | 10 | 2.5% | 1.5% |
| NGCII514 | 667 | 10 | 1.5% | 0.0% |
| NGCII520 | 617 | 5 | 0.8% | 3.2% |

Two tumors show a population of flagged cells well above the background, each with
its own pattern along the genome: gains on chromosomes 11, 16 and 19 in NGCII521, and
on chromosomes 1 and 20 in NGCII525. In the other four tumors the share of flagged
cells is within the range seen in normal epithelium (0% to 4.5%), so this method does
not identify a malignant population in them.

That limits what can be done next. A comparison of malignant cells with normal
epithelium across patients would rest on two patients and 151 cells, so it was not
run. The epithelial tumor-versus-normal results above should be read as "epithelium
in tumor samples versus epithelium in normal samples", not as "cancer cells versus
normal cells".

![Copy number score and profiles](results/cnv_score_and_profiles.png)

## Why pseudobulk

A common shortcut is to run a Wilcoxon test between all tumor cells and all normal
cells of one type. That treats thousands of cells from six patients as thousands of
independent observations and produces very small p-values that reflect cell count,
not evidence. Here the cells are summed to one profile per sample, so the test has
six paired observations, which is what the study design supports.

## Limitations

- Six patients. The comparison has low power, and the results describe these six
  patients, not gastric cancer in general.
- "Tumor" epithelial cells are every epithelial cell from a tumor sample. Inferred
  copy number found a malignant population in only two of the six tumors (step 6), so
  the epithelial contrast mixes malignant change with a change in which epithelial
  cell types are present.
- Inferred copy number is an indirect reading from RNA. It misses tumors with few
  copy number changes and small malignant populations, and the score of tumor-sample
  epithelium is shifted upward as a whole, which reflects differences in cell types
  and samples as well as copy number. Failing to flag cells in four tumors does not
  show that those samples contain no cancer cells.
- Annotation is at the level of nine major lineages and is rule-based from a fixed
  marker panel. It was not curated cluster by cluster. Parietal and chief cell
  clusters score weakly on the general epithelial markers but are assigned correctly.
- The 0.45 ratio used to set aside mixed clusters is a judgment call.
- Harmony corrects for patient. Malignant cells can be genuinely patient-specific,
  and correction can pull them together.
- Scrublet's automatic threshold flagged few doublets in several samples (6 of about
  2,600 in three tumor samples); some doublets probably remain.
- Clinical variables (stage, histological subtype, treatment) were not used.
- Pathway results inherit the limits of the expression comparison they are built on. The
  epithelial result in particular reflects both malignant change and a different mix of
  epithelial cell types.

## Repository structure

```
data/      download script (no data files)
src/       six analysis steps, run in order
results/   tables and figures produced by the six steps
```

## Acknowledgement

The order of steps and several settings (median library-size normalization with
log2, 4,000 highly variable genes from raw counts, 30 principal components, k = 30,
PhenoGraph, clustering robustness by adjusted Rand index, neighbourhood entropy for
batch mixing) follow the single-cell analysis workshop of the Single Cell Research
Initiative at Memorial Sloan Kettering. All code in this repository was written for
this project.
