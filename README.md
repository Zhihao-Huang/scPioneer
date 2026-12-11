# scPioneer

A toolkit for single-cell RNA-seq analysis: quality control, normalization and
clustering, differential expression, cell-type annotation, pathway enrichment
and publication-oriented visualization.

**Version:** 2.2.0  
**License:** GPL-3  
**Author:** Zhihao Huang (zhihao.jnu@gmail.com, ORCID: 0000-0003-3136-3720)

## Installation

```r
# install.packages("remotes")
remotes::install_local("path/to/scPioneer", dependencies = FALSE)
library(scPioneer)
```

Most functions depend on **Seurat 5**. Bioconductor dependencies can be
installed with:

```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "AUCell", "BiocFileCache", "BiocNeighbors", "BiocParallel", "celldex",
  "circlize", "clustree", "ComplexHeatmap", "GSEABase", "limma",
  "org.Hs.eg.db", "presto", "S4Vectors", "scRNAseq", "SingleCellExperiment",
  "SingleR"
))
```

Optional Python backends (`reticulate`) are required only for Meld, scVI and
DAseq / FR-Perturb workflows.

## Quick start

```r
library(scPioneer)
data(pbmc)                      # bundled example Seurat object

# Quality control / clustering
pbmc <- PHASE1_run_Seurat_v5_QC_clustering(pbmc)

# Visualization
FeaturePlot2(pbmc, features = c("CD3D", "CD79A", "CD14"))
DotPlot_split(pbmc, genelist = list(
  T_cell = c("CD3D", "CD8A"),
  B_cell = c("CD79A", "MS4A1")
))

# Differential expression and enrichment
deg <- DEG_Seurat_wilcox(pbmc, group.by = "Annotation", ident.1 = "B", ident.2 = "NK")
go  <- clusterGO(deg)
GOplot(go, simplify.terms.word = TRUE)
```

## Main function groups

| Area | Representative functions |
| --- | --- |
| QC and clustering | `PHASE1_run_Seurat_v5_QC_clustering`, `QC_MAD`, `QC_filtered`, `SE_evaluation` |
| Differential expression | `DEG_Seurat_wilcox`, `DEG_DESeq2`, `DEG_edgeR`, `DEG_MAST`, `DEG_GSFA`, `DEG_DAseq`, `run_DEG` |
| Annotation | `anno_top_gene`, `Annotation`, `Get_symbol_ensembl_ID`, `orthologs_mm_hs` |
| Enrichment | `clusterGO`, `clusterKEGG`, `GSEA_all`, `GSEA_pair`, `enrichMSigDB`, `GOplot`, `GOheatmap` |
| Visualization | `FeaturePlot2`, `DotPlot2`, `DotPlot_split`, `violinplot`, `plot_heatmap`, `DimPlot_idx` |
| Spatial / TCR | `plot_Roe`, `shareTCRdata_order`, `plot_venn_TCR_share` |
| Utilities | `Template`, `List_predicted_celltypes`, `scrublet_R`, `data_score` |

`?function_name` shows the full parameter documentation.

## Data and repository notes

- `data/pbmc.rda` (~88 MB) and `R/sysdata.rda` (~40 MB) are large. For GitHub,
  enable [Git LFS](https://git-lfs.com/) before adding them, or host them
  separately and document the download step.
- Working files (`.RData`, `.Rhistory`, `.Rproj.user/`, `result/`, `data-raw/`,
  `test/`, build tarballs) are intentionally excluded via `.gitignore` and
  `.Rbuildignore`; they are not part of the distributed package.
- Some functions have lab-specific default paths (Python interpreters, helper
  scripts, reference directories), for example `python2use` in
  `DEG_FRperturb()` / `DEG_Meld()` / `DEG_scvi()` / `DEG_DAseq()`, `AI.script`
  in the plotting functions and `file.dir` in `orthologs_mm_hs()`. Pass your own
  paths when calling these functions.
- The source code was documented with roxygen2; `NAMESPACE` and `man/` are
  checked in so the package can be installed without regenerating docs.

## Citation

If you use scPioneer in a publication, please cite the package and the author's
ORCID record: <https://orcid.org/0000-0003-3136-3720>.
