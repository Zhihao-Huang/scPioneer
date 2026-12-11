#' Seurat object (pbmc)
#'
#' A Seurat object containing PBMC (Peripheral Blood Mononuclear Cells)
#' single-cell RNA-seq data for demonstration and testing purposes.
#'
#' @format A Seurat object with standard slots (assays, meta.data, reductions,
#'   etc.).
#'
#' @source 10X Genomics PBMC dataset.
#'
#' @docType data
#'
#' @examples
#' pbmc <- data('pbmc')
"pbmc"

#' Sample metadata (meta200)
#'
#' A data.frame containing metadata for 200 example cells, used for
#' demonstration and testing.
#'
#' @format A data.frame with 200 rows and multiple columns of cell-level
#'   metadata.
#'
#' @source Generated for scPioneer examples.
#'
#' @docType data
#'
#' @examples
#' meta200 <- data('meta200')
"meta200"

#' MSigDB pathway list (MSigDBlist)
#'
#' A list object containing all pathways from the Molecular Signatures
#' Database (MSigDB) v7.1. Useful for gene set enrichment analysis.
#'
#' @format A named list where each element corresponds to a pathway and
#'   contains a character vector of gene symbols.
#'
#' @source MSigDB v7.1 (\url{https://www.gsea-msigdb.org/gsea/msigdb})
#'
#' @docType data
#'
#' @return List of all pathways.
#'
#' @examples
#' MSigDBlist <- data('MSigDBlist')
"MSigDBlist"