#' Negative binomial method in Seurat FindMarkers
#'
#' Perform differential expression analysis using a negative binomial
#' generalized linear model via Seurat's FindMarkers function.
#'
#' @param object A Seurat object.
#' @param ident.1 Identity class for group 1 cells to test.
#' @param ident.2 Identity class for group 2 cells to test. If NULL, all other
#'   cells are used.
#' @param group.by Name of metadata column or vector to group cells by. Default
#'   uses the active identities.
#' @param min.pct Minimum fraction of cells in either of the two groups
#'   expressing the gene. Default is 0.
#' @param logfc.threshold Limit testing to genes with average log fold change
#'   above this value. Default is 0.
#' @param latent.vars Latent variables to include as covariates in the model.
#'   Passed to \code{\link[Seurat]{FindMarkers}}.
#' @param p.adjust.method Method for p-value adjustment passed to
#'   \code{\link[stats]{p.adjust}}. If NULL (default), uses the adjusted
#'   p-values from Seurat.
#' @param verbose Print progress and diagnostic messages. Default is TRUE.
#' @param ... Additional arguments passed to \code{\link[Seurat]{FindMarkers}}.
#'
#' @return A data.frame of differentially expressed genes with columns:
#'   \item{p_val}{Raw p-value}
#'   \item{avg_log2FC}{Average log2 fold change}
#'   \item{pct.1}{Percentage of cells in group 1 expressing the gene}
#'   \item{pct.2}{Percentage of cells in group 2 expressing the gene}
#'   \item{p_val_adj}{Adjusted p-value}
#'   \item{gene}{Gene name}
#'   \item{cluster}{Comparison label (ident.1_vs_ident.2)}.
#'
#' @importFrom Seurat FindMarkers
#' @importFrom stats p.adjust
#'
#' @export
DEG_Seurat_negbinom <- function(object, ident.1, ident.2, 
                            group.by = NULL, 
                            min.pct = 0, logfc.threshold = 0, 
                            latent.vars = NULL, p.adjust.method = NULL,
                            verbose = T, ...) {
  DEG <- FindMarkers(object, ident.1 = ident.1, ident.2 = ident.2, 
                     group.by = group.by, test.use = 'negbinom', 
                     min.pct = min.pct, logfc.threshold = logfc.threshold, 
                     latent.vars = latent.vars,
                     verbose = verbose, ...)
  DEG <- DEG[order(DEG$avg_log2FC, decreasing = T), ]
  DEG$gene <- rownames(DEG)
  DEG$cluster <- paste0(ident.1, "_vs_", ident.2)
  colnames(DEG)[5] <- "p_val_adj"
  if (!is.null(p.adjust.method)) DEG$p_val_adj <- p.adjust(DEG$p_val, method = p.adjust.method)
  return(DEG)
}