#' Pairwise DEG using miloDE. Employ edgeR testing (using glmQLFit) within each neighbourhood.
#' Refer to https://github.com/MarioniLab/miloDE?tab=readme-ov-file
#'
#' @param object A Seurat object.
#' @param groupname Column name in meta.data containing two groups for DEG analysis.
#' @param ident.1 One cluster/group in groupname.
#' @param ident.2 Another cluster/group in groupname.
#' @param covariates Character vector of column names in meta.data to use in the model design (default NULL).
#' @param samplename Column name in meta.data identifying samples/replicates (default NULL, uses "orig.ident").
#' @param min.pct Minimum fraction of cells in either of the two populations in which a gene must be detected (default 0.2).
#' @param logfc.threshold Minimum absolute log2 fold-change value for filtering (default 0).
#' @param reducedDim_name Character, name of the reduced dimension slot to use for neighbourhood assignment (default "PCA").
#' @param k Integer, number of neighbours to use for neighbourhood assignment (default 25).
#' @param order Integer, order of neighbours to use (1 or 2, default 2).
#' @param min_n_cells_per_sample Minimum number of cells per sample for neighbourhood testing (default 3).
#' @param min_count Minimum count threshold for gene filtering (default 3).
#' @param min.cell Minimum number of cells in each group for a neighbourhood to be retained (default 50).
#' @param filtering Logical, whether to filter neighbourhoods (default TRUE).
#' @param n.cores Integer, number of cores for parallel processing (default 1).
#'
#' @return A list with two components:
#'   \item{obj}{The Milo object (SingleCellExperiment with neighbourhoods).}
#'   \item{de_results}{Data frame of differential expression results with columns: p_val, avg_log2FC, pct.1, pct.2, p_val_adj, gene, and cluster.}
#'
#' @examples
#' obj <- readRDS('./data/obj_pct01_logfc01.rds')
#' DEG <- DEG_miloDE(object = obj, samplename = 'Sample',groupname = 'crispr', min.cell = 20,covariates = c('crispr','Sample','percent.mt'))
#'
#' @export
DEG_miloDE <- function(object, groupname, ident.1, ident.2, covariates = NULL, samplename = NULL, 
                       min.pct = 0.2, logfc.threshold = 0,
                       reducedDim_name = "PCA", k = 25, order = 2, 
                       min_n_cells_per_sample = 3, min_count = 3, min.cell = 50, 
                       filtering = TRUE, n.cores = 1) {
  if (is.null(samplename)) samplename <- 'orig.ident'
  # filter genes
  fc_results <- filter_gene(object = object, group.by = groupname,
                            ident.1 = ident.1, ident.2 = ident.2, min.pct = min.pct, 
                            logfc.threshold = logfc.threshold, slot = 'data', 
                            return.fcresult = T)
  fc_results$gene <- rownames(fc_results)
  object <- object[rownames(fc_results),]
  object$groupname <- object@meta.data[,groupname]
  object$groupname <- factor(object$groupname, levels = c(ident.1, ident.2))
  sce <- Seurat::as.SingleCellExperiment(object)
  # Neighbourhood assignment
  scemilo = assign_neighbourhoods(sce, k = k, order = order, 
                                  filtering = filtering, reducedDim_name = reducedDim_name)
  nhoods_mat <- nhoods(scemilo)
  nhoods_group <- as.matrix(nhoods_mat) * as.numeric(object$groupname)
  nhoods_check <- apply(nhoods_group, 2, function(x) any(table(as.character(x)) < min.cell))
  nhoods_check <- as.vector(nhoods_check)
  if (any(nhoods_check)) {
    warning(paste0('Neighbourhoods ',paste(which(nhoods_check), collapse = ','), ' have groups with cells fewer than ', min.cell, '. Descarded.'))
  }
  # DE testing
  DEG = de_test_neighbourhoods(scemilo, sample_id = samplename, subset_nhoods = which(!nhoods_check),
                               min_n_cells_per_sample = min_n_cells_per_sample,
                               min_count = min_count,
                               design = ~groupname, 
                               covariates = c('groupname', covariates),
                               BPPARAM = MulticoreParam(n.cores),
                               verbose = TRUE)
  DEG <- as.data.frame(DEG)
  colnames(DEG)[4] <- 'p_val'
  colnames(DEG)[5] <- 'p_val_adj'
  DEG <- left_join(DEG[, c('p_val','p_val_adj', 'gene')], fc_results, by = 'gene')
  DEG <- DEG[,c('p_val', 'avg_log2FC', 'pct.1', 'pct.2', 'p_val_adj','gene')]
  DEG <- DEG %>% mutate(cluster = ifelse(avg_log2FC < 0, 2, 1)) %>% arrange(cluster,p_val_adj) %>% mutate(cluster = ifelse(cluster == 1, ident.1, ident.2))
  Milo_results <- list(obj = scemilo, de_results = DEG)
  return(Milo_results)
}