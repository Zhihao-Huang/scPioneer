#' Pairwise DEG using SCDE
#'
#' @param object A Seurat object.
#' @param groupname Column name in meta.data containing two groups for DEG analysis.
#' @param ident.1 One cluster/group in groupname.
#' @param ident.2 Another cluster/group in groupname (default NULL).
#' @param batchname Character vector of column names in meta.data to include as batch/covariate effects (default NULL).
#' @param min.pct Minimum fraction of cells in either of the two populations in which a gene must be detected (default 0.2).
#' @param logfc.threshold Minimum absolute log2 fold-change value for filtering (default 0).
#' @param adjust.method Method for multiple testing correction. One of "bonferroni", "holm", "hochberg", "hommel", "BH", "BY", "fdr", "none".
#' @param length.out Integer, number of points (resolution) of the expression magnitude grid (default 400).
#' @param n.randomizations Integer, number of bootstrap randomizations to be performed (default 100).
#' @param n.cores Integer, number of cores for parallel processing (default 1).
#' @param verbose Integer, verbosity level (0 = silent, 1 = verbose). Passed to SCDE functions (default 1).
#' @param ... Parameters passed to \code{GetAssayData}.
#'
#' @return A data frame of differential expression results with columns: p_val, avg_log2FC, pct.1, pct.2, p_val_adj, gene, and cluster.
#'
#' @references https://hms-dbmi.github.io/scde/index.html; https://hms-dbmi.github.io/scw/differential-expression.html
#'
#' @examples
#' pbmc <- readRDS('../data/pbmc_v4.rds')
#' pbmc <- subset(pbmc, Annotation %in% c('B','NK'))
#' pbmc$Annotation <- factor(pbmc$Annotation, levels = unique(pbmc$Annotation))
#' # includes random effects
#' pbmc$batch <- c(rep('sample1',100), rep('sample2',100),rep('sample3',299))
#' DEG <- DEG_SCDE(pbmc, groupname = 'Annotation', ident.1 = 'B', ident.2 = 'NK', batchname  = 'batch', verbose = 0)
#'
#' @export
DEG_SCDE <- function(object, groupname, ident.1, ident.2 = NULL, batchname = NULL,
                     min.pct = 0.2, logfc.threshold = 0,
                     adjust.method = c('bonferroni','holm', 'hochberg', 'hommel', 'BH', 'BY', 'fdr', 'none'),
                     length.out = 400,
                     n.randomizations  =  100,
                     n.cores = 1, verbose = 1, ...) {
  adjust.method <- match.arg(arg = NULL, choices = adjust.method)
  fc_results <- filter_gene(object = object, group.by = groupname,
                            ident.1 = ident.1, ident.2 = ident.2, min.pct = min.pct, 
                            logfc.threshold = logfc.threshold, slot = 'data', 
                            return.fcresult = T)
  fc_results$gene <- rownames(fc_results)
  # filter genes
  object <- object[rownames(fc_results),]
  # Select groups
  object <- subset(object, cells = colnames(object)[object@meta.data[,groupname] %in% c(ident.1, ident.2)])
  # load raw counts
  cd <- as.matrix(GetAssayData(object,slot = 'counts',...))
  # factor determining cell types
  sg <- object@meta.data[,groupname]
  if (is.null(levels(sg))) {
    sg <- factor(sg, levels = unique(sg))
  }
  # the group factor should be named accordingly
  names(sg) <- colnames(cd)  
  mode(cd) <- 'integer'
  sg <- sg[colnames(cd)]
  message(Sys.time(), ' Calculating SCDE error models using n.cores: ', n.cores,'...')
  o.ifm <- scde.error.models(counts = cd, groups = sg, n.cores = n.cores, 
                             min.size.entries = nrow(cd),
                             threshold.segmentation = TRUE, save.crossfit.plots = FALSE,
                             save.model.plots = FALSE, verbose = verbose)
  # filter out cells that don't show positive correlation with
  # the expected expression magnitudes (very poor fits)
  valid.cells <- o.ifm$corr.a > 0
  print(table(valid.cells))
  o.ifm <- o.ifm[valid.cells, ]
  message(Sys.time(), ' Estimating gene expression prior... ')
  o.prior <- scde.expression.prior(models = o.ifm, counts = cd, length.out = length.out, show.plot = FALSE)
  # run differential expression tests on all genes.
  # groups
  groups <- sg[rownames(o.ifm)]
  message(Sys.time(), ' Testing for differential expression...')
  if ( is.null(batchname) | is.numeric(pbmc@meta.data[,batchname]) ) {
    if ( is.numeric(pbmc@meta.data[,batchname]) ) message('Numeric batch is not allowed. Skip batch correction.')
    ediff <- scde.expression.difference(o.ifm, cd, o.prior, groups = groups,
                                        n.randomizations = n.randomizations,
                                        n.cores = n.cores, verbose = verbose)
  }else{
    batch <- object@meta.data[rownames(o.ifm),batchname]
    if (!is.numeric(batch) & is.null(levels(batch))) batch <- factor(batch, levels = unique(batch))
    names(batch) <- rownames(o.ifm)
    ediff <- scde.expression.difference(o.ifm, cd, o.prior, groups = groups,
                                        n.randomizations = n.randomizations,
                                        n.cores = n.cores, verbose = verbose,
                                        batch = batch)
    ediff <- ediff$batch.adjusted
  }
  ediff <- ediff[order(ediff$ce,decreasing = T),]
  ediff$p_val <- 2*pnorm(abs(ediff$Z),lower.tail=F) # 2-tailed p-value
  #ediff$p_val_adj <- 2*pnorm(abs(ediff$cZ),lower.tail=F) # Adjusted to control for FDR
  ediff$p_val_adj <- p.adjust(ediff$p_val, method = adjust.method)
  ediff$gene <- rownames(ediff)
  DEG <- left_join(ediff[, c('p_val','p_val_adj', 'gene')], fc_results, by = 'gene')
  DEG <- DEG[,c('p_val', 'avg_log2FC', 'pct.1', 'pct.2', 'p_val_adj','gene')]
  DEG <- DEG %>% mutate(cluster = ifelse(avg_log2FC < 0, 2, 1)) %>% arrange(cluster,p_val_adj) %>% mutate(cluster = ifelse(cluster == 1, ident.1, ident.2))
  message(Sys.time(), ' Testing for differential expression was done.')
  return(DEG)
}


