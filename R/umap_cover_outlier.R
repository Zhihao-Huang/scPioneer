#' Adjust layer of points to cover outliers
#'
#' Reorder cell names so that non-majority cells (outliers) are drawn last
#' when plotting, ensuring they are visible on top of the dominant population.
#'
#' @param object A Seurat object.
#' @param annotation Name of the metadata column containing cell annotations
#'   (e.g. cell types or clusters).
#' @param seurat_clusters Name of the metadata column containing Seurat
#'   cluster assignments. Default is 'seurat_clusters'.
#' @param reduction Name of the dimensional reduction to use for extracting
#'   cell coordinates. Default is 'umap'.
#'
#' @return A character vector of cell names ordered so that the majority
#'   annotation cells within each Seurat cluster come first, and outlier cells
#'   (non-majority) are placed at the end.
#'
#' @importFrom dplyr group_by summarise
#'
#' @export
cover_outlier <- function(object, annotation, 
                          seurat_clusters = 'seurat_clusters', 
                          reduction = 'umap') {
  df <- cbind(object@reductions[[reduction]]@cell.embeddings[,1:2],
              object@meta.data[,c(annotation, seurat_clusters)])
  colnames(df)[3:4] <- c('annotation','seurat_clusters')
  suerat_cluster_max_anno <- df %>% group_by(seurat_clusters) %>% 
    summarise(max_anno = names(which.max(table(annotation))))
  if (!is.factor(df$annotation)) {
    df$annotation <- factor(df$annotation)
  }
  # add points with high density.
  cell.order <- c()
  for ( i in levels(df$annotation)) {
    cellname <- rownames(df)[df$annotation == suerat_cluster_max_anno$max_anno & 
                               df$seurat_clusters == suerat_cluster_max_anno$seurat_clusters]
    cell.order <- c(cell.order, cellname)
  }
  # add outlier in the end.
  cell.order <- c(cell.order, rownames(df)[!rownames(df) %in% cell.order])
  cell.order <- cell.order[!duplicated(cell.order)]
  return(cell.order)
}
