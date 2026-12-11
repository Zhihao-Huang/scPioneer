#' Highlight clusters in UMAP embedding
#'
#' For each cluster in the ArchRProject, create a UMAP plot highlighting that
#' cluster's cells. Plots are arranged in a grid for comparison.
#'
#' @param object An \code{ArchRProject} object.
#' @param colorBy Name of the color data source in the ArchRProject
#'   (e.g. 'cellColData'). Default is 'cellColData'.
#' @param name Name of the column in \code{cellColData} used for cluster
#'   assignment. Default is 'Clusters'.
#' @param size Point size in the embedding plot. Default is 0.1.
#' @param size.title Font size for plot titles. Default is 10.
#' @param embedding Name of the embedding to use. Default is 'UMAP'.
#' @param ncol Number of columns for the combined grid of plots. If NULL,
#'   \code{plot_grid} determines automatically.
#'
#' @return A combined plot (via \code{\link[cowplot]{plot_grid}}) with one
#'   facet per cluster, each highlighting that cluster's cells.
#'
#' @importFrom ArchR plotEmbedding getCellNames
#' @importFrom cowplot plot_grid
#' @importFrom ggplot2 theme element_blank element_text xlab ylab unit
#'
#' @export
ArchR_highallcl <- function(object, colorBy = "cellColData", name = "Clusters",
                            size = 0.1,size.title = 10,
                            embedding = "UMAP", ncol = NULL) {
  plist <- list()
  for (i in unique(object@cellColData$Clusters)) {
    cellID <- getCellNames(object)[object@cellColData$Clusters == i]
    p <- plotEmbedding(ArchRProj = object, colorBy = colorBy, name = name,
                       embedding = embedding, highlightCells = cellID, 
                       keepAxis = F)
    p <- p + ggtitle(i) + theme(legend.position = 'None',
                                plot.margin = unit(c(0, 0, 0, 0), "cm"),
                                axis.text.x=element_blank(),
                                axis.ticks.x=element_blank(),
                                axis.text.y=element_blank(),
                                axis.ticks.y=element_blank(),
                                plot.title = element_text(hjust = 0.5,
                                                          size = size.title)) +
    xlab('') + ylab('') 
    p$data <- p$data[order(p$data$color, decreasing = T),]
    plist[[i]] <- p
  }
  do.call(cowplot::plot_grid, c(list(ncol = ncol),plist))
}
#' Highlight a single cluster in UMAP embedding
#'
#' Create a UMAP plot highlighting cells belonging to a specified cluster.
#'
#' @param object An \code{ArchRProject} object.
#' @param cl The name of the cluster to highlight.
#' @param colorBy Name of the color data source in the ArchRProject
#'   (e.g. 'cellColData'). Default is 'cellColData'.
#' @param name Name of the column in \code{cellColData} used for cluster
#'   identification. Default is 'Clusters'.
#' @param size Point size in the embedding plot. Default is 0.1.
#' @param size.title Font size for plot title. Default is 10.
#' @param embedding Name of the embedding to use. Default is 'UMAP'.
#'
#' @return A ggplot object showing the UMAP embedding with the selected
#'   cluster highlighted.
#'
#' @importFrom ArchR plotEmbedding getCellNames
#'
#' @export
ArchR_one_cl <- function(object, cl, colorBy = "cellColData", name = "Clusters",
                            size = 0.1,size.title = 10,
                            embedding = "UMAP") {
  cellID <- getCellNames(object)[object@cellColData$Clusters == cl]
  p <- plotEmbedding(ArchRProj = object, colorBy = colorBy, name = name,
                     embedding = embedding, highlightCells = cellID, 
                     keepAxis = F)
  p <- p + ggtitle(cl) + theme(legend.position = 'None',
                               plot.margin = unit(c(0, 0, 0, 0), "cm"),
                               axis.text.x=element_blank(),
                               axis.ticks.x=element_blank(),
                               axis.text.y=element_blank(),
                               axis.ticks.y=element_blank(),
                               plot.title = element_text(hjust = 0.5,
                                                         size = size.title)) +
    xlab('') + ylab('') 
  p$data <- p$data[order(p$data$color, decreasing = T),]
  p
}

#' Plot embedding (custom wrapper)
#'
#' A customizable wrapper around ArchR embedding data for generating UMAP
#' scatter plots with optional labels, AI-friendly rasterization, and
#' flexible color/legend settings.
#'
#' @param ArchRProj An \code{ArchRProject} object.
#' @param embedding Name of the embedding to use. Default is 'UMAP'.
#' @param name Name of the column in \code{cellColData} to color points by.
#'   Default is 'Sample'.
#' @param AI.friendly Logical; if TRUE, source the AI script and apply
#'   \code{ggAIplot} for AI-compatible rasterization. Default is FALSE.
#' @param AI.script Path to the R script containing the \code{ggAIplot}
#'   function. Used when \code{AI.friendly = TRUE}.
#' @param label.name Optional column name in \code{cellColData} to use for
#'   cluster labels overlaid on the plot.
#' @param label.size Font size for cluster labels. Default is 4.
#' @param color Optional named vector of colors for the groups. If NULL,
#'   colors are generated automatically via
#'   \code{\link[ArchR]{paletteDiscrete}}.
#' @param cell.order Optional character vector specifying the order of cell
#'   groups in the plot.
#' @param pt.size Point size. Default is 0.1.
#' @param legend.position Position of the legend. Default is 'bottom'.
#' @param legend.text.size Font size for legend text. Default is 10.
#' @param legend.point.size Size of legend point symbols. Default is 4.
#' @param legend.nrow Number of rows in the legend. Default is 3.
#'
#' @return A ggplot object of the embedding plot.
#'
#' @importFrom ArchR getEmbedding paletteDiscrete
#' @importFrom ggplot2 ggplot aes geom_point theme_bw scale_color_manual
#'   guides guide_legend element_text element_blank
#' @importFrom Seurat LabelClusters
#'
#' @export
plotEmbedding2 <- function(ArchRProj = NULL, embedding = "UMAP",
                           name = "Sample",
                           AI.friendly = F,
                           AI.script = '/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R',
                           label.name = NULL,
                           label.size = 4,
                           color = NULL,
                           cell.order = NULL,
                           pt.size = 0.1,
                           legend.position = 'bottom',
                           legend.text.size = 10,
                           legend.point.size = 4,
                           legend.nrow = 3) {
  if (!name %in% colnames(ArchRProj@cellColData)) {
    stop(paste0(name, ' is not in cellColData.'))
  }
  df <- getEmbedding(ArchRProj, embedding = embedding, returnDF = TRUE)
  df$Cluster <- as.vector(ArchRProj@cellColData[,name])
  colnames(df) <- c("UMAP_1",'UMAP_2','Cluster')
  if (is.null(color)) {
    color <- paletteDiscrete(values = df$Cluster)
  }
  if (!is.null(cell.order)) {
    df$Cluster <- factor(df$Cluster, levels = cell.order)
    names(color) <- cell.order
  }else{
    df$Cluster <- factor(df$Cluster, levels = unique(df$Cluster))
  }
  p <- ggplot(data = df, aes(UMAP_1, UMAP_2)) + 
    geom_point(aes(color = Cluster),
               size = pt.size) + theme_bw() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(size = legend.text.size), 
          legend.position = legend.position,
          legend.title = element_blank()) + 
    scale_color_manual(values = color) +
    guides(color=guide_legend(nrow=legend.nrow,byrow=TRUE,
                              override.aes = list(size=legend.point.size)))
  if (AI.friendly) {
    source(AI.script)
    p <- ggAIplot(p)
  }
  if (!is.null(label.name)) {
    if (!label.name %in% colnames(ArchRProj@cellColData)) {
      stop(paste0(label.name, ' is not in cellColData.'))
    }
    df <- data.frame(label_text = as.vector(ArchRProj@cellColData[,label.name]), 
                     stringsAsFactors = F)
    rownames(df) <- rownames(ArchRProj@cellColData)
    df <- df[rownames(p$data),,drop = F]
    if (is.null(levels(df$label_text))) {
      df$label_text <- factor(df$label_text, levels = as.character(unique(df$label_text)))
    }
    p$data$label_text <- df$label_text
    p <- Seurat::LabelClusters(p, id = 'label_text', size = label.size, color = 'black')
    
  }
  p
}
