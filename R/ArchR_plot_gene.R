#' Scatter plot of ArchR processed data (gene scores)
#'
#' Generate a scatter (UMAP) plot showing gene score matrix values for specified
#' marker genes from an ArchR project.
#'
#' @param object An \code{ArchRProject} object.
#' @param markerGenes Character vector of gene names to plot.
#' @param pt.size Point size in the embedding plot. Default is 1.
#' @param AI.friendly Logical; if TRUE, source the AI script and apply
#'   \code{ggAIplot} to each plot for AI-compatible rasterization.
#'   Default is FALSE.
#' @param AI.script Path to the R script containing the \code{ggAIplot}
#'   function. Only used when \code{AI.friendly = TRUE}.
#' @param ncol Number of columns for the combined grid of plots. Default is
#'   \code{ceiling(sqrt(length(markerGenes)))}.
#' @param plot.margin Margin around each individual plot, specified via
#'   \code{\link[ggplot2]{unit}}. Default is 0 cm on all sides.
#' @param size.title Font size for plot titles. Default is 10.
#'
#' @return A combined plot (via \code{\link[cowplot]{plot_grid}}) of all
#'   marker gene embeddings. If only one gene is requested, returns a single
#'   ggplot object.
#'
#' @importFrom ArchR plotEmbedding getImputeWeights theme_ArchR
#' @importFrom cowplot plot_grid
#' @importFrom ggplot2 theme element_blank element_text xlab ylab guides unit
#'
#' @export
plotgene_ArchR <- function(object, markerGenes, 
                           pt.size = 1,
                           AI.friendly = F,
                           AI.script = '/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R',
                           ncol = ceiling(length(markerGenes)^0.5),
                           plot.margin = unit(c(0, 0, 0, 0), "cm"),
                           size.title = 10){
  p <- plotEmbedding(
    ArchRProj = object,
    colorBy = "GeneScoreMatrix",
    name = markerGenes,
    embedding = "UMAP",
    size = pt.size, 
    imputeWeights = getImputeWeights(object)
  )
  if (ncol == 1) {
    return(p)
  }
  #Rearrange for grid plotting
  p2 <- lapply(names(p), function(x){
    plot <- p[[x]]  +
      theme_ArchR(baseSize = 6.5) +
      theme(
        plot.margin = plot.margin,
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        plot.title = element_text(hjust = 0.5, size = size.title)
      ) + xlab('') + ylab('') + ggtitle(x) + guides(color = 'none', fill = 'none')
    if (AI.friendly) {
      source(AI.script)
      plot <- ggAIplot(plot)
    }
    plot
  })

  do.call(cowplot::plot_grid, c(list(ncol = ncol),p2))
}

#' Violin plot of ArchR processed data (gene scores)
#'
#' Generate violin plots showing gene score matrix values across groups from
#' an ArchR project.
#'
#' @param object An \code{ArchRProject} object.
#' @param features Character vector of feature/gene names to plot.
#' @param GroupBy Name of the column in \code{cellColData} to use for grouping
#'   cells. Default is 'Clusters'.
#' @param colorBy Name of the matrix to color by (e.g. 'GeneScoreMatrix').
#'   Default is 'GeneScoreMatrix'.
#' @param ncol Number of columns for the combined grid of violin plots.
#'   Default is 1.
#' @param addBoxPlot Logical; if TRUE, add box plots on top of the violin
#'   plots. Default is TRUE.
#' @param plot.data Logical; if TRUE, display the arranged plots using
#'   \code{\link[gridExtra]{grid.arrange}}. Default is TRUE.
#' @param return.data Logical; if TRUE, return the list of plots instead of
#'   displaying them. Default is FALSE.
#' @param ... Additional arguments passed to \code{\link[ArchR]{plotGroups}}.
#'
#' @return If \code{return.data = TRUE}, a named list of ggplot objects;
#'   otherwise displays the plots and returns nothing (invisibly).
#'
#' @importFrom ArchR plotGroups
#' @importFrom gridExtra grid.arrange
#' @importFrom ggplot2 theme element_blank element_text unit
#'
#' @export
vioplot_ArchR <- function(object, features, GroupBy = 'Clusters', 
                          colorBy = "GeneScoreMatrix",
                          ncol = 1,
                          addBoxPlot = T,plot.data = T, return.data = F, ...){ 
  margin = theme(plot.margin = unit(c(0.2,0.2,0.2,0.2), "cm"))
  plist <- lapply(features, function(gene) {
    p <- plotGroups(
      ArchRProj = object, 
      groupBy = GroupBy, 
      colorBy = colorBy, 
      name = gene,
      plotAs = "violin",
      alpha = 0.4,
      addBoxPlot = addBoxPlot,
      ...
    )
    p + margin
  })
  names(plist) <- features
  plist2 <- lapply(features[1:length(features)-1], function(gene) {
    plist[[gene]] + theme(axis.text.x = element_blank(), 
                          axis.title.x = element_blank(), 
                          axis.ticks.x = element_blank())
  })
  names(plist2) <- features[-length(features)]
  plist2[[features[length(features)]]] <- plist[[features[length(features)]]]
  if (plot.data) {
    do.call(gridExtra::grid.arrange, c(plist2, ncol = ncol))
  }
  if (return.data) {
    return(plist2)
  }
}
