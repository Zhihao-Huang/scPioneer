#' Split DimPlot with combined all-sample panel (Seurat-based)
#'
#' Create a split DimPlot from Seurat, with an additional combined panel
#' showing all samples together. The extra panel can be inserted at a
#' specified position.
#'
#' @param object A Seurat object.
#' @param split.by Name of the metadata column defining the split groups.
#' @param group.by Name of the metadata column to group cells by. If NULL,
#'   uses the active identities.
#' @param reduction.name Name of the dimensional reduction to use. Default is
#'   'umap'.
#' @param add.plot Character vector specifying which splits to add to the
#'   combined panel. Default is 'ADD_ALL_PLOT', which adds all splits.
#' @param add.plot.title Title for the combined panel. Default is
#'   'All samples'.
#' @param add.location Position (integer) where the combined panel is inserted
#'   among the facets. Default is 1.
#' @param cols Optional vector of colors for the clusters.
#' @param ... Additional arguments passed to \code{\link[Seurat]{DimPlot}}.
#'
#' @return A patchwork / combined plot object with individual split panels
#'   plus a combined "all samples" panel.
#'
#' @importFrom Seurat DimPlot
#'
#' @export
DimPlot_split <- function(object, split.by = NULL, group.by = NULL, 
                          reduction.name = 'umap',
                          add.plot = c('ADD_ALL_PLOT'),
                          add.plot.title = 'All samples', add.location = 1, cols = NULL,...) {
  p2 <- DimPlot(object, split.by = split.by, group.by = group.by,
                reduction = reduction.name, cols = cols, ...)
  data <- p2[[1]]$data
  if (is.null(levels(data[, split.by]))) {
    orders <- unique(data[, split.by])
  }else{
    orders <- levels(data[, split.by])
  }
  if ('ADD_ALL_PLOT' == add.plot) {
    data[,split.by] <- add.plot.title
    p2[[1]]$data <- rbind(data,p2$data)
    level = append(orders, add.plot.title, after = add.location - 1)
    p2[[1]]$data[,split.by] <- factor(p2[[1]]$data[,split.by],levels = level)
  }
  else{
    # select parts of samples
    data[data[, split.by] %in% add.plot, split.by] <- add.plot.title
    p2[[1]]$data <- rbind(data, p2$data)
    level = append(orders, add.plot.title, after = add.location - 1)
    p2[[1]]$data[,split.by] <- factor(p2[[1]]$data[,split.by],levels = level)
  }
  return(p2)
}
#' Split DimPlot with combined panel (custom ggplot version)
#'
#' Create a split DimPlot using \code{\link[ggpubr]{ggscatter}}, where each
#' facet shows cells from one split group with other groups dimmed as
#' 'Others'. Optionally adds a combined "all samples" panel.
#'
#' @param object A Seurat object.
#' @param split.by Name of the metadata column defining the split groups.
#' @param group.by Name of the metadata column to group cells by. If NULL,
#'   uses the active identities.
#' @param reduction.name Name of the dimensional reduction to use. Default is
#'   'umap'.
#' @param x Name of the column for x-axis coordinates. Default is 'umap_1'.
#' @param y Name of the column for y-axis coordinates. Default is 'umap_2'.
#' @param add.plot Character vector specifying which splits to include in the
#'   combined panel. Default is 'ADD_ALL_PLOT'.
#' @param pt.size Point size. Default is 0.1.
#' @param add.plot.title Title for the combined panel. Default is
#'   'All samples'.
#' @param add.label Logical; if TRUE, add cluster labels to each facet.
#'   Default is FALSE.
#' @param label.size Font size for cluster labels. Default is 3.
#' @param add.location Position (integer) where the combined panel is inserted.
#'   Default is 1.
#' @param color.use Optional named vector of colors for groups. Default is
#'   generated via \code{scPalette2}.
#' @param panel.spacing Spacing between facet panels in lines. Default is 0.5.
#' @param strip.text.switch Placement of facet strip text. If NULL, uses
#'   ggplot defaults.
#' @param strip.text.size Font size for facet strip text. Default is 12.
#' @param strip.text.angle Angle for facet strip text. Default is NULL.
#' @param strip.text.hjust Horizontal justification for strip text. Default is
#'   NULL.
#' @param strip.text.vjust Vertical justification for strip text. Default is
#'   NULL.
#' @param remove.axis.x Logical; if TRUE, remove x-axis elements. Default is
#'   FALSE.
#' @param remove.axis.y Logical; if TRUE, remove y-axis elements. Default is
#'   FALSE.
#' @param legend.position Position of the legend. Default is 'right'.
#' @param order.cell Logical; if TRUE, order cells so non-'Others' groups are
#'   plotted on top. Default is TRUE.
#' @param random.cell Logical; if TRUE, randomize cell order within each group.
#'   Default is FALSE.
#' @param ... Additional arguments passed to
#'   \code{\link[ggpubr]{ggscatter}}.
#'
#' @return A ggplot object with faceted panels for each split group, and
#'   optionally a combined panel.
#'
#' @importFrom Seurat DimPlot
#' @importFrom ggpubr ggscatter
#' @importFrom ggplot2 theme element_text element_blank unit guides
#'   guide_legend scale_color_manual
#' @importFrom ggrepel geom_text_repel
#' @importFrom dplyr group_by summarise
#' @importFrom rlang .data
#'
#' @export
DimPlot_split2 <- function(object, split.by = NULL, group.by = NULL, 
                           reduction.name = 'umap',
                           x = 'umap_1', y = 'umap_2',
                           
                           add.plot = c('ADD_ALL_PLOT'), pt.size = 0.1,
                           add.plot.title = 'All samples', 
                           add.label = F, label.size = 3,
                           add.location = 1, color.use = NULL,
                           panel.spacing = 0.5, strip.text.switch = NULL,
                           strip.text.size = 12, strip.text.angle = NULL, 
                           strip.text.hjust = NULL, strip.text.vjust = NULL,
                           remove.axis.x = F, remove.axis.y = F,
                           legend.position = 'right', order.cell = T,
                           random.cell = F,
                           ...) {
  p2 <- DimPlot(object, split.by = split.by, group.by = group.by, reduction = reduction.name)
  data <- p2[[1]]$data
  if (is.null(levels(data[, split.by]))) {
    orders <- unique(data[, split.by])
  }else{
    orders <- levels(data[, split.by])
  }
  datalist <- list()
  for (i in unique(data[, split.by])) {
    plotdata <- data
    pos <- plotdata[, split.by] == i
    plotdata[, group.by] <- as.vector(plotdata[, group.by])
    plotdata[!pos, group.by] <- 'Others'
    plotdata$group <- i
    datalist[[i]] <- plotdata
  }
  if (add.plot == 'ADD_ALL_PLOT') {
    plotdata <- data
    plotdata$group <- add.plot.title
    datalist[[add.plot.title]] <- plotdata
    orders = append(orders, add.plot.title, after = add.location - 1)
  }
  plotdata <- do.call(rbind, datalist)
  print(unique(plotdata[,group.by]))
  if(is.null(levels(object@meta.data[,group.by]))) {
    level = unique(object@meta.data[,group.by])
  }else{
    level = levels(object@meta.data[,group.by])
  }
  if (is.null(color.use)) {
    color.use <- scPalette2(length(level))
    color.use <- c('lightgrey',color.use)
    names(color.use) <- unique(c('Others', level))
  }
  print(color.use)
  print(unique(plotdata[, group.by]))
  
  plotdata[, group.by] <- factor(plotdata[, group.by], 
                                 levels = c(level, 'Others'))
  if (order.cell) {
    plotdata <- plotdata[order(plotdata[, group.by], decreasing = T),]
  }
  if (random.cell) {
    set.seed(123)
    plotdata$idx <- paste0('idx_',sample(1:nrow(plotdata)))
    plotdata$idx[plotdata[, group.by] == 'Others'] <- 'Others'
    plotdata$idx <- factor( plotdata$idx, 
                            levels = sort(unique(plotdata$idx)))
    plotdata <- plotdata[order(plotdata$idx, decreasing = T),]
    
  }
  plotdata$cluster <- plotdata[,3]
  
  
  p <- ggpubr::ggscatter(data = plotdata, x = x, y = y,
                         color = 'cluster', size = pt.size,
                         facet.by = 'group',...) 
  p <- p + scale_color_manual(values = color.use) 
  if (add.label) {
    library(dplyr)
    library(ggrepel)
    library(rlang)
    
    # 1. 计算每个 group 每个 cluster 的中心位置
    centers <- plotdata %>%
      group_by(group, cluster) %>%
      summarize(
        cx = median(.data[[x]]),
        cy = median(.data[[y]]),
        .groups = "drop"
      )
    centers <- centers[centers$cluster != 'Others',]
    p <- p + 
      geom_text_repel(
        data = centers,
        aes(x = cx, y = cy, label = cluster),
        inherit.aes = FALSE,   # 不继承 ggscatter 的映射，单独指定
        size = label.size,
        color = "black"
      )
  }
  #  加上 cluster 标签（每个 facet 内各自显示）
  
  if (remove.axis.x) {
    p <- p + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), 
                   axis.ticks.x = element_blank())
  }
  if (remove.axis.y) {
    p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), 
                   axis.ticks.y = element_blank())
  }
  p <- p 
  p <- p + theme(strip.text = element_text(size = strip.text.size, 
                                           angle = strip.text.angle, 
                                           hjust = strip.text.hjust,
                                           vjust = strip.text.vjust), 
                 legend.position = legend.position,
                 strip.background = element_blank(), 
                 strip.placement = "outside", panel.spacing = unit(panel.spacing, 
                                                                   "lines"))
  p <- p + guides(color = guide_legend(override.aes = list(size = 2)))
  return(p)
}

