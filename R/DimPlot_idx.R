gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}


#' DimPlot with index prefix
#'
#' Generate a Seurat DimPlot with numeric index prefixes added to cluster
#' labels. Supports outlier reordering, AI-friendly rasterization, shortened
#' axes, legends with embedded index numbers, and various label customization
#' options.
#'
#' @param object A Seurat object.
#' @param group.by Name of metadata column to group cells by. If NULL, uses
#'   the active identities.
#' @param reduction Name of the dimensional reduction to use. Default is 'umap'.
#' @param label.idx Logical; if TRUE, overlay numeric index labels on the
#'   plot. Default is TRUE.
#' @param label.idx.size Font size for the index labels. Default is 5.
#' @param label.size.scale Scaling factor applied to the foreground index
#'   labels. Default is 1.
#' @param label.idx.color Color of the foreground index labels. Default is
#'   'black'.
#' @param label.idx.color.back Background (halo) color for index labels.
#'   Default is 'white'.
#' @param label.idx.fontface Font face for index labels (e.g. 'bold', 'plain').
#'   Default is 'bold'.
#' @param repel Logical; if TRUE, use \code{\link[Seurat]{LabelClusters}} with
#'   repelling to avoid label overlap. Default is FALSE.
#' @param idx.sep Separator string placed between the index number and the
#'   cluster name (e.g. '1 - clusterA'). Default is ' - '.
#' @param idx.in.key Logical; if TRUE, display a custom legend with the index
#'   number overlaid on each color key. Default is FALSE.
#' @param prefix.index Optional numeric vector of index prefixes, one per
#'   cluster. If NULL (default), uses \code{1:numcl}.
#' @param cover.outlier Logical; if TRUE, reorder points so that outliers
#'   (cells of non-dominant annotation in each Seurat cluster) are drawn
#'   on top. Default is FALSE.
#' @param alter.group.for.outlier Name of the metadata column used as the
#'   grouping variable for outlier detection. Default is 'seurat_clusters'.
#' @param rev.outlier.order Logical; if TRUE, reverse the outlier point order.
#'   Default is FALSE.
#' @param legend.ncol Number of columns in the legend. Default is 2.
#' @param legend.byrow Logical; if TRUE, fill the legend by row. Default is
#'   FALSE.
#' @param legend.title Optional character string for the legend title.
#' @param legend.position Position of the legend ('right', 'left', 'top',
#'   'bottom'). Default is 'right'.
#' @param legend.key.size Size of legend key symbols. Default is 5.
#' @param legend.text.size Font size for legend text. Default is 8.
#' @param shorter.axis Logical; if TRUE, draw shortened axes with arrows
#'   instead of full axis lines. Default is FALSE.
#' @param axis.len Fraction of the axis range used for shortened axes.
#'   Default is 0.2.
#' @param axis.adj.x Horizontal adjustment offset for shortened axes. Default
#'   is 0.
#' @param axis.adj.y Vertical adjustment offset for shortened axes. Default
#'   is 0.
#' @param axis.title.size Font size for axis titles (used with shortened
#'   axes). Default is 12.
#' @param arrow.length Length of axis arrow segments. Specified via
#'   \code{\link[grid]{unit}}. Default is \code{unit(.3, 'cm')}.
#' @param arrow.type Type of arrow head ('open' or 'closed'). Default is
#'   'closed'.
#' @param arrow.size Size of arrow head. Default is 3.
#' @param AI.friendly Logical; if TRUE, apply \code{\link{ggAIplot}} for
#'   AI-compatible rasterization. Default is FALSE.
#' @param return.obj Logical; if TRUE, return the modified Seurat object
#'   (with metadata added) instead of the plot. Default is FALSE.
#' @param combine Logical; currently unused, reserved for future use.
#' @param cols Optional vector of colors for the clusters. If NULL, colors
#'   are generated automatically.
#' @param ... Additional arguments passed to \code{\link[Seurat]{DimPlot}}.
#'
#' @return Either a ggplot object of the DimPlot with index labels, or
#'   (if \code{return.obj = TRUE}) the modified Seurat object with index
#'   metadata appended.
#'
#' @importFrom Seurat DimPlot LabelClusters Idents
#' @importFrom dplyr left_join
#' @importFrom ggplot2 ggplot aes geom_point theme_bw scale_colour_manual
#'   guides guide_legend element_text annotate theme_void labs
#'   arrow unit
#' @importFrom cowplot get_plot_component ggdraw
#' @importFrom patchwork wrap_plots
#' @importFrom grid unit
#'
#' @export
DimPlot_idx <- function(object,
                        group.by = NULL,
                        reduction = 'umap',
                        label.idx = T,
                        label.idx.size = 5,
                        label.size.scale = 1,
                        label.idx.color = 'black',
                        label.idx.color.back = 'white',
                        label.idx.fontface = 'bold',
                        repel = F,
                        idx.sep = ' - ',
                        idx.in.key = F,
                        prefix.index = NULL,
                        cover.outlier = F, 
                        alter.group.for.outlier = 'seurat_clusters', 
                        rev.outlier.order = F,
                        legend.ncol = 2,
                        legend.byrow = F,
                        legend.title = NULL,
                        legend.position = 'right',
                        legend.key.size = 5,
                        legend.text.size = 8,
                        shorter.axis = F,
                        axis.len = 0.2,
                        axis.adj.x = 0,
                        axis.adj.y = 0,
                        axis.title.size = 12,
                        arrow.length = unit(.3, 'cm'),
                        arrow.type = "closed",
                        arrow.size = 3,
                        AI.friendly = F,
                        return.obj = F,
                        combine = F,
                        cols = NULL,
                        ...) {
  if (is.null(group.by)) {
    object$annotation <- Idents(object)
  }else{
    object$annotation <- object@meta.data[,group.by]
  }
  if (!is.factor(object$annotation)) {
    object$annotation <- factor(object$annotation, levels = unique(object$annotation))
  }
  # add index for annotation
  numcl <- length(levels(object$annotation))
  if (is.null(prefix.index)) {
    prefix.index <- 1:numcl
  }
  if (is.null(cols)) cols <- gg_color_hue(numcl)
  if (!is.null(names(cols))) {
    cols <- cols[names(cols) %in% levels(object$annotation)]
    names(cols) <- paste0(prefix.index,
                          idx.sep,
                          names(cols))
  }
  annodf <- data.frame('annotation' = levels(object$annotation),
                       'annotation.idx' = paste0(prefix.index,
                                          idx.sep,
                                          levels(object$annotation)),
                       'idx' = prefix.index,
                       stringsAsFactors = F)
  meta <- object@meta.data
  meta <- left_join(meta, annodf, by = 'annotation')
  meta$annotation.idx <- factor(meta$annotation.idx, levels = annodf$annotation.idx)
  rownames(meta) <- rownames(object@meta.data)
  object@meta.data <- meta
  
  # plot
  p <- DimPlot(object, group.by = 'annotation.idx', cols = cols, ...) + ggtitle('')
  if (cover.outlier) {
    point_order <- cover_outlier(object, 'annotation.idx', reduction = reduction,
                                 seurat_clusters = alter.group.for.outlier)
    if (rev.outlier.order) point_order <- rev(point_order)
    p$data <- p$data[rev(point_order),]
  }
  if (AI.friendly) p <- ggAIplot(p)
  
  meta_n <- object@meta.data[,c('idx'), drop = F]
  meta_n <- meta_n[rownames(p$data),]
  p$data$cluster_n <- meta_n
  #convert cluster_n as factor to avoid error:
  # Error in LabelClusters(p, id = "cluster_n", size = label.idx.size) : 
  #  Length of labels (9) must be equal to the number of clusters being labeled (4).
  p$data$cluster_n <- factor(p$data$cluster_n, 
                             levels = unique(prefix.index))
  if (label.idx) {
    p <- LabelClusters(p, id = 'cluster_n', size = label.idx.size, 
                       fontface = label.idx.fontface,
                       repel = repel, color = label.idx.color.back)
    p <- LabelClusters(p, id = 'cluster_n', size = label.idx.size * label.size.scale,
                       color = label.idx.color, repel = repel)
    
  }
  if (shorter.axis) {
    data <- p$data
    xmin <- min(data[,1]) + axis.adj.x
    ymin <- min(data[,2]) + axis.adj.y
    axis.x.len <- (max(data[,1]) - min(data[,1])) * axis.len + min(data[,1])
    axis.y.len <- (max(data[,2]) - min(data[,2])) * axis.len + min(data[,2])
    p <- p + annotate(geom="segment",x=xmin, y=ymin, xend=axis.x.len, yend=ymin, 
                          arrow = arrow(length = arrow.length, type = arrow.type))+
      annotate(geom="segment",x=xmin, y=ymin, xend=xmin, yend=axis.y.len,
                   arrow = arrow(length = arrow.length, type = arrow.type))+
      labs(x = colnames(data)[1], y =colnames(data)[2])+
      theme_void()+
      theme(axis.title.x = element_text(hjust = 0.05, vjust = 4, size = axis.title.size),
            axis.title.y = element_text(hjust = 0.05, vjust = -2, angle=90, size = axis.title.size)
      )
  }
  if (idx.in.key) {
    data <- p$data
    data$label <- data$cluster_n
    
    numcl <- length(unique(data$label))
    keylabeldf <- data.frame(label = 1:numcl)
    keylabeldf$colour <- cols[1:numcl]
    keylabeldf <<- keylabeldf
    data$annotation <- gsub(paste0('^.*',idx.sep),'',as.vector(data$annotation.idx))
    data$annotation <- factor(data$annotation, levels = gsub(paste0('^.*',idx.sep),'',levels(data$annotation.idx)))
    draw_key_cust <- function(data, params, size) {
      data_text <- data
      data_text[c("fill")] <- NULL
      ## NOTE: colours for labels should be unique
      data_text$label <- as.vector(keylabeldf[keylabeldf$colour == data_text$colour,'label'])
      data_text$colour <- "white"
      #data_text$colour <- NULL
      data_text$alpha <- 1
      data_text$size <- 8 / .pt
      grid::grobTree(
        draw_key_point(data, list()),
        draw_key_text(data_text, list())
      )
    }
    pl <- ggplot(data, aes(data[,1], data[,2], colour = annotation)) + 
      geom_point(key_glyph = draw_key_cust) + theme_bw() +
      scale_colour_manual(values = cols) + 
      theme(legend.text = element_text(size = legend.text.size)) +
      guides(colour=guide_legend(title = legend.title,
                                 ncol= legend.ncol, byrow=legend.byrow, position = 'right', 
                                 override.aes = list(size = legend.key.size )))
    legend <- cowplot::get_plot_component(pl, 'guide-box-right', return_all = TRUE)
    if (legend.position == 'bottom') {
      p <- patchwork::wrap_plots(p + NoLegend(), cowplot::ggdraw(legend), ncol = 1)
    }else if (legend.position == 'top') {
      p <- patchwork::wrap_plots(cowplot::ggdraw(legend),p + NoLegend(), ncol = 1)
    }else if  (legend.position == 'left') {
      p <- patchwork::wrap_plots(cowplot::ggdraw(legend),p + NoLegend(), ncol = 2)
    }else {
      p <- patchwork::wrap_plots(p + NoLegend(),cowplot::ggdraw(legend), ncol = 2)
    }
  }
  if (return.obj) {
    return(object)
  }else{
    return(p)
  }
}

