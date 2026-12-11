#' Modified FeaturePlot, to reduce legend size, and add more colors.
#'
#' @param object A Seurat object.
#' @param features Character vector. Features/genes to plot.
#' @param color Character vector. Custom color palette. Default is NULL (uses YlOrRd with grey).
#' @param pt.size Numeric. Point size. Default is 1.
#' @param legend.position Numeric vector of length 2. Position of legend by x/y coordinates. Default is c(1, 0.2).
#' @param legend.key.size Numeric. Legend key size. Default is 0.3.
#' @param legend.text.size Numeric. Legend text size. Default is 6.
#' @param ncols Integer. Number of columns for wrapping plots. Default is NULL.
#' @param split.by Character. Variable to split the plot by. Default is NULL.
#' @param plot.margin Numeric vector of length 4. Plot margins. Default is c(0, 1, 0, 0).
#' @param AI.friendly Logical. If TRUE, apply AI-friendly formatting. Default is FALSE.
#' @param dpi Numeric. DPI for AI-friendly output. Default is 300.
#' @param AI.script Character. Path to AI plotting script. Default is internal path.
#' @param ... Further arguments passed on to \code{Seurat::FeaturePlot}, e.g.
#'   \code{slot = 'scale.data'}, \code{order = TRUE}, \code{min.cutoff},
#'   \code{max.cutoff}, \code{cols}, \code{reduction}, \code{assay}. These are
#'   forwarded for every feature, with or without \code{split.by}.
#'   \code{combine = FALSE} is accepted: the panel belonging to the feature being
#'   drawn is kept, so a single combined plot is still returned.
#'
#' @details \code{slot = 'scale.data'} only holds the features that were scaled,
#'   i.e. the variable features unless \code{ScaleData()} was called with
#'   \code{features = }. If any requested gene is missing from that layer, all the
#'   requested genes are re-scaled with \code{Seurat::ScaleData()} defaults on a
#'   local copy of \code{object}, so the call still works and the supplied object
#'   is never modified. A message is emitted when this happens -- if your
#'   \code{scale.data} was built with non-default options (for example
#'   \code{vars.to.regress}), run \code{ScaleData()} yourself for those genes so
#'   the values stay comparable with the rest of the layer.
#' @return A ggplot object or patchwork of ggplot objects.
#' @examples
#' FeaturePlot2(object = pbmc, features = c('CD3D','CD79A','CD14','FCGR3A'))
#' FeaturePlot2(object = pbmc, features = c('CD3D','CD79A','CD14','FCGR3A'),
#' legend.position = c(0.9,0.2))
#' FeaturePlot2(object = pbmc, features = 'CD3D', slot = 'scale.data')
#' @export
FeaturePlot2 <- function (object, features, color = NULL, pt.size = 1, 
          legend.position = c(1,0.2),
          legend.key.size = 0.3, legend.text.size = 6,
          ncols = NULL, split.by = NULL,
          plot.margin = c(0, 1, 0, 0), AI.friendly = F, dpi = 300,
          AI.script = "/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R", 
          ...) {
  if (is.null(color)) {
    color <- RColorBrewer::brewer.pal(n = 9, name = "YlOrRd")
    color <- (grDevices::colorRampPalette(c("grey", color)))(5)
  }
  feature_theme <- theme(legend.text = element_text(size = legend.text.size), 
                         legend.key.size = unit(legend.key.size, "cm"), 
                         legend.position = legend.position, 
                         axis.line = element_blank(), axis.text = element_blank(), 
                         axis.ticks = element_blank(), plot.margin = unit(plot.margin, 
                                                                          "cm"))
  #if (AI.friendly | dim(object)[2] > 100000) pt.size = 1

  # Seurat v5 keeps 'scale.data' only for the features that were actually scaled
  # (the variable features by default). Asking for any other gene therefore dies
  # deep inside FetchData() with "None of the requested variables found" plus a
  # "Removing <n> cells missing data" note. Scale the requested genes on a local
  # copy so the call still works; the object supplied by the caller is untouched.
  dots <- list(...)
  layer.req <- dots[["slot"]]
  if (is.null(layer.req)) layer.req <- dots[["layer"]]
  if (!is.null(layer.req) && tolower(as.character(layer.req)[1]) == "scale.data") {
    assay.req <- dots[["assay"]]
    if (is.null(assay.req)) assay.req <- DefaultAssay(object = object)
    genes <- intersect(as.character(features), rownames(object))
    scaled <- tryCatch(rownames(GetAssayData(object, assay = assay.req, layer = "scale.data")),
                       error = function(e) tryCatch(
                         rownames(GetAssayData(object, assay = assay.req, slot = "scale.data")),
                         error = function(e2) character(0)))
    not.scaled <- setdiff(genes, scaled)
    if (length(not.scaled)) {
      message("FeaturePlot2: not in the 'scale.data' layer: ",
              paste(not.scaled, collapse = ", "),
              ". Scaling the requested genes with Seurat::ScaleData() defaults on a ",
              "local copy of the object (the supplied object is not modified).")
      # ScaleData() replaces the whole layer, so re-scale every requested gene
      # rather than only the missing ones -- otherwise a gene that was already
      # in scale.data would be dropped from it.
      object <- ScaleData(object = object, features = genes,
                          assay = assay.req, verbose = FALSE)
    }
  }
  if (!is.null(split.by)) {
    p <- FeaturePlot(object = object, features = features, pt.size = pt.size, 
                     split.by = split.by, ...)
    if (is.list(p) && !inherits(p, c("gg", "patchwork"))) p <- p[[1]]
    p <- p & feature_theme & xlab("") & ylab("")
    p <- suppressMessages(p & scale_color_gradientn(colors = color))
    
  }else{
    plist <- lapply(features, function(x) {
      p <- FeaturePlot(object = object, features = x, pt.size = pt.size, ...)
      # FeaturePlot(combine = FALSE) hands back a list of panels; keep this
      # feature's panel so the scale/theme below can still be added to it.
      if (is.list(p) && !inherits(p, c("gg", "patchwork"))) p <- p[[1]]
      p <- suppressMessages(p + scale_color_gradientn(colors = color))
      p <- p + feature_theme + xlab("") + ylab("") + ggtitle(x)
      if (AI.friendly) {
        source(AI.script)
        p <- ggAIplot(p, dpi = dpi)
      }
      p
    })
    p <- patchwork::wrap_plots(plist,ncol = ncols)
  }
  return(p)
}

#' Scater plot of gene expression.
#'
#' @param xy Cell coordinates from dimensional reduction (e.g., UMAP or tSNE).
#' @param exprmat A normalized expression data.frame (cell x gene).
#' @param ncol Integer. Number of columns for facet wrap. Default is NULL.
#' @param legend.title Character. Legend title. Use "auto" for default. Default is "auto".
#' @param pt.size Numeric. Point size. Default is 0.1.
#' @param color.use Character vector of length 3. Colors for low/mid/high expression. Default is c("grey", "yellow", "red").
#' @param order.expression Character. Order of points: "ascending", "descending", or NULL. Default is "ascending".
#' @param AI.friendly Logical. If TRUE, apply AI-friendly formatting. Default is FALSE.
#' @param AI.script Character. Path to AI plotting script. Default is internal path.
#' @return A ggplot object.
#' @examples
#' data('pbmc')
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' exp <- log2(as.data.frame(t(as.matrix(pbmc@@assays$RNA@@data[marker_to_plot,])))+1)
#' xy <- pbmc@@reductions$umap@@cell.embeddings
#' fplot1(xy,exp)
#' @export
fplot1 <- function (xy, exprmat, ncol = NULL, legend.title = "auto", pt.size = 0.1, 
          color.use = c("grey", "yellow", "red"), order.expression = "ascending", 
          AI.friendly = F, 
          AI.script = "/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R") 
{
  xymat <- cbind(xy, exprmat)
  xynames <- colnames(xy)
  plot.data <- melt(xymat, id.vars = xynames, measure.vars = colnames(exprmat))
  colnames(plot.data) <- c(xynames, "markers", "Expression")
  print("Plot genes: ")
  print(colnames(exprmat))
  if (is.null(order.expression)) {
    plot.data <- plot.data
  }
  else if (order.expression == "ascending") {
    plot.data <- arrange(plot.data, Expression, markers)
  }
  else if (order.expression == "descending") {
    plot.data <- arrange(plot.data, markers, desc(Expression))
  }
  colnames(plot.data)[1:2] <- c("x", "y")
  p <- ggplot(plot.data, aes(x = x, y = y, color = Expression)) + 
    geom_point(size = pt.size)
  if (legend.title != "auto") {
    p <- p + scale_colour_gradientn(colours = color.use, 
                                    name = legend.title)
  }
  else {
    p <- p + scale_colour_gradientn(colours = color.use)
  }
  p <- p + facet_wrap(~markers, ncol = ncol)
  p <- p + theme_void()
  if (AI.friendly) {
    source(AI.script)
    p <- ggAIplot.grid(p, facet.by = "markers")
  }
  return(p)
}


#' Scater plot of gene expression with cluster labels.
#'
#' @param xy Cell coordinates from dimensional reduction.
#' @param exprmat A normalized expression data.frame (cell x gene).
#' @param label.cluster A vector of cluster labels for each cell.
#' @param ncol Integer. Number of columns for facet wrap. Default is NULL.
#' @param legend.title Character. Legend title. Default is "auto".
#' @param reduction Character. Reduction method name. Default is "tsne".
#' @param label.size Numeric. Size of cluster label text. Default is 4.
#' @param fontface Character. Font face for labels. Default is "plain".
#' @param pt.size Numeric. Point size. Default is 0.1.
#' @param AI.friendly Logical. If TRUE, apply AI-friendly formatting. Default is FALSE.
#' @param AI.script Character. Path to AI plotting script.
#' @param color.use Character vector of length 3. Expression color gradient. Default is c("grey", "yellow", "red").
#' @param order.expression Character. Point ordering: "ascending", "descending", or NULL. Default is "ascending".
#' @return A ggplot object.
#' @examples
#' data('pbmc')
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' exp <- log2(as.data.frame(t(as.matrix(pbmc@@assays$RNA@@data[marker_to_plot,])))+1)
#' xy <- pbmc@@reductions$umap@@cell.embeddings
#' label.cluster <- pbmc$Annotation
#' fplot_label(xy,exp,label.cluster)
#' @export
fplot_label <- function (xy, exprmat, label.cluster, ncol = NULL, legend.title = "auto", 
          reduction = "tsne", label.size = 4, fontface = "plain", pt.size = 0.1, 
          AI.friendly = F, 
          AI.script = "/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R", 
          color.use = c("grey", "yellow", "red"), order.expression = "ascending") 
{
  xymat <- cbind(xy, exprmat)
  xynames <- colnames(xy)
  plot.data <- melt(xymat, id.vars = xynames, measure.vars = colnames(exprmat))
  colnames(plot.data) <- c(xynames, "markers", "Expression")
  print("Plot genes: ")
  print(colnames(exprmat))
  if (is.null(order.expression)) {
    plot.data <- plot.data
  }
  else if (order.expression == "ascending") {
    plot.data <- arrange(plot.data, Expression, markers)
  }
  else if (order.expression == "descending") {
    plot.data <- arrange(plot.data, markers, desc(Expression))
  }
  plot.data$cluster_n <- rep(label.cluster, length(unique(plot.data$markers)))
  groups <- unique(label.cluster)
  id <- "cluster_n"
  xynames <- c("x", "y")
  colnames(plot.data)[1:2] <- xynames
  labels.loc <- lapply(X = groups, FUN = function(group) {
    data.use <- plot.data[plot.data[, id] == group, , drop = FALSE]
    data.medians <- as.data.frame(x = t(x = apply(X = data.use[, xynames, drop = FALSE], 
                                                  MARGIN = 2, FUN = median, 
                                                  na.rm = TRUE)))
    data.medians[, id] <- group
    return(data.medians)
  })
  labels.loc <- do.call(rbind, labels.loc)
  p <- ggplot(data = plot.data, aes(x = x, y = y, colour = Expression)) + 
    geom_point(size = pt.size)
  if (legend.title != "auto") {
    p <- p + scale_colour_gradientn(colours = color.use, 
                                    name = legend.title)
  }
  else {
    p <- p + scale_colour_gradientn(colours = color.use)
  }
  p <- p + facet_wrap(~markers, ncol = ncol)
  p <- p + theme_void()
  if (AI.friendly) {
    source(AI.script)
    p <- ggAIplot.grid(p, facet.by = "markers")
  }
  p <- p + geom_text(data = labels.loc, aes(x = x, y = y, label = cluster_n), 
                     size = label.size, fontface = fontface, inherit.aes = FALSE)
  return(p)
}
#' Scater plot of gene expression from a Seurat object.
#'
#' @param object A Seurat object.
#' @param features Character vector. Genes to plot.
#' @param reduction Character. Dimensional reduction method. Default is "umap".
#' @param ncol Integer. Number of columns for facet wrap. Default is NULL.
#' @param assay Character. Assay to use. Default is "RNA".
#' @param label.cluster Character or vector. If character, column name in meta.data for cluster labels. If vector, cluster labels for each cell. Default is NULL.
#' @param label.size Numeric. Label text size. Default is 4.
#' @param fontface Character. Font face for labels. Default is "plain".
#' @param AI.friendly Logical. If TRUE, apply AI-friendly formatting. Default is FALSE.
#' @param AI.script Character. Path to AI script.
#' @param legend.title Character. Legend title. Default is "auto".
#' @param pt.size Numeric. Point size. Default is 0.1.
#' @param color.use Character vector. Expression color gradient. Default is c("grey", "yellow", "red").
#' @param order.expression Character. Point ordering. Default is NULL.
#' @return A ggplot object.
#' @examples
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' fplot2(pbmc,marker_to_plot)
#' @export
fplot2 <- function (object, features, reduction = "umap", ncol = NULL,
          assay = "RNA", label.cluster = NULL, label.size = 4, fontface = "plain",
          AI.friendly = F,
          AI.script = "/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R",
          legend.title = "auto", pt.size = 0.1, color.use = c("grey", "yellow", "red"),
          order.expression = NULL) 
{
  pos <- features %in% rownames(object)
  if (sum(!pos) > 0) {
    message(paste0("Warnning: ", paste(features[!pos], collapse = ","), 
                   " not in data."))
  }
  features <- features[pos]
  xy <- object@reductions[[reduction]]@cell.embeddings
  DefaultAssay(object = object) <- assay
  if (nrow(object@assays[[assay]]@data) == 0) {
    stop("Error in array selection.")
  }
  exp <- as.data.frame(t(as.matrix(object@assays[[assay]]@data[features, 
                                                               , drop = F])))
  if (!is.null(label.cluster)) {
    if (length(label.cluster) == 1) {
      if (!label.cluster %in% colnames(object@meta.data)) {
        stop("label.cluster is not a vector, nor is colnames in meta.data.")
      }
      label.cluster <- object@meta.data[, label.cluster]
    }
    p <- fplot_label(xy, exp, ncol = ncol, color.use = color.use, 
                     reduction = reduction, label.cluster = label.cluster, 
                     label.size = label.size, fontface = fontface, pt.size = pt.size, 
                     AI.friendly = AI.friendly, AI.script = AI.script, 
                     legend.title = legend.title, order.expression = order.expression)
  }
  else {
    p <- fplot1(xy, exp, ncol = ncol, color.use = color.use, 
                pt.size = pt.size, order.expression = order.expression, 
                legend.title = legend.title, AI.friendly = AI.friendly, 
                AI.script = AI.script)
  }
  return(p)
}

#' Scater plot of gene expression from a Seurat object with custom theme.
#'
#' One gene one bar.
#'
#' @param object A Seurat object.
#' @param features Character vector. Genes to plot.
#' @param assay Character. Assay to use. Default is "RNA".
#' @param color Character vector. Color palette for expression. Default is NULL (YlOrRd with grey).
#' @param pt.size Numeric. Point size. Default is 0.1.
#' @param label.cluster Character or vector. Cluster labels. Default is NULL.
#' @param label.size Numeric. Label size. Default is 3.
#' @param order.expression Logical. If TRUE, order points by expression. Default is FALSE.
#' @param reduction Character. Dimensional reduction method. Default is "umap".
#' @param legend.title Character. Legend title. Default is "".
#' @param legend.position Numeric vector. Legend position. Default is c(1, 0.2).
#' @param legend.key.size Numeric. Legend key size. Default is 0.3.
#' @param legend.text.size Numeric. Legend text size. Default is 6.
#' @param strip.text.size Numeric. Facet strip text size. Default is 13.
#' @param plot.margin Numeric vector. Plot margins. Default is c(0, 1, 0, 0).
#' @param ncol Integer. Number of columns for wrapping. Default is NULL.
#' @param AI.friendly Logical. If TRUE, apply AI formatting. Default is FALSE.
#' @param AI.script Character. Path to AI script.
#' @return A ggplot object (patchwork of individual plots).
#' @examples
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' fplot3(pbmc,marker_to_plot)
#' @export
fplot3 <- function (object, features, assay = "RNA", color = NULL, pt.size = 0.1, 
                    label.cluster = NULL, label.size = 3, order.expression = F, 
                    reduction = "umap", legend.title = "", legend.position = c(1,0.2),
                    legend.key.size = 0.3, legend.text.size = 6, strip.text.size = 13, 
                    plot.margin = c(0, 1, 0, 0), ncol = NULL, AI.friendly = F, 
                    AI.script = "/BGFS1/projectdata/jasper/project/ovarian_cancer/shell/functions/ggAIplot.R") 
{
  if (is.null(color)) {
    color <- RColorBrewer::brewer.pal(n = 9, name = "YlOrRd")
    color <- (grDevices::colorRampPalette(c("grey", color)))(5)
  }
  feature_theme <- theme(legend.text = element_text(size = legend.text.size), 
                         legend.key.size = unit(legend.key.size, "cm"), legend.position = legend.position, 
                         axis.line = element_blank(), axis.text = element_blank(), 
                         axis.ticks = element_blank(), strip.text = element_text(size = strip.text.size), 
                         plot.margin = unit(plot.margin, "cm"))
  plist <- lapply(features, function(x) {
    p <- fplot2(object = object, features = x, assay = assay, 
                pt.size = pt.size, label.cluster = label.cluster, 
                label.size = label.size, color.use = color, order.expression = order.expression, 
                reduction = reduction, legend.title = legend.title, 
                ncol = ncol, AI.friendly = AI.friendly, AI.script = AI.script)
    p <- p + feature_theme + xlab("") + ylab("")
    p
  })
  patchwork::wrap_plots(plist, ncol = ncol)
}
