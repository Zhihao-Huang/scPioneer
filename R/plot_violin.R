#' Violin plot of gene expression.
#'
#' @param data A normalized expression matrix (gene x cell) as data.frame.
#' @param paths Character vector. Genes to plot.
#' @param ident Factor/vector. Cell annotation/identities for x-axis.
#' @param select.celltypes Character vector. Subset of cell types to display. Default is NULL.
#' @param facet.toward Character. Direction of faceting: "row" or "col". Default is "row".
#' @param do.log Logical. If TRUE, log2 transform the data. Default is FALSE.
#' @param strip.text.size Numeric. Facet strip text size. Default is 8.
#' @param strip.text.angle Numeric. Angle of facet strip text. Default is NULL.
#' @param strip.text.hjust Numeric. Horizontal justification of strip text. Default is NULL.
#' @param strip.text.vjust Numeric. Vertical justification of strip text. Default is NULL.
#' @param panel.spacing Numeric. Spacing between facet panels. Default is 0.5.
#' @param clip Character. Clipping of panel: "on" or "off". Default is "on".
#' @param color.use Character vector. Colors for groups. Default is NULL.
#' @param jitter Logical. If TRUE, add jitter points. Default is FALSE.
#' @param cell.order Character vector. Order of groups on x-axis. Default is NULL.
#' @param add.ave.point Logical. If TRUE, add average expression points. Default is TRUE.
#' @param ave.point.size Numeric. Size of average points. Default is 1.5.
#' @param add.line Logical. If TRUE, add lines connecting averages. Default is TRUE.
#' @param line.size Numeric. Line width. Default is 0.5.
#' @param add.box Logical. If TRUE, overlay boxplot. Default is FALSE.
#' @param strip.text.switch Character. Position of strip text: NULL, "both", "x", "y". Default is NULL.
#' @param border.color Character. Border color of violins. Default is "black".
#' @param border.size Numeric. Border size of violins. Default is 0.5.
#' @param fill.expression Logical. If TRUE, fill violins by average expression. Default is FALSE.
#' @param fill.color Character vector of length 3. Gradient fill colors. Default is c("#FEE090", "#D73027", "#A50026").
#' @param mid.color.point Character. Midpoint for color scale. Default is "auto".
#' @param legend.position Character. Legend position. Default is "top".
#' @param legend.name Character. Legend title. Default is "".
#' @param jitter.size Numeric. Size of jitter points. Default is 0.1.
#' @param text.x.size Numeric. X-axis text size. Default is 8.
#' @param text.y.size Numeric. Y-axis text size. Default is 8.
#' @param hjust Numeric. Horizontal justification of labels. Default is 0.
#' @param vjust Numeric. Vertical justification of labels. Default is 0.
#' @param legend.scale Numeric vector. Custom scale limits for fill legend. Default is NULL.
#' @param legend.title.size Numeric. Legend title size. Default is 8.
#' @param legend.text.size Numeric. Legend text size. Default is 8.
#' @param legend.key.size Numeric. Legend key size. Default is 1.
#' @param axis.text.x.angle Numeric. Angle of x-axis text. Default is NULL.
#' @param remove.axis.x Logical. If TRUE, remove x-axis. Default is FALSE.
#' @param remove.axis.y Logical. If TRUE, remove y-axis. Default is FALSE.
#' @return A ggplot object showing violin plots of gene expression.
#' @examples
#' data('pbmc')
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' exp <- as.data.frame(t(as.matrix(pbmc@@assays$RNA@@data[marker_to_plot,, drop=FALSE])))
#' vioplot(exp, marker_to_plot, Idents(pbmc))
#' vioplot(exp, marker_to_plot, Idents(pbmc),fill.expression = T,add.ave.point = T,add.line = T,
#' jitter = T,add.box = T,legend.name = 'Average expression')
#' @export
vioplot <- function (data, paths, ident, select.celltypes = NULL, facet.toward = "row", 
    do.log = F, strip.text.size = 8, strip.text.angle = NULL, 
    strip.text.hjust = NULL, strip.text.vjust = NULL, panel.spacing = 0.5, 
    clip = "on", color.use = NULL, jitter = F, cell.order = NULL, 
    add.ave.point = T, ave.point.size = 1.5, add.line = T, line.size = 0.5, 
    add.box = F, strip.text.switch = NULL, border.color = "black", 
    border.size = 0.5, fill.expression = F, fill.color = c("#FEE090", 
        "#D73027", "#A50026"), mid.color.point = "auto", legend.position = "top", 
    legend.name = "", jitter.size = 0.1, text.x.size = 8, text.y.size = 8, 
    hjust = 0, vjust = 0, legend.scale = NULL, legend.title.size = 8, 
    legend.text.size = 8, legend.key.size = 1, axis.text.x.angle = NULL, 
    remove.axis.x = F, remove.axis.y = F) 
{
    sig_path <- as.data.frame(data[, paths, drop = FALSE])
    if (do.log) {
        sig_path <- log2(sig_path + 1)
    }
    sig_path$groups <- ident
    if (is.null(levels(sig_path$groups))) {
        sig_path$groups <- factor(sig_path$groups, levels = sort(unique(sig_path$groups)))
    }
    is_all_numeric <- sum(is.na(suppressWarnings(as.numeric(levels(sig_path$groups))))) == 
        0
    if (is.null(cell.order) & is_all_numeric) {
        message("Warning: add 'c_' in front of numeric cluster names to keep cell order.")
        newclusters <- paste0("c_", as.vector(sig_path$groups))
        newlevels <- paste0("c_", sort(as.numeric(levels(sig_path$groups))))
        ident <- factor(newclusters, levels = newlevels)
        sig_path$groups <- ident
    }
    if (!is.null(select.celltypes)) {
        pos <- sig_path$groups %in% select.celltypes
        if (sum(pos) == 0) {
            stop("All types specified by select.celtypes are not in ident.")
        }
        pos2 <- select.celltypes %in% sig_path$groups
        if (sum(pos2) != length(pos2)) {
            message(paste0("Warning: cell types that were not in ident: ", 
                paste(select.celltypes[!pos2], collapse = ", ")))
        }
        sig_path <- sig_path[pos, ]
        sig_path$groups <- factor(sig_path$groups, levels = select.celltypes[pos2])
    }
    matm <- melt(sig_path, id.vars = c("groups"), measure.vars = paths, 
        variable.name = "pathway", value.name = "TPM")
    colnames(matm) <- c("groups", "pathway", "TPM")
    ave <- tapply(matm$TPM, list(matm$groups, matm$pathway), 
        mean)
    ave <- as.data.frame(ave)
    ave$groups <- rownames(ave)
    ave <- reshape2::melt(ave, id.vars = c("groups"), measure.vars = paths, 
        variable.name = "pathway", value.name = "ave", factorsAsStrings = T)
    matm <- suppressMessages(inner_join(matm, ave))
    if (!is.null(cell.order)) {
        matm$groups <- factor(matm$groups, levels = cell.order)
    }
    color_palette = c("#00A087FF", "#4DBBD5FF", "#E64B35FF", 
        "#3C5488FF", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", 
        "#848482", "#008856", "#E68FAC", "#0067A5", "#604E97", 
        "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", 
        "#654522", "#E25822", "#2B3D26", "#848482", "#008856", 
        "#E68FAC", "#0067A5", "#604E97", "#F6A600", "#B3446C", 
        "#DCD300", "#882D17")
    if (fill.expression) {
        if (mid.color.point == "auto") {
            mid.color <- (max(matm$ave) - min(matm$ave))/2
        }
        else {
            mid.color <- mid.color.point
        }
        p <- ggplot(matm, aes(x = groups, y = TPM, fill = ave))
        p <- p + geom_violin(trim = T, scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(legend.scale)) {
            p <- p + scale_fill_gradient2(name = legend.name, 
                low = fill.color[1], mid = fill.color[2], high = fill.color[3], 
                midpoint = mid.color)
        }
        else if ("auto" %in% legend.scale) {
            legend.scale <- c(0, max(matm$ave))
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
        else {
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
    }
    else {
        p <- ggplot(matm, aes(x = groups, y = TPM, fill = groups))
        p <- p + geom_violin(scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(color.use) & length(unique(matm$groups)) < 
            31) {
            p <- p + scale_fill_manual(values = color_palette)
        }
        else {
            p <- p + scale_fill_manual(values = color.use)
        }
        legend.position <- "none"
    }
    if (jitter) {
        p <- p + geom_jitter(size = jitter.size)
    }
    if (add.ave.point) {
        p <- p + geom_point(data = matm, aes(x = groups, y = ave, 
            group = 1), color = "Black", shape = 15, size = ave.point.size)
    }
    if (add.line) {
        p <- p + geom_line(data = matm, aes(x = groups, y = ave, 
            group = 1), color = "Black", size = line.size, linetype = "dashed")
    }
    if (add.box) {
        p <- p + geom_boxplot(width = 0.1, fill = "white", color = "Black", 
            outlier.shape = NA)
    }
    if (facet.toward == "row") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            90, axis.text.x.angle)
        p <- p + facet_grid(rows = vars(pathway), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA), panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
    }
    else if (facet.toward == "col") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            270, axis.text.x.angle)
        p <- p + facet_grid(cols = vars(pathway), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA), panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
        p <- p + coord_flip()
    }
    if (!is.null(strip.text.switch)) {
        p <- p + scale_y_continuous(position = "right")
    }
    if (remove.axis.x) {
        p <- p + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), 
            axis.ticks.x = element_blank())
    }
    if (remove.axis.y) {
        p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), 
            axis.ticks.y = element_blank())
    }
    p <- p + xlab("") + ylab("")
    p <- p + theme(legend.title = element_text(size = legend.title.size), 
        legend.text = element_text(size = legend.text.size), 
        legend.key.size = unit(legend.key.size, "lines"), strip.text = element_text(size = strip.text.size, 
            angle = strip.text.angle, hjust = strip.text.hjust, 
            vjust = strip.text.vjust), strip.background = element_blank(), 
        strip.placement = "outside", panel.spacing = unit(panel.spacing, 
            "lines"))
    p <- p + guides(color = FALSE)
    if (clip == "off") {
        pg <- ggplotGrob(p)
        for (i in which(grepl("strip-", pg$layout$name))) {
            pg$grobs[[i]]$layout$clip <- "off"
        }
        return(pg)
    }
    else {
        return(p)
    }
}
#' Violin plot of gene expression from a Seurat object.
#'
#' See ?vioplot for R documentation.
#'
#' @param object A Seurat object.
#' @param paths Character vector. Genes to plot.
#' @param ident Cell identities. Default is Idents(object).
#' @param assay Character. Assay to use. Default is "RNA".
#' @param select.celltypes Character vector. Subset of cell types. Default is NULL.
#' @param facet.toward Character. Direction of faceting: "row" or "col". Default is "row".
#' @param do.log Logical. If TRUE, log2 transform. Default is FALSE.
#' @param strip.text.size Numeric. Strip text size. Default is 8.
#' @param strip.text.angle Numeric. Angle of strip text. Default is NULL.
#' @param strip.text.hjust Numeric. Horizontal justification. Default is NULL.
#' @param strip.text.vjust Numeric. Vertical justification. Default is NULL.
#' @param strip.text.switch Character. Strip text position. Default is NULL.
#' @param border.color Character. Border color. Default is "black".
#' @param border.size Numeric. Border size. Default is 0.5.
#' @param color.use Character vector. Custom colors. Default is NULL.
#' @param jitter Logical. Add jitter points. Default is FALSE.
#' @param cell.order Character vector. Group order. Default is NULL.
#' @param add.ave.point Logical. Add average points. Default is FALSE.
#' @param add.line Logical. Add lines connecting averages. Default is FALSE.
#' @param line.size Numeric. Line width. Default is 0.5.
#' @param add.box Logical. Overlay boxplot. Default is FALSE.
#' @param fill.expression Logical. Fill violins by expression. Default is FALSE.
#' @param fill.color Character vector of length 3. Fill gradient colors. Default is c("#FEE090", "#D73027", "#A50026").
#' @param mid.color.point Character. Color midpoint. Default is "auto".
#' @param legend.position Character. Legend position. Default is "top".
#' @param legend.name Character. Legend title. Default is "".
#' @param jitter.size Numeric. Jitter size. Default is 0.1.
#' @param text.x.size Numeric. X-axis text size. Default is 8.
#' @param text.y.size Numeric. Y-axis text size. Default is 8.
#' @param hjust Numeric. Horizontal justification. Default is 1.
#' @param vjust Numeric. Vertical justification. Default is 1.
#' @param legend.scale Numeric vector. Legend scale limits. Default is NULL.
#' @param legend.title.size Numeric. Legend title size. Default is 8.
#' @param axis.text.x.angle Numeric. X-axis text angle. Default is 45.
#' @param panel.spacing Numeric. Panel spacing. Default is 0.5.
#' @param clip Character. Clipping: "on" or "off". Default is "on".
#' @param remove.axis.x Logical. Remove x-axis. Default is FALSE.
#' @param remove.axis.y Logical. Remove y-axis. Default is FALSE.
#' @param ... Additional arguments passed to vioplot.
#' @return A ggplot object.
#' @examples
#' marker_to_plot <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
#' vioplot2(pbmc, marker_to_plot)
#' vioplot2(pbmc, marker_to_plot, fill.expression = F,add.ave.point = F,add.line = F,jitter = F,add.box = F)
#' vioplot2(pbmc, marker_to_plot, fill.expression = F,add.ave.point = F,add.line = F,jitter = F,add.box = T)
#' vioplot2(pbmc, marker_to_plot, fill.expression = F,add.ave.point = T,add.line = T,jitter = F,add.box = T)
#' vioplot2(pbmc, marker_to_plot, fill.expression = F,add.ave.point = T,add.line = T,jitter = T,add.box = T)
#' vioplot2(pbmc, marker_to_plot, fill.expression = T,add.ave.point = T,add.line = T,jitter = F,add.box = F)
#' vioplot2(pbmc, marker_to_plot, fill.expression = F,add.ave.point = T,add.line = T,jitter = T,add.box = T,
#' facet.toward = 'col')
#' @export
vioplot2 <- function (object, paths, ident = Idents(object), assay = "RNA", 
          select.celltypes = NULL, facet.toward = "row", do.log = F, 
          strip.text.size = 8, strip.text.angle = NULL, strip.text.hjust = NULL, 
          strip.text.vjust = NULL, strip.text.switch = NULL, border.color = "black", 
          border.size = 0.5, color.use = NULL, jitter = F, cell.order = NULL, 
          add.ave.point = F, add.line = F, line.size = 0.5, add.box = F, 
          fill.expression = F, fill.color = c("#FEE090", "#D73027", "#A50026"), 
          mid.color.point = "auto",
          legend.position = "top", 
          legend.name = "", jitter.size = 0.1, text.x.size = 8, text.y.size = 8, 
          hjust = 1, vjust = 1, legend.scale = NULL, legend.title.size = 8, 
          axis.text.x.angle = 45, panel.spacing = 0.5, clip = "on", 
          remove.axis.x = F, remove.axis.y = F, ...) 
{
  data <- as.data.frame(t(as.matrix(GetAssayData(object, assay = assay, layer = 'data')[paths, 
                                                                , drop = FALSE])))
  p <- vioplot(data, paths, ident = ident, select.celltypes = select.celltypes, 
               facet.toward = facet.toward, do.log = do.log, strip.text.size = strip.text.size, 
               strip.text.angle = strip.text.angle, strip.text.hjust = strip.text.hjust, 
               strip.text.vjust = strip.text.vjust, strip.text.switch = strip.text.switch, 
               border.color = border.color, border.size = border.size, 
               color.use = color.use, jitter = jitter, cell.order = cell.order, 
               add.ave.point = add.ave.point, add.line = add.line, line.size = line.size, 
               add.box = add.box, fill.expression = fill.expression, 
               fill.color = fill.color, mid.color.point = mid.color.point, 
               legend.position = legend.position, legend.name = legend.name, 
               jitter.size = jitter.size, text.x.size = text.x.size, 
               text.y.size = text.y.size, hjust = hjust, vjust = vjust, 
               legend.scale = legend.scale, legend.title.size = legend.title.size, 
               axis.text.x.angle = axis.text.x.angle, panel.spacing = panel.spacing, 
               clip = clip, remove.axis.x = remove.axis.x, remove.axis.y = remove.axis.y, 
               ...)
  return(p)
}
#' Violin plot of average expression of gene set.
#'
#' @param object A Seurat object.
#' @param pathlist A named list of gene sets to plot. Each element is a character vector of gene names.
#' @param ident Cell identities. Default is Idents(object).
#' @param assay Character. Assay to use. Default is "RNA".
#' @param ... Additional arguments passed to vioplot.
#' @return A ggplot object.
#' @export
vioplot3 <- function (object, pathlist, ident = Idents(object), assay = "RNA", 
          ...) 
{
  datalist <- list()
  names(pathlist) <- gsub(" ", ".", names(pathlist))
  for (i in names(pathlist)) {
    pos <- pathlist[[i]] %in% rownames(object)
    message(paste0("Genes of ", i, " not in matrix: ", pathlist[[i]][!pos]))
    genes <- pathlist[[i]][pos]
    data <- as.data.frame(t(as.matrix(GetAssayData(object, assay = assay, layer = 'data')[genes, 
                                                                  , drop = FALSE])))
    datalist[[i]] <- apply(data, 1, mean)
  }
  data <- data.frame(datalist, stringsAsFactors = F)
  p <- vioplot(data, names(pathlist), ident = ident, ...)
  return(p)
}

#' Violin plot for one celltype comparing multiple genes.
#'
#' @param object A Seurat object.
#' @param paths Character vector. Genes to plot.
#' @param ident Cell identities. Default is Idents(object).
#' @param assay Character. Assay to use. Default is "RNA".
#' @param facet.toward Character. Faceting direction: "row" or "col". Default is "row".
#' @param do.log Logical. Log2 transform data. Default is FALSE.
#' @param strip.text.size Numeric. Strip text size. Default is 8.
#' @param strip.text.angle Numeric. Strip text angle. Default is NULL.
#' @param strip.text.hjust Numeric. Strip text horizontal justification. Default is NULL.
#' @param strip.text.vjust Numeric. Strip text vertical justification. Default is NULL.
#' @param strip.text.switch Character. Strip text position. Default is NULL.
#' @param border.color Character. Border color. Default is "black".
#' @param border.size Numeric. Border size. Default is 0.5.
#' @param color.use Character vector. Custom colors. Default is NULL.
#' @param jitter Logical. Add jitter points. Default is FALSE.
#' @param cell.order Character vector. Group order. Default is NULL.
#' @param add.ave.point Logical. Add average points. Default is TRUE.
#' @param add.line Logical. Add connecting lines. Default is TRUE.
#' @param line.size Numeric. Line width. Default is 0.5.
#' @param add.box Logical. Overlay boxplot. Default is FALSE.
#' @param fill.expression Logical. Fill by expression level. Default is FALSE.
#' @param fill.color Character vector. Fill gradient colors. Default is c("#FEE090", "#D73027", "#A50026").
#' @param mid.color.point Character. Color midpoint. Default is "auto".
#' @param legend.position Character. Legend position. Default is "top".
#' @param legend.name Character. Legend title. Default is "".
#' @param jitter.size Numeric. Jitter point size. Default is 0.1.
#' @param text.x.size Numeric. X-axis text size. Default is 8.
#' @param text.y.size Numeric. Y-axis text size. Default is 8.
#' @param hjust Numeric. Horizontal justification. Default is 0.
#' @param vjust Numeric. Vertical justification. Default is 0.
#' @param legend.scale Numeric vector. Legend scale limits. Default is NULL.
#' @param legend.title.size Numeric. Legend title size. Default is 8.
#' @param axis.text.x.angle Numeric. X-axis text angle. Default is NULL.
#' @param panel.spacing Numeric. Panel spacing. Default is 0.5.
#' @param clip Character. Clipping: "on" or "off". Default is "on".
#' @param remove.axis.x Logical. Remove x-axis. Default is FALSE.
#' @param remove.axis.y Logical. Remove y-axis. Default is FALSE.
#' @param ave.point.size Numeric. Size of average points. Default is 1.5.
#' @param legend.key.size Numeric. Legend key size. Default is 1.
#' @param legend.text.size Numeric. Legend text size. Default is 8.
#' @return A ggplot object.
#' @export
vioplot_one_celltype <- function (object, paths, ident = Idents(object), assay = "RNA", 
    facet.toward = "row", do.log = F, strip.text.size = 8, strip.text.angle = NULL, 
    strip.text.hjust = NULL, strip.text.vjust = NULL, strip.text.switch = NULL, 
    border.color = "black", border.size = 0.5, color.use = NULL, 
    jitter = F, cell.order = NULL, add.ave.point = T, add.line = T, 
    line.size = 0.5, add.box = F, fill.expression = F, fill.color = c("#FEE090", 
        "#D73027", "#A50026"), mid.color.point = "auto", legend.position = "top", 
    legend.name = "", jitter.size = 0.1, text.x.size = 8, text.y.size = 8, 
    hjust = 0, vjust = 0, legend.scale = NULL, legend.title.size = 8, 
    axis.text.x.angle = NULL, panel.spacing = 0.5, clip = "on", 
    remove.axis.x = F, remove.axis.y = F, ave.point.size = 1.5, 
    legend.key.size = 1, legend.text.size = 8) 
{
    data <- as.data.frame(t(as.matrix(GetAssayData(object, assay = assay, layer = 'data')[paths, 
        , drop = FALSE])))
    sig_path <- as.data.frame(data[, paths, drop = FALSE])
    if (do.log) {
        sig_path <- log2(sig_path + 1)
    }
    sig_path$groups <- ident
    matm <- melt(sig_path, id.vars = c("groups"), measure.vars = paths, 
        variable.name = "pathway", value.name = "TPM")
    colnames(matm) <- c("groups", "pathway", "TPM")
    ave <- tapply(matm$TPM, list(matm$groups, matm$pathway), 
        mean)
    ave <- as.data.frame(ave)
    ave$groups <- rownames(ave)
    ave <- reshape2::melt(ave, id.vars = c("groups"), measure.vars = paths, 
        variable.name = "pathway", value.name = "ave", factorsAsStrings = T)
    matm <- suppressMessages(inner_join(matm, ave))
    if (!is.null(cell.order)) {
        matm$groups <- factor(matm$groups, levels = cell.order)
    }
    color_palette = c("#00A087FF", "#4DBBD5FF", "#E64B35FF", 
        "#3C5488FF", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", 
        "#848482", "#008856", "#E68FAC", "#0067A5", "#604E97", 
        "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", 
        "#654522", "#E25822", "#2B3D26", "#848482", "#008856", 
        "#E68FAC", "#0067A5", "#604E97", "#F6A600", "#B3446C", 
        "#DCD300", "#882D17")
    if (fill.expression) {
        if (mid.color.point == "auto") {
            mid.color <- (max(matm$ave) - min(matm$ave))/2
        }
        else {
            mid.color <- mid.color.point
        }
        p <- ggplot(matm, aes(x = pathway, y = TPM, fill = ave))
        p <- p + geom_violin(trim = T, scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(legend.scale)) {
            p <- p + scale_fill_gradient2(name = legend.name, 
                low = fill.color[1], mid = fill.color[2], high = fill.color[3], 
                midpoint = mid.color)
        }
        else if ("auto" %in% legend.scale) {
            legend.scale <- c(0, max(matm$ave))
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
        else {
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
    }
    else {
        p <- ggplot(matm, aes(x = pathway, y = TPM, fill = pathway))
        p <- p + geom_violin(scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(color.use) & length(unique(matm$pathway)) < 
            31) {
            p <- p + scale_fill_manual(values = color_palette)
        }
        else {
            p <- p + scale_fill_manual(values = color.use)
        }
        legend.position <- "none"
    }
    if (jitter) {
        p <- p + geom_jitter(size = jitter.size)
    }
    if (add.ave.point) {
        p <- p + geom_point(data = matm, aes(x = pathway, y = ave, 
            group = 1), color = "Black", shape = 15, size = ave.point.size)
    }
    if (add.line) {
        p <- p + geom_line(data = matm, aes(x = pathway, y = ave, 
            group = 1), color = "Black", size = line.size, linetype = "dashed")
    }
    if (add.box) {
        p <- p + geom_boxplot(width = 0.1, fill = "white", color = "Black", 
            outlier.shape = NA)
    }
    if (facet.toward == "row") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            90, axis.text.x.angle)
        p <- p + facet_grid(rows = vars(groups), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA),
            panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
    }
    else if (facet.toward == "col") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            270, axis.text.x.angle)
        p <- p + facet_grid(cols = vars(groups), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA), 
            panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
        p <- p + coord_flip()
    }
    if (!is.null(strip.text.switch)) {
        p <- p + scale_y_continuous(position = "right")
    }
    if (remove.axis.x) {
        p <- p + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), 
            axis.ticks.x = element_blank())
    }
    if (remove.axis.y) {
        p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), 
            axis.ticks.y = element_blank())
    }
    p <- p + xlab("") + ylab("")
    p <- p + theme(legend.title = element_text(size = legend.title.size), 
        legend.text = element_text(size = legend.text.size), 
        legend.key.size = unit(legend.key.size, "lines"), 
        strip.text = element_text(size = strip.text.size, 
            angle = strip.text.angle, hjust = strip.text.hjust, 
            vjust = strip.text.vjust),
        strip.background = element_blank(), 
        strip.placement = "outside", panel.spacing = unit(panel.spacing, 
            "lines"))
    p <- p + guides(color = FALSE)
    if (clip == "off") {
        pg <- ggplotGrob(p)
        for (i in which(grepl("strip-", pg$layout$name))) {
            pg$grobs[[i]]$layout$clip <- "off"
        }
        return(pg)
    }
    else {
        return(p)
    }
}
#' Violin plot of one gene in different groups for each cell type.
#'
#' @param object A Seurat object.
#' @param celltype Character vector. Cell types (same as Idents(object)).
#' @param group Character vector. Group names for each cell.
#' @param gene Character. One gene name to plot.
#' @param assay Character. Assay to use. Default is "RNA".
#' @param facet.toward Character. Faceting direction: "row" or "col". Default is "row".
#' @param strip.text.size Numeric. Strip text size. Default is 8.
#' @param strip.text.angle Numeric. Strip text angle. Default is NULL.
#' @param strip.text.hjust Numeric. Strip text horizontal justification. Default is NULL.
#' @param strip.text.vjust Numeric. Strip text vertical justification. Default is NULL.
#' @param panel.spacing Numeric. Panel spacing. Default is 0.5.
#' @param clip Character. Clipping: "on" or "off". Default is "on".
#' @param border.color Character. Border color. Default is "black".
#' @param border.size Numeric. Border size. Default is 0.5.
#' @param color.use Character vector. Custom colors. Default is NULL.
#' @param jitter Logical. Add jitter points. Default is FALSE.
#' @param celltype.order Character vector. Cell type order. Default is NULL.
#' @param group.order Character vector. Group order. Default is NULL.
#' @param add.ave.point Logical. Add average points. Default is TRUE.
#' @param ave.point.size Numeric. Average point size. Default is 1.5.
#' @param add.line Logical. Add connecting lines. Default is TRUE.
#' @param line.size Numeric. Line width. Default is 0.5.
#' @param add.box Logical. Overlay boxplot. Default is FALSE.
#' @param strip.text.switch Character. Strip text position. Default is NULL.
#' @param fill.expression Logical. Fill violins by expression. Default is FALSE.
#' @param fill.color Character vector. Fill colors. Default is brewer.pal(n=9, name="YlOrRd").
#' @param mid.color.point Character. Color midpoint. Default is "auto".
#' @param legend.position Character. Legend position. Default is "top".
#' @param legend.name Character. Legend title. Default is "".
#' @param jitter.size Numeric. Jitter point size. Default is 0.1.
#' @param text.x.size Numeric. X-axis text size. Default is 8.
#' @param text.y.size Numeric. Y-axis text size. Default is 8.
#' @param hjust Numeric. Horizontal justification. Default is 0.
#' @param vjust Numeric. Vertical justification. Default is 0.
#' @param legend.scale Numeric vector. Legend scale limits. Default is NULL.
#' @param legend.title.size Numeric. Legend title size. Default is 8.
#' @param axis.text.x.angle Numeric. X-axis text angle. Default is NULL.
#' @param remove.axis.x Logical. Remove x-axis. Default is FALSE.
#' @param remove.axis.y Logical. Remove y-axis. Default is FALSE.
#' @return A ggplot object.
#' @export
violin_facet_one_gene <- function (object, celltype, group, gene, assay = "RNA", facet.toward = "row", 
    strip.text.size = 8, strip.text.angle = NULL, strip.text.hjust = NULL, 
    strip.text.vjust = NULL, panel.spacing = 0.5, clip = "on", 
    border.color = "black", border.size = 0.5, color.use = NULL, 
    jitter = F, celltype.order = NULL, group.order = NULL, add.ave.point = T, 
    ave.point.size = 1.5, add.line = T, line.size = 0.5, add.box = F, 
    strip.text.switch = NULL, fill.expression = F, fill.color = brewer.pal(n = 9, 
        name = "YlOrRd"), mid.color.point = "auto", legend.position = "top", 
    legend.name = "", jitter.size = 0.1, text.x.size = 8, text.y.size = 8, 
    hjust = 0, vjust = 0, legend.scale = NULL, legend.title.size = 8, 
    axis.text.x.angle = NULL, remove.axis.x = F, remove.axis.y = F) 
{
    data <- as.data.frame(t(as.matrix(GetAssayData(object, assay = assay, layer = 'data')[gene, 
        , drop = FALSE])))
    data$celltype <- celltype
    data$group <- group
    ave <- tapply(data[,gene], list(data$group, data$celltype), 
        mean)
    ave <- as.data.frame(ave)
    ave$group <- rownames(ave)
    ave <- reshape2::melt(ave, id.vars = c("group"), measure.vars = unique(celltype), 
        variable.name = "celltype", value.name = "ave", factorsAsStrings = T)
    data <- inner_join(data, ave, by = c("celltype", "group"))
    colnames(data)[1] <- "gene"
    if (!is.null(group.order)) {
        data$group <- factor(data$group, levels = group.order)
    }
    if (!is.null(celltype.order)) {
        data$celltype <- factor(data$celltype, levels = celltype.order)
    }
    color_palette = c("#00A087FF", "#4DBBD5FF", "#E64B35FF", 
        "#3C5488FF", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", 
        "#848482", "#008856", "#E68FAC", "#0067A5", "#604E97", 
        "#F6A600", "#B3446C", "#DCD300", "#882D17", "#8DB600", 
        "#654522", "#E25822", "#2B3D26", "#848482", "#008856", 
        "#E68FAC", "#0067A5", "#604E97", "#F6A600", "#B3446C", 
        "#DCD300", "#882D17")
    if (fill.expression) {
        if (mid.color.point == "auto") {
            mid.color <- (max(data$ave) - min(data$ave))/2
        }
        else {
            mid.color <- mid.color.point
        }
        p <- ggplot(data, aes(x = group, y = gene, fill = ave))
        p <- p + geom_violin(trim = T, scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(legend.scale)) {
            p <- p + scale_fill_gradient2(name = legend.name, 
                low = fill.color[1], mid = fill.color[2], high = fill.color[3], 
                midpoint = mid.color)
        }
        else if (legend.scale == "auto") {
            legend.scale <- c(0, max(data$ave))
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
        else {
            p <- p + scale_fill_gradientn(colours = fill.color, 
                values = scales::rescale(legend.scale), guide = "colorbar", 
                limits = legend.scale, name = legend.name)
        }
    }
    else {
        p <- ggplot(data, aes(x = group, y = gene, color = group))
        p <- p + geom_violin(fill = NA, scale = "width", color = border.color, 
            size = border.size) + theme_bw()
        if (is.null(color.use) & length(unique(data$group)) < 
            31) {
            p <- p + scale_color_manual(values = color_palette)
        }
        else {
            p <- p + scale_color_manual(values = color.use)
        }
        legend.position <- "none"
    }
    if (jitter) {
        p <- p + geom_jitter(size = jitter.size)
    }
    if (add.ave.point) {
        p <- p + geom_point(data = data, aes(x = group, y = ave, 
            group = 1), color = "Black", shape = 15, size = ave.point.size)
    }
    if (add.line) {
        p <- p + geom_line(data = data, aes(x = group, y = ave, 
            group = 1), color = "Black", size = line.size, linetype = "dashed")
    }
    if (add.box) {
        p <- p + geom_boxplot(width = 0.1, fill = "white", color = "Black", 
            outlier.shape = NA)
    }
    if (facet.toward == "row") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            90, axis.text.x.angle)
        p <- p + facet_grid(rows = vars(celltype), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA), panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
        p <- p + coord_cartesian(clip = clip)
    }
    else if (facet.toward == "col") {
        axis.text.x.angle <- ifelse(is.null(axis.text.x.angle), 
            270, axis.text.x.angle)
        p <- p + coord_flip(clip = clip)
        p <- p + facet_grid(cols = vars(celltype), scales = "free", 
            switch = strip.text.switch) + theme(legend.position = legend.position, 
            panel.grid.major = element_line(colour = NA), panel.grid.minor = element_line(colour = NA)) + 
            theme(axis.text.x = element_text(angle = axis.text.x.angle, 
                size = text.x.size, hjust = hjust, vjust = vjust), 
                axis.text.y = element_text(size = text.y.size))
    }
    if (!is.null(strip.text.switch)) {
        p <- p + scale_y_continuous(position = "right")
    }
    if (remove.axis.x) {
        p <- p + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), 
            axis.ticks.x = element_blank())
    }
    if (remove.axis.y) {
        p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), 
            axis.ticks.y = element_blank())
    }
    p <- p + xlab("") + ylab("")
    p <- p + theme(legend.title = element_text(size = legend.title.size), 
        strip.text = element_text(size = strip.text.size, angle = strip.text.angle, 
            hjust = strip.text.hjust, vjust = strip.text.vjust), 
        strip.background = element_blank(), strip.placement = "outside", 
        panel.spacing = unit(panel.spacing, "lines"))
    p <- p + guides(color = FALSE)
    if (clip == "off") {
        pg <- ggplotGrob(p)
        for (i in which(grepl("strip-", pg$layout$name))) {
            pg$grobs[[i]]$layout$clip <- "off"
        }
        return(pg)
    }
    else {
        return(p)
    }
}
