#' Detect similarity of different cell types using variable genes from integration data.
#'
#' Computes pairwise similarity between cell types based on average expression
#' of variable genes. Supports multiple distance metrics and visualization as
#' heatmaps, dendrograms, or circular dendrograms.
#'
#' @param integrated.object A Seurat object containing integrated data.
#' @param Annotation Character. Column name in meta.data storing cell type
#'   annotations. Default is \code{"Annotation"}.
#' @param var.genes.method Character. Method for selecting variable genes.
#'   \code{"var"}: use VariableFeatures from Seurat; \code{"pca"}: select genes
#'   with high loading in PCA dimensions; \code{"integrated.cca"}: use CCA
#'   integration loadings.
#' @param pca.dims Integer vector. PCA dimensions to use when
#'   \code{var.genes.method} is \code{"pca"} or \code{"integrated.cca"}.
#'   If NULL, auto-detected from the Seurat command log.
#' @param pca.top.var Integer. Number of top variable genes per PCA dimension
#'   to select. Default is 50.
#' @param assay Character. Assay name. Default is \code{"integrated"}.
#' @param clustering.method Character. Hierarchical clustering method for
#'   \code{pheatmap}. Default is \code{"complete"}.
#' @param clustering_distance Character. Distance metric for clustering:
#'   \code{"cormat"} (1 - correlation matrix) or \code{"pearson"}
#'   ((1 - Pearson correlation)/2).
#' @param clustering_distance_cols Character. Distance metric for columns,
#'   passed to \code{pheatmap}. Options: \code{"correlation"},
#'   \code{"euclidean"}, \code{"binary"}.
#' @param clustering_distance_rows Character. Distance metric for rows,
#'   similar to \code{clustering_distance_cols}.
#' @param reverse.cor Logical. If TRUE, use reverse correlation distance
#'   (1 - cor)/2 for hierarchical clustering. Refer to
#'   \url{https://doi.org/10.1016/j.cell.2021.01.010}. Default is TRUE.
#' @param k_clusters Integer. Number of clusters for dendrogram coloring.
#'   Default is 4.
#' @param plot Logical. If TRUE, display the similarity plot. Default is TRUE.
#' @param return.data Logical. If TRUE, return the full data list (including
#'   correlation matrix and hclust object) instead of only plotting. Default is FALSE.
#' @param layout Character. Plot layout: \code{"circular.dendrogram"},
#'   \code{"horizontal.dendrogram"}, or \code{"heatmap_cc"}.
#' @param circle.text.size Numeric. Text size in circular dendrogram.
#'   Default is 2.2.
#' @param circle.line.size Numeric. Line width in circular dendrogram.
#'   Default is 1.
#' @param circle.margin Numeric. Margin around circular plot. Default is 3.
#' @param label.color Character vector. Colors for cluster labels.
#'   If NULL, auto-generated.
#' @param dend.color Character vector. Colors for dendrogram branches.
#'   If NULL, auto-generated.
#' @param heatmap.display.numbers Logical. If TRUE, display numeric values on
#'   heatmap cells. Default is TRUE.
#' @return If \code{return.data = TRUE}, a list containing \code{cor_mat},
#'   \code{cor_mat_cc}, \code{avedata}, \code{hclust}, and \code{p} (ggplot).
#'   If \code{plot = TRUE}, generates a plot (invisible return of \code{NULL}
#'   or the data list depending on \code{return.data}).
#' @examples
#' datalist <- Find_similar(integrated.object = myeloid.integrated, assay = 'integrated',
#'                         var.genes.method = 'var', Annotation = 'Annotation', plot = F, return.data = T)
#' Find_similar(integrated.object = myeloid.integrated, assay = 'integrated',
#'             layout = 'heatmap', var.genes.method = 'var', Annotation = 'Annotation',
#'             plot = T, return.data = F)
#' @export
Find_similar <- function (integrated.object = NULL, Annotation = "Annotation", 
    var.genes.method = c("var", "pca","integrated.cca"), pca.dims = NULL, pca.top.var = 50, 
    assay = "integrated", clustering.method = "complete", clustering_distance = c("cormat", 
        "pearson"), clustering_distance_cols = c("correlation", 
        "euclidean", "binary"), clustering_distance_rows = c("correlation", 
        "euclidean", "binary"), reverse.cor = T, k_clusters = 4, plot = T, return.data = F, 
    layout = c("circular.dendrogram", "horizontal.dendrogram", 
        "heatmap_cc"), circle.text.size = 2.2, circle.line.size = 1, 
    circle.margin = 3, label.color = NULL, dend.color = NULL, 
    heatmap.display.numbers = T) 
{
    var.genes.method <- match.arg(var.genes.method)
    if (var.genes.method == "var") {
        var.genes <- VariableFeatures(integrated.object)
        if (is.null(var.genes)) stop("var.features doesn't exist.")
    }
    if (var.genes.method %in% c("pca",'integrated.cca')) {
        pca_gene <- integrated.object@reductions[[var.genes.method]]@feature.loadings
        if (is.null(pca.dims)) {
            pca.dims <- integrated.object@commands[[paste0('FindNeighbors.',assay,'.integrated.cca')]]$dims
        }
        pca_gene <- pca_gene[, pca.dims]
        pca_gene <- abs(pca_gene)
        genemat <- apply(pca_gene, 2, function(x) rownames(pca_gene)[order(x, 
            decreasing = T)][1:pca.top.var])
        var.genes <- as.character(genemat)
        if (is.null(var.genes)) stop("PCA doesn't exist.")
    }
    data_vargene <- as.data.frame(Matrix::t(GetAssayData(integrated.object, assay = assay, layer = 'data')[var.genes, 
        ]))
    data_vargene$groups <- as.vector(integrated.object@meta.data[, 
        Annotation])
    matm <- reshape2::melt(data_vargene, id.vars = c("groups"), 
        measure.vars = colnames(data_vargene)[-ncol(data_vargene)], 
        variable.name = "var_genes", value.name = "expression")
    colnames(matm) <- c("groups", "var_genes", "expression")
    ave <- tapply(matm$expression, list(matm$groups, matm$var_genes), 
        mean)
    ave <- data.frame(ave, stringsAsFactors = F)
    # remove genes with zero standard deviation.
    sd0_gene <- apply(ave, 2, function(x) length(unique(x)) == 1)
    if (any(sd0_gene)) {
      message(paste0('Warning: remove genes that have same average expression among clusters (the standard deviation is zero): ', paste(colnames(ave)[sd0_gene], collapse = ',')))
      ave <- ave[,-which(sd0_gene)]
    }
    matdata <- as.matrix(ave)
    clustering_distance <- match.arg(arg = NULL, clustering_distance)
    clustering_distance_cols <- match.arg(arg = NULL, clustering_distance_cols)
    clustering_distance_rows <- match.arg(arg = NULL, clustering_distance_rows)
    if (clustering_distance == "cormat") {
        cormat <- matrix(0, nrow = nrow(ave), ncol = nrow(ave))
        for (i in 1:nrow(ave)) {
            for (j in i:nrow(ave)) {
                cormat[i, j] <- cor(matdata[i, ], matdata[j, 
                  ])
                cormat[j, i] <- cor(matdata[i, ], matdata[j, 
                  ])
            }
        }
        colnames(cormat) <- rownames(ave)
        rownames(cormat) <- rownames(ave)
        cormat_cc <- cormat
        cormat <- (1 - cormat)/2
        out <- pheatmap::pheatmap(cormat, silent = T, clustering_method = clustering.method, 
            clustering_distance_cols = clustering_distance_cols, 
            clustering_distance_rows = clustering_distance_rows)
    }
    else if (clustering_distance == "pearson") {
        cols.cor <- cor(matdata, use = "pairwise.complete.obs", 
            method = "pearson")
        rows.cor <- cor(t(matdata), use = "pairwise.complete.obs", 
            method = "pearson")
        # reverse.cor: applied method of hierarchical clustering from https://doi.org/10.1016/j.cell.2021.01.010.
        if (reverse.cor) {
          dist.cols <- as.dist( (1 - cols.cor)/2 )
          dist.rows <- as.dist( (1 - rows.cor)/2 )
          # Equal to as.dist(1 - cor)/2
          out <- pheatmap::pheatmap(matdata, silent = T, clustering_method = clustering.method, 
                                    clustering_distance_cols = dist.cols, 
                                    clustering_distance_rows = dist.rows)
          # for heatmap
          cormat_cc <- (1 - rows.cor)/2
        }else{
          out <- pheatmap::pheatmap(rows.cor, silent = T, clustering_method = clustering.method, 
                                    clustering_distance_cols = clustering_distance_cols, 
                                    clustering_distance_rows = clustering_distance_rows)
          # for heatmap
          cormat_cc <- rows.cor
        }
        cormat <- matdata
        
    }
    hc <- out$tree_row
    dend <- as.dendrogram(hc)
    clusters <- cutree(hc, k_clusters)
    if (is.null(label.color)) {
        label_color <- scPalette1(k_clusters)
    }
    else {
        label_color <- label.color
    }
    if (is.null(dend.color)) {
        dend_color <- scPalette1(k_clusters)[unique(clusters[hc$order])]
    }
    else {
        dend_color <- dend.color
    }
    per_label_color <- label_color[clusters[hc$order]]
    dend <- dend %>% dendextend::color_branches(k = k_clusters, 
        col = dend_color)
    ggd1 <- dendextend::as.ggdend(dend)
    ggd1$segments$lwd <- circle.line.size
    labels <- hc$labels[hc$order]
    number_of_type <- length(labels)
    label_data <- data.frame(id = seq(1, number_of_type), individual = labels, 
        per_label_color = per_label_color)
    angle <- 90 - 360 * (label_data$id)/number_of_type
    label_data$hjust <- ifelse(angle < -90, 1.05, -0.05)
    label_data$angle <- ifelse(angle < -90, angle + 180, angle)
    p <- ggplot(ggd1, labels = F) + scale_y_reverse(expand = c(0, 
        0)) + theme_minimal() + theme(axis.text = element_blank(), 
        axis.title = element_blank(), panel.grid = element_blank(), 
        plot.margin = unit(rep(circle.margin, 4), "cm")) + coord_polar(start = 0, 
        clip = "off") + xlim(-0.1, NA) + geom_text(data = label_data, 
        aes(x = id, y = 0, label = individual, hjust = hjust), 
        color = per_label_color, alpha = 1, size = circle.text.size, 
        angle = label_data$angle, inherit.aes = FALSE)
    datalist <- list(cor_mat = cormat, cor_mat_cc = cormat_cc,
                     avedata = matdata, hclust = hc, p = p)
    if (plot) {
        layout <- match.arg(layout)
        if (layout == "heatmap_cc" & clustering_distance == "cormat") {
            pheatmap::pheatmap(datalist[["cor_mat"]], display_numbers = heatmap.display.numbers, 
                clustering_method = clustering.method, clustering_distance_cols = clustering_distance_cols, 
                clustering_distance_rows = clustering_distance_rows)
        }
        if (layout == "heatmap_cc" & clustering_distance == "pearson") {
            pheatmap::pheatmap(datalist[["cor_mat_cc"]], clustering_method = clustering.method, 
                               clustering_distance_cols = clustering_distance_cols, 
                               clustering_distance_rows = clustering_distance_rows)
        }
        if (layout == "horizontal.dendrogram") {
          graphics::plot(datalist[["hclust"]], xlab = "")
        }
        if (layout == "circular.dendrogram") {
            print(datalist[["p"]])
        }
    }
    if (return.data) {
        return(datalist)
    }
}

#' Plot similarity results from \code{Find_similar}.
#'
#' Visualizes the output of \code{Find_similar} as a correlation heatmap,
#' horizontal dendrogram, or circular dendrogram.
#'
#' @param datalist A list output from \code{Find_similar} containing
#'   \code{cor_mat}, \code{cor_mat_cc}, \code{avedata}, and \code{hclust}.
#' @param k_clusters Integer. Number of clusters for dendrogram coloring.
#'   Default is 4.
#' @param layout Character. Plot type: \code{"c.dend"} (circular dendrogram),
#'   \code{"h.dend"} (horizontal dendrogram), \code{"heatmap"} (correlation
#'   heatmap), or \code{"heatmap_cc"} (cross-correlation heatmap).
#' @param clustering_distance Character. Distance metric: \code{"cormat"} or
#'   \code{"pearson"}.
#' @param clustering.method Character. Hierarchical clustering method.
#'   Default is \code{"complete"}.
#' @param clustering_distance_cols Character. Column distance metric for
#'   \code{pheatmap}. Default is \code{"correlation"}.
#' @param clustering_distance_rows Character. Row distance metric.
#'   Default is \code{"correlation"}.
#' @param circle.text.size Numeric. Text size in circular dendrogram.
#'   Default is 2.2.
#' @param circle.line.size Numeric. Line width in circular dendrogram.
#'   Default is 1.
#' @param circle.margin Numeric. Margin around circular plot. Default is 3.
#' @param label.color Character vector. Colors for cluster labels.
#' @param per_label_color Character vector. Colors for individual labels
#'   in the circular dendrogram.
#' @param dend.color Character vector. Colors for dendrogram branches.
#' @param heatmap.display.numbers Logical. Display values on heatmap cells.
#'   Default is TRUE.
#' @param ... Additional arguments passed to \code{pheatmap::pheatmap}.
#' @return Depending on \code{layout}, either a plot is displayed or a ggplot
#'   object is returned (for \code{"c.dend"}).
#' @examples
#' datalist <- Find_similar(integrated.object = myeloid.integrated, assay = 'integrated',
#'   var.genes.method = 'var', Annotation = 'Annotation', k_clusters = 2, plot = F, return.data = T)
#' Plot_similar(datalist, layout = 'heatmap', heatmap.display.numbers = T)
#' Plot_similar(datalist, layout = 'h.dend')
#' Plot_similar(datalist, layout = 'c.dend', k_clusters = 6)
#' @export
Plot_similar <- function (datalist, k_clusters = 4, layout = c("c.dend", "h.dend", 
    "heatmap","heatmap_cc"), clustering_distance = c("cormat", "pearson"), 
    clustering.method = "complete", clustering_distance_cols = "correlation", 
    clustering_distance_rows = "correlation", circle.text.size = 2.2, 
    circle.line.size = 1, circle.margin = 3, label.color = NULL, 
    per_label_color = NULL, dend.color = NULL, heatmap.display.numbers = T, ...) 
{
    hc <- datalist[["hclust"]]
    dend <- as.dendrogram(hc)
    clusters <- cutree(hc, k_clusters)
    if (is.null(label.color)) {
        label_color <- scPalette1(k_clusters)
    }
    else {
        label_color <- label.color
    }
    if (is.null(dend.color)) {
        dend_color <- scPalette1(k_clusters)[unique(clusters[hc$order])]
    }
    else {
        dend_color <- dend.color[unique(clusters[hc$order])]
    }
    if (is.null(per_label_color)) {
      per_label_color <- label_color[clusters[hc$order]]
    }
    dend <- dend %>% dendextend::color_branches(k = k_clusters, 
        col = dend_color)
    ggd1 <- dendextend::as.ggdend(dend)
    ggd1$segments$lwd <- circle.line.size
    labels <- hc$labels[hc$order]
    number_of_type <- length(labels)
    label_data <- data.frame(id = seq(1, number_of_type), individual = labels, 
        per_label_color = per_label_color)
    angle <- 90 - 360 * (label_data$id)/number_of_type
    label_data$hjust <- ifelse(angle < -90, 1.05, -0.05)
    label_data$angle <- ifelse(angle < -90, angle + 180, angle)
    p <- ggplot(ggd1, labels = F) + scale_y_reverse(expand = c(0, 
        0)) + theme_minimal() + theme(axis.text = element_blank(), 
        axis.title = element_blank(), panel.grid = element_blank(), 
        plot.margin = unit(rep(circle.margin, 4), "cm")) + coord_polar(start = 0, 
        clip = "off") + xlim(-0.1, NA) + geom_text(data = label_data, 
        aes(x = id, y = 0, label = individual, hjust = hjust), 
        color = per_label_color, alpha = 1, size = circle.text.size, 
        angle = label_data$angle, inherit.aes = FALSE)
    datalist <- list(cor_mat = datalist[["cor_mat"]], 
                     cor_mat_cc = datalist[["cor_mat_cc"]],
                     hclust = hc, 
                     p = p)
    layout <- match.arg(layout)
    clustering_distance <- match.arg(arg = NULL, clustering_distance)
    if (layout == "heatmap" & clustering_distance == "cormat") {
        pheatmap::pheatmap(datalist[["cor_mat"]], display_numbers = heatmap.display.numbers, 
            clustering_method = clustering.method, clustering_distance_cols = clustering_distance_cols, 
            clustering_distance_rows = clustering_distance_rows, ...)
    }
    if (layout == "heatmap" & clustering_distance == "pearson") {
        pheatmap::pheatmap(datalist[["avedata"]], clustering_method = clustering.method, 
            clustering_distance_cols = dist.cols, clustering_distance_rows = dist.rows, ...)
    }
    if (layout == "heatmap_cc") {
      pheatmap::pheatmap(datalist[["cor_mat_cc"]], display_numbers = heatmap.display.numbers, 
                         clustering_method = clustering.method, clustering_distance_cols = clustering_distance_cols, 
                         clustering_distance_rows = clustering_distance_rows, ...)
    }
    if (layout == "h.dend") {
      graphics::plot(datalist[["hclust"]], xlab = "")
    }
    if (layout == "c.dend") {
        return(datalist[["p"]])
    }
}