#' Volcano plot
#'
#' @param DEmat A data frame containing differential expression results with columns for log fold change, adjusted p-value, and gene names.
#' @param avg_logFC Character. Column name in DEmat for average log fold change. Default is "avg_logFC".
#' @param p_val_adj Character. Column name in DEmat for adjusted p-value. Default is "p_val_adj".
#' @param feature Character. Column name in DEmat for gene/feature names. Default is "gene".
#' @param color.use Character vector. Colors for significant and non-significant points. Default is c("red", "grey").
#' @param p_threshold Numeric. Adjusted p-value threshold for significance. Default is 0.05.
#' @param FC_threshold Numeric. Absolute log2 fold change threshold for significance. Default is 0.25.
#' @param topn Integer. Number of top genes to label by lowest p-value per direction. Set to 0 to disable. Default is 5.
#' @param show_gene Character vector. Additional genes to label on the plot.
#' @param only.show.sign.text Logical. If TRUE, only label genes that pass significance thresholds. Default is TRUE.
#' @param text.size Numeric. Size of gene label text. Default is 5.
#' @param pt.size Numeric. Size of points in the plot. Default is 1.
#' @param title Character. Plot title. Default is "".
#' @return A ggplot object showing a volcano plot (log2FC vs -log10 adjusted p-value) with highlighted significant genes.
#' @examples
#' data('pbmc')
#' # DEmat <- FindMarkers(pbmc, ident.1 = 'Naive CD4 T', ident.2 = 'Memory CD4 T')
#' # volcanoplot(DEmat)
#' @export
volcanoplot <- function (DEmat, avg_logFC = "avg_logFC", p_val_adj = "p_val_adj",
    feature = "gene", color.use = c("red", "grey"), p_threshold = 0.05,
    FC_threshold = 0.25, topn = 5, show_gene = NULL, only.show.sign.text = T,
    text.size = 5, pt.size = 1, title = "") 
{
    options(ggrepel.max.overlaps = 10)
    DEmat <- data.frame(feature = DEmat[, feature], avg_logFC = DEmat[, 
        avg_logFC], p_val_adj = DEmat[, p_val_adj], stringsAsFactors = F)
    DEmat$cluster <- "Pos"
    DEmat$cluster[DEmat$avg_logFC < 0] <- "Neg"
    DEmat$Significant <- ifelse(DEmat$p_val_adj < p_threshold & 
        abs(DEmat$avg_logFC) > FC_threshold, paste0("FDR < ", 
        p_threshold, " and log2FC > ", FC_threshold), "Not Significant")
    
    if (topn > 0) {
        top_p_gene <- DEmat %>% group_by(cluster) %>% top_n(topn, 
            -abs(p_val_adj))
        DEmat$show_gene_pos <- DEmat$feature %in% top_p_gene$feature
    }else{
      DEmat$show_gene_pos <- FALSE
    }
    if (!is.null(show_gene)) {
        DEmat$show_gene_pos <- DEmat$show_gene_pos | (DEmat$feature %in% 
            show_gene)
    }
    if (only.show.sign.text) {
      DEmat$show_gene_pos <- DEmat$Significant != "Not Significant" & 
            DEmat$show_gene_pos
    }
   # 
    DEmat$feature[!DEmat$show_gene_pos] <- ""
    if (sum(DEmat$Significant == "Not Significant") == nrow(DEmat)) {
        color.use <- "grey"
    }
    p <- ggplot(DEmat, aes(x = avg_logFC, y = -log10(p_val_adj))) + 
        geom_point(aes(color = Significant), size = pt.size) + 
        scale_color_manual(values = color.use) + geom_vline(aes(xintercept = FC_threshold), 
        colour = "black", linetype = "dashed") + geom_vline(aes(xintercept = -FC_threshold), 
        colour = "black", linetype = "dashed") + theme_bw() + 
        xlab("log2(Fold Change)") + ylab("-log10(FDR)") + ggtitle(title) + 
        theme(legend.position = "bottom", panel.grid.major = element_line(colour = NA), 
            panel.grid.minor = element_line(colour = NA), plot.title = element_text(size = rel(1.5), 
                hjust = 0.5)) + ggrepel::geom_text_repel(aes(x = avg_logFC, 
        y = -log10(p_val_adj), label = feature), size = text.size, 
        max.overlaps = Inf)
    p
    return(p)
}


#' Diagonal volcano plot (mean expression comparison between two groups)
#'
#' @param object A Seurat object.
#' @param DEmat A data frame containing differential expression results.
#' @param annotation Character. Column name in meta.data used for cell identity annotation.
#' @param ident.1 Character vector. First group of cell identities to compare.
#' @param ident.2 Character vector. Second group of cell identities to compare.
#' @param assay Character. Assay to use for extracting expression data. Default is "RNA".
#' @param avg_logFC_name Character. Column name in DEmat for average log fold change. Default is "avg_logFC".
#' @param p_val_adj_name Character. Column name in DEmat for adjusted p-value. Default is "p_val_adj".
#' @param legend_logFC_name Character. Label to use for logFC in the legend. Default is "logFC".
#' @param legend_p_value_name Character. Label to use for p-value in the legend. Default is "FDR".
#' @param feature_name Character. Column name in DEmat for gene names. Default is "gene".
#' @param do.expm1 Logical. If TRUE, apply expm1 transformation to expression data. Default is FALSE.
#' @param color.use Character vector. Colors for significant and non-significant points. Default is c("red", "grey").
#' @param p_threshold Numeric. Adjusted p-value threshold for significance. Default is 0.05.
#' @param FC_threshold Numeric. Absolute log2 fold change threshold for significance. Default is 0.25.
#' @param show.gene Logical. If TRUE, display gene labels on the plot. Default is FALSE.
#' @param topn_p Integer. Number of top genes to label by lowest p-value.
#' @param topn_FC Integer. Number of top genes to label by highest absolute fold change, per cluster.
#' @param add.gene.list Character vector. Additional genes to label.
#' @param add.gene.cover Integer. Number of random significant genes to add for labeling per cluster. Default is 5.
#' @param add.gene.cover.seed Integer. Random seed for selecting additional genes. Default is 123.
#' @param AI.friendly Logical. If TRUE, apply AI-friendly formatting to the plot. Default is FALSE.
#' @param text.size Numeric. Size of gene label text. Default is 3.
#' @param pt.size Numeric. Size of points in the plot. Default is 1.
#' @param legend.point.size Numeric. Size of legend points. Default is 3.
#' @param repel.max.overlaps Numeric. Maximum number of overlaps for ggrepel labels. Default is Inf.
#' @param min.segment.length Numeric. Minimum segment length for ggrepel labels. Default is 0.5.
#' @param max.iter Numeric. Maximum iterations for ggrepel. Default is 10000.
#' @param title Character. Plot title. Default is "".
#' @param ... Additional arguments passed to ggrepel::geom_text_repel.
#' @return A ggplot object showing a diagonal volcano plot comparing mean expression between two groups.
#' @export
volcanoplot2 <- function (object, DEmat, annotation, ident.1, ident.2, assay = "RNA",
    avg_logFC_name = "avg_logFC", p_val_adj_name = "p_val_adj",
    legend_logFC_name = 'logFC',
    legend_p_value_name = 'FDR',
    feature_name = "gene", do.expm1 = F, 
    color.use = c("red", "grey"),
    p_threshold = 0.05, FC_threshold = 0.25, 
    show.gene = F, topn_p = NULL, topn_FC = NULL, add.gene.list = NULL, 
    add.gene.cover = 5, add.gene.cover.seed = 123,
    AI.friendly = F,
    text.size = 3, pt.size = 1, legend.point.size = 3, 
    repel.max.overlaps = Inf, min.segment.length = 0.5, max.iter = 10000,
    title = "",...) {
  
    options(ggrepel.max.overlaps = 10)
    DEmat <- data.frame(gene = as.vector(DEmat[, feature_name]), 
                        avg_logFC = DEmat[, avg_logFC_name],
                        p_val_adj = DEmat[, p_val_adj_name], 
                        stringsAsFactors = F)
    DEmat$Significant <- ifelse(DEmat$p_val_adj < p_threshold & 
        (abs(DEmat$avg_logFC) > FC_threshold), paste0(legend_p_value_name," < ", 
        p_threshold, " and ",legend_logFC_name," > ", FC_threshold),
        "Not Significant")
    DEmat$cluster <- paste(ident.1, collapse = "-")
    DEmat$cluster[DEmat$avg_logFC < 0] <- paste(ident.2, collapse = "-")
    # calculate average expression per group
    df1 <- GetAssayData(object, assay = assay)[DEmat$gene, 
                                               object@meta.data[, annotation] %in% ident.1]
    df2 <- GetAssayData(object, assay = assay)[DEmat$gene, 
                                               object@meta.data[, annotation] %in% ident.2]
    if (do.expm1) {
      df1 <- expm1(df1)
      df2 <- expm1(df2)
    }
    plotdata <- data.frame(x = Matrix::rowMeans(df1), y = Matrix::rowMeans(df2), 
                           Significant = DEmat$Significant, 
                           stringsAsFactors = F)
    
    if (show.gene) {
      DEmat$show_gene_pos <- F
      if (!is.null(topn_p)) {
        topn_gene <- DEmat %>% top_n(topn_p, -abs(p_val_adj))
        DEmat$show_gene_pos <- DEmat$gene %in% topn_gene$gene
      }
      if (!is.null(topn_FC)) {
        topn_gene <- DEmat %>% group_by(cluster) %>% top_n(topn_FC, 
                                                           abs(avg_logFC))
        DEmat$show_gene_pos <- DEmat$gene %in% topn_gene$gene
      }
      
      if (!is.null(add.gene.list)) {
        DEmat$show_gene_pos <- DEmat$show_gene_pos | (DEmat$gene %in% 
                                                        add.gene.list)
      }
      # randomly select genes cover up and down 
      addgene <- c()
      for (i in unique(DEmat$cluster)) {
        set.seed(add.gene.cover.seed )
        sigenes <- DEmat[DEmat$cluster == i & DEmat$Significant != "Not Significant", 'gene']
        if (length(sigenes) == 0) {
          message('Not enough significant genes in ', i)
          next
        }
        gene <- sample(sigenes, add.gene.cover)
        addgene <- c(addgene, gene)
      }
      DEmat$show_gene_pos <- DEmat$show_gene_pos | (DEmat$gene %in% addgene)
      plotdata$label <- DEmat$gene
      plotdata$label[!DEmat$show_gene_pos] <- ""
    }else{
      DEmat$label <- ''
    }
    
    p <- ggplot(plotdata, aes(x, y, color = Significant)) + 
      geom_point(size = pt.size) + 
      scale_color_manual(values = color.use) + 
      theme_bw() + 
      xlab(paste0("Mean expression of ", paste(ident.1, collapse = "-"))) + 
      ylab(paste0("Mean expression of ", paste(ident.2, collapse = "-"))) + 
      ggtitle(title) + theme(legend.position = "bottom", 
                             panel.grid.major = element_line(color = NA),
                             panel.grid.minor = element_line(color = NA), 
                             plot.title = element_text(size = rel(1.5), 
                                                       hjust = 0.5))
    if (AI.friendly) {
      p <- ggAIplot(p)
    }
    p <- p + ggrepel::geom_text_repel(aes(x, y, label = label), 
                                      size = text.size,
                                      color = 'black',
                                      max.iter = max.iter,
                                      min.segment.length = min.segment.length,
                                      max.overlaps = repel.max.overlaps,
                                      ...)
    p <- p + guides(color = guide_legend(override.aes = list(size=legend.point.size)))
    return(p)
}
