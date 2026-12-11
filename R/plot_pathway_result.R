# Internal helper for GOplot(simplify.terms.word = TRUE).
# Collapse redundant GO terms WITHIN each celltype (terms shared across
# celltypes are kept, because the dotplot compares them).
# - identical GO ID in the same celltype -> duplicate, keep the most significant row
# - Jaccard similarity of cleaned Description word sets >= cutoff -> redundant
# - direction / dependence markers (positive vs negative, dependent vs
#   independent) are protected: terms differing there are never merged.
# Uses base R only, so it works without GOSemSim / GO.db / stringdist.
.simplify_go_terms_by_similarity <- function(GOmat, cutoff = 0.8, verbose = FALSE) {
  if (is.null(GOmat) || nrow(GOmat) < 2L) {
    return(GOmat)
  }
  if (!all(c("ID", "Description") %in% colnames(GOmat))) {
    warning("GOmat needs 'ID' and 'Description' columns; skip term simplification.",
            call. = FALSE)
    return(GOmat)
  }
  cutoff <- suppressWarnings(as.numeric(cutoff)[1])
  if (is.na(cutoff) || cutoff < 0 || cutoff > 1) {
    warning("simplify.cutoff must be in [0, 1]; using 0.8.", call. = FALSE)
    cutoff <- 0.8
  }

  ids <- as.character(GOmat$ID)
  ids[is.na(ids)] <- ""
  desc <- as.character(GOmat$Description)
  desc[is.na(desc)] <- ""
  pval <- if ("p.adjust" %in% colnames(GOmat)) {
    suppressWarnings(as.numeric(GOmat$p.adjust))
  } else {
    rep(1, nrow(GOmat))
  }
  pval[is.na(pval)] <- 1
  grp <- if ("celltype" %in% colnames(GOmat)) as.character(GOmat$celltype) else rep("", nrow(GOmat))
  grp[is.na(grp)] <- ""

  # Generic GO scaffolding words are dropped; direction words are deliberately kept.
  stopwords <- c("regulation", "regulatory", "regulator", "process", "biological",
                 "involved", "in", "of", "the", "and", "to", "a", "an", "by",
                 "for", "with", "from", "on", "at", "via", "or")
  clean_tokens <- function(x) {
    w <- strsplit(gsub("[^a-z0-9]+", " ", tolower(x)), " +")[[1]]
    unique(w[!w %in% stopwords & nzchar(w)])
  }
  tokens <- lapply(desc, clean_tokens)

  polarity <- function(x) {
    w <- strsplit(gsub("[^a-z]+", " ", tolower(x)), " +")[[1]]
    pos <- any(w %in% c("positive", "increase", "increased", "increases", "increasing",
                        "activate", "activated", "activation", "stimulate", "stimulated",
                        "stimulation", "enhance", "enhanced", "enhancement", "induce", "induced"))
    neg <- any(w %in% c("negative", "decrease", "decreased", "decreases", "decreasing",
                        "inhibit", "inhibited", "inhibition", "inhibitory", "repress",
                        "repressed", "repression", "suppress", "suppressed", "suppression"))
    direction <- if (pos && !neg) "+" else if (neg && !pos) "-" else ""
    dependence <- if ("dependent" %in% w) "dep" else if ("independent" %in% w) "indep" else ""
    paste0(direction, dependence)
  }
  polar <- vapply(desc, polarity, "")

  jaccard <- function(a, b) {
    if (length(a) == 0L || length(b) == 0L) return(0)
    length(intersect(a, b)) / length(union(a, b))
  }

  drop <- rep(FALSE, nrow(GOmat))
  for (g in unique(grp)) {
    idx <- which(grp == g)
    if (length(idx) < 2L) next
    # Keep the most significant term of a redundant set.
    idx <- idx[order(pval[idx], ids[idx], method = "radix")]
    kept <- integer(0)
    for (i in idx) {
      same_id <- nzchar(ids[i]) && length(kept) > 0L && any(ids[kept] == ids[i])
      peers <- kept[polar[kept] == polar[i]]
      sim <- if (length(peers)) {
        max(vapply(peers, function(k) jaccard(tokens[[k]], tokens[[i]]), 0))
      } else {
        0
      }
      if (same_id || sim >= cutoff) {
        drop[i] <- TRUE
      } else {
        kept <- c(kept, i)
      }
    }
  }
  out <- GOmat[!drop, , drop = FALSE]
  if (isTRUE(verbose)) {
    message("simplify.terms.word: removed ", sum(drop), " of ", nrow(GOmat),
            " GO terms (cutoff = ", cutoff, "; within-celltype).")
  }
  out
}

# Internal helper for GOplot(simplify.terms = TRUE).
# Use clusterProfiler::simplify() (Wang semantic similarity, GOSemSim) to drop
# redundant GO terms. Simplification is done WITHIN each celltype so terms
# shared across celltypes survive; each ontology (BP/MF/CC) is handled
# separately. duplicate GO IDs in one celltype keep only the best p.adjust.
.simplify_go_terms_by_semantics <- function(GOmat, cutoff = 0.7, verbose = FALSE) {
  if (is.null(GOmat) || nrow(GOmat) < 2L) {
    return(GOmat)
  }
  need <- c("ID", "Description", "p.adjust")
  if (!all(need %in% colnames(GOmat))) {
    warning("GOmat needs 'ID', 'Description' and 'p.adjust' columns; skip simplification.",
            call. = FALSE)
    return(GOmat)
  }
  for (pkg in c("clusterProfiler", "GOSemSim", "GO.db")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("simplify.terms = TRUE requires package '", pkg, "'.", call. = FALSE)
    }
  }
  cutoff <- suppressWarnings(as.numeric(cutoff)[1])
  if (is.na(cutoff) || cutoff < 0 || cutoff > 1) {
    warning("simplify.cutoff must be in [0, 1]; using 0.7.", call. = FALSE)
    cutoff <- 0.7
  }

  ids <- as.character(GOmat$ID)
  ids[is.na(ids)] <- ""
  padj <- suppressWarnings(as.numeric(GOmat$p.adjust))
  padj[is.na(padj)] <- 1
  uids <- unique(ids[nzchar(ids)])
  z <- tryCatch(GO.db::GOTERM[uids], error = function(e) list())
  ont <- vapply(uids, function(id) {
    t <- z[[id]]
    if (is.null(t)) NA_character_ else as.character(t@Ontology)
  }, "")
  names(ont) <- uids

  grp <- if ("celltype" %in% colnames(GOmat)) as.character(GOmat$celltype) else rep("", nrow(GOmat))
  grp[is.na(grp)] <- ""
  drop <- rep(FALSE, nrow(GOmat))

  for (g in unique(grp)) {
    idx <- which(grp == g & nzchar(ids))
    if (length(idx) < 2L) next
    # exact ID duplicates in one celltype: keep the most significant row
    idx <- idx[order(padj[idx], ids[idx], method = "radix")]
    dup <- duplicated(ids[idx])
    drop[idx[dup]] <- TRUE
    idx <- idx[!dup]
    if (length(idx) < 2L) next

    for (o in unique(ont[ids[idx]])) {
      if (is.na(o) || !o %in% c("BP", "MF", "CC")) next
      subidx <- idx[!is.na(ont[ids[idx]]) & ont[ids[idx]] == o]
      if (length(subidx) < 2L) next
      e <- methods::new("enrichResult",
        result = GOmat[subidx, , drop = FALSE],
        pvalueCutoff = 1, pAdjustMethod = "BH", qvalueCutoff = 1,
        organism = "", ontology = o, gene = "", keytype = "SYMBOL",
        universe = "", gene2Symbol = "", geneSets = list(), readable = FALSE,
        termsim = matrix(numeric(0), 0, 0), method = "Wang", dr = list())
      simple <- tryCatch(
        clusterProfiler::simplify(e, cutoff = cutoff, by = "p.adjust",
                                  select_fun = min, measure = "Wang"),
        error = function(err) {
          warning("GO simplification failed for celltype '", g, "' ontology ", o,
                  ": ", conditionMessage(err), call. = FALSE)
          e
        })
      kept <- as.character(simple@result$ID)
      drop[subidx[!ids[subidx] %in% kept]] <- TRUE
    }
  }

  out <- GOmat[!drop, , drop = FALSE]
  if (isTRUE(verbose)) {
    message("simplify.terms (Wang): removed ", sum(drop), " of ", nrow(GOmat),
            " GO terms (cutoff = ", cutoff, "; within-celltype).")
  }
  out
}

#' Bar plot of GO enrichment results.
#'
#' Creates a ggplot bar chart from a GO enrichment result table.
#'
#' @param data A data.frame of GO enrichment results, typically the output of
#'   \code{clusterGO()} or \code{clusterKEGG()}. Must contain columns
#'   \code{ID}, \code{Description} and \code{p.adjust}.
#' @return A \code{ggplot} object.
#' @export
GObarplot <- function (data) {
  data$terms <- paste0(data$ID, ": ", data$Description)
  data$logadjp <- -log10(data$p.adjust)
  data$logp <- -log10(data$pvalue)
  data <- data[order(data$logp), ]
  data$terms <- factor(data$terms, levels = unique(data$terms))
  p <- ggplot(data, aes(terms, logp, fill = logp)) + geom_hline(yintercept = c(2, 
                                                                               4), color = "grey") + geom_bar(stat = "identity", width = 0.7) + 
    coord_flip() + theme_bw() + theme(panel.grid.major = element_line(colour = NA), 
                                      panel.grid.minor = element_line(colour = NA), axis.ticks.y = element_blank(), 
                                      legend.position = "none") + scale_x_discrete(position = "top") + 
    scale_fill_gradientn(colours = c("#F4A460", "#D2691E", 
                                     "#8B4513")) + ylab("-log10(P)") + xlab("")
  return(p)
}

#' Heatmap of GO enrichment.
#'
#' @param GOmat Result of GO enrichment from clusterGO.
#' @param show.top.term Number of top GO terms of each cluster showed in dotplot.
#' @param log.adj.P Show -log(adjust p value) instead of adjust p value.
#' @param cell.order Cell order showed in dotplot.
#' @param term.order GO terms order showed in dotplot.
#' @param coord_flip Parameter in ggplot.
#' @param text.y.size Text size of GO terms.
#' @param text.x.size Text size of Celltypes.
#' @param color.use Color patterns used for showing p value.
#' @param legend.title.size Text size of legend title.
#' @param legend.text.size Text size of legend text.
#' @examples
#' markerlist <- FindAllMarkers(pbmc,only.pos = TRUE,logfc.threshold = 0.5)
#' GOmat <- clusterGO(markerlist)
#' GOheatmap(GOmat)
#' @export
#' @param log10.adj.P Parameter passed to the underlying implementation.
#' @param na.as Parameter passed to the underlying implementation.
#' @param grid.color Parameter passed to the underlying implementation.
#' @param max.length Integer. Maximum label length before wrapping.
#' @param method Parameter passed to the underlying implementation.
#' @param cluster_rows Parameter passed to the underlying implementation.
#' @param cluster_cols Parameter passed to the underlying implementation.
GOheatmap <- function (GOmat, show.top.term = 5, log10.adj.P = F, na.as = 0.05, 
    cell.order = NULL, term.order = NULL, coord_flip = F, color.use = NULL, 
    grid.color = "black", text.y.size = 8, text.x.size = 10, 
    legend.title.size = 10, legend.text.size = 10, max.length = 35, 
    method = c("pheatmap", "ggplot2")[2], cluster_rows = FALSE, 
    cluster_cols = FALSE) 
{
    if (is.null(GOmat$ID)) {
        GOmat$ID <- GOmat$Description
    }
    if (is.null(GOmat$celltype) & "cluster" %in% colnames(GOmat)) {
        GOmat$celltype <- GOmat$cluster
    }
    if (is.null(GOmat$celltype) & "Celltype" %in% colnames(GOmat)) {
        GOmat$celltype <- GOmat$Celltype
    }
    topnGO <- GOmat %>% group_by(celltype) %>% top_n(show.top.term, 
        -p.adjust)
    plot.go.id <- unique(topnGO$ID)
    plotdata <- topnGO[topnGO$ID %in% plot.go.id, ]
    plotdata <- plotdata[, c("Description", "p.adjust", "celltype", 
        "GeneRatio")]
    plotdata$log.p.adjust <- round(-log10(plotdata$p.adjust), 2)
    plotdata$log.p.adjust[plotdata$p.adjust > na.as] <- 0
    plotdata$GeneRatio <- round(as.numeric(gsub("\\/.*$", "", 
        plotdata$GeneRatio))/as.numeric(gsub("^.*\\/", "", plotdata$GeneRatio)), 
        2)
    colnames(plotdata) <- c("GO_term", "adjust.P", "Celltype", 
        "GeneRatio", "log.adj.P")
    plotdata1 <- plotdata[, c("GO_term", "Celltype", "adjust.P")]
    pos <- duplicated(plotdata1[, c("GO_term", "Celltype")])
    if (sum(pos) > 0) {
        message("Duplicated pathways in same celltype were found.")
    }
    plotdata1 <- plotdata1[!pos, ]
    ddata <- dcast(plotdata1, GO_term ~ Celltype, value.var = "adjust.P")
    ddata[is.na(ddata)] <- na.as
    matm <- melt(ddata, id.vars = "GO_term", measure.vars = colnames(ddata)[-1], 
        variable.name = "Celltype", value.name = "adjust.P")
    rownames(ddata) <- ddata$GO_term
    ddata <- ddata[-1]
    if (!is.null(cell.order)) {
        pos <- cell.order %in% colnames(ddata)
        if (sum(!pos) > 0) {
            warning("Cell types from cell_order are not in enrichment data: \n", 
                paste0(cell.order[!pos], collapse = ", "))
        }
        cell.order <- cell.order[pos]
        plotdata$Celltype <- factor(plotdata$Celltype, levels = cell.order)
        matm$Celltype <- factor(matm$Celltype, levels = cell.order)
        matm <- matm %>% arrange(Celltype, adjust.P)
        topnGO$celltype <- factor(topnGO$celltype, levels = cell.order)
        ddata <- ddata[, cell.order]
    }
    else {
        plotdata$Celltype <- factor(plotdata$Celltype, levels = unique(topnGO$celltype))
        matm$Celltype <- factor(matm$Celltype, levels = unique(topnGO$celltype))
        ddata <- ddata[, unique(as.vector(topnGO$celltype))]
    }
    if (!is.null(term.order)) {
        pos <- term.order %in% rownames(ddata)
        if (sum(!pos) > 0) {
            warning("Terms from term.order are not in enrichment data: \n", 
                paste0(term.order[!pos], collapse = ", "))
        }
        term.order <- term.order[pos]
        plotdata$GO_term <- factor(plotdata$GO_term, levels = term.order)
        matm$GO_term <- factor(matm$GO_term, levels = term.order)
        ddata <- ddata[term.order, ]
    }
    else {
        plotdata$GO_term <- factor(plotdata$GO_term, levels = rev(unique(topnGO$Description)))
        topnGO <- topnGO %>% arrange(celltype, p.adjust)
        matm$GO_term <- factor(matm$GO_term, levels = rev(unique(topnGO$Description)))
        ddata <- ddata[rev(unique(as.vector(topnGO$Description))), 
            ]
    }
    if (!is.null(color.use)) {
        color.use1 <- color.use
        color.use2 <- color.use
    }
    else {
        color.use2 <- c(RColorBrewer::brewer.pal(11, "RdYlBu")[1], 
            RColorBrewer::brewer.pal(11, "RdYlBu")[3], RColorBrewer::brewer.pal(11, 
                "RdYlBu")[6:11])
        color.use1 <- rev(scPalette_heatmap_bar())
    }
    if (method == "ggplot2") {
        mytheme <- theme(plot.title = element_blank(), axis.title = element_blank(), 
            axis.ticks.length = unit(0.3, "cm"), axis.text = element_text(family = "ArialMT", 
                size = text.y.size), axis.text.x = element_text(angle = 90, 
                vjust = 0.5, hjust = 1, size = text.x.size), 
            legend.title = element_text(family = "ArialMT", size = legend.title.size), 
            legend.text = element_text(family = "ArialMT", size = legend.text.size), 
            legend.background = element_rect(fill = "transparent"), 
            plot.margin = unit(c(1, 1, 1, 5), "cm"))
        if (log10.adj.P) {
            matm$log.adj.P <- round(-log10(matm$adjust.P), 2)
            matm$log.adj.P[matm$adjust.P > na.as] <- 0
            p <- ggplot(matm, aes(Celltype, GO_term)) + geom_tile(aes(fill = log.adj.P), 
                colour = grid.color) + scale_fill_gradientn(name = "-log10(adjust P)", 
                colors = color.use1) + mytheme
        }
        else {
            p <- ggplot(matm, aes(Celltype, GO_term)) + geom_tile(aes(fill = adjust.P), 
                colour = grid.color) + scale_fill_gradientn(colors = color.use2) + 
                mytheme
        }
        p <- p + scale_y_discrete(labels = function(x) stringr::str_wrap(x, 
            width = max.length))
        return(p)
    }
    else if (method == "pheatmap") {
        return(pheatmap::pheatmap(ddata, color = color.use2, 
            cluster_rows = cluster_rows, cluster_cols = cluster_cols))
    }
}

#' Dotplot of GO enrichment.
#'
#' Plots the top enriched GO terms per cell type. Redundant terms can optionally
#' be collapsed either by semantic similarity (\code{clusterProfiler::simplify})
#' or by overlap of cleaned Description words (base R, Jaccard index).
#'
#' @param GOmat A data.frame of GO enrichment results from \code{clusterGO},
#'   containing at least \code{ID}, \code{Description}, \code{celltype},
#'   \code{p.adjust} and \code{GeneRatio}.
#' @param show.top.term Integer. Number of top GO terms shown per cell type.
#' @param same_rank_pick_one Logical. If \code{TRUE}, keep exactly
#'   \code{show.top.term} terms per cell type instead of using \code{top_n}
#'   (which can return ties).
#' @param simplify.terms Logical. If \code{TRUE}, remove semantically redundant
#'   GO terms with \code{clusterProfiler::simplify} (Wang similarity). Requires
#'   \pkg{clusterProfiler}, \pkg{GOSemSim} and \pkg{GO.db}.
#' @param simplify.terms.word Logical. If \code{TRUE}, remove redundant GO terms
#'   by Jaccard similarity of cleaned \code{Description} words. Base R only;
#'   direction and dependence markers are protected from merging.
#' @param simplify.cutoff Numeric. Similarity cutoff shared by both simplifiers:
#'   default 0.7 for semantic similarity and 0.8 for word overlap (see details
#'   in the internal helpers).
#' @param simplify.verbose Logical. If \code{TRUE}, report how many GO terms
#'   were removed by simplification.
#' @param log.adj.P Logical. If \code{TRUE}, show \code{-log10(p.adjust)}
#'   instead of the adjusted p-value.
#' @param cell.order Character vector. Order of cell types on the x-axis.
#' @param term.order Character vector. Order of GO terms on the y-axis.
#' @param coord_flip Logical. If \code{TRUE}, flip the plot coordinates.
#' @param color.use Character vector. Colors used for the p-value gradient.
#' @param max.length Integer. Maximum width (characters) of wrapped GO term
#'   labels on the y-axis.
#' @param yaxis.lineheight Numeric. Line height of y-axis text.
#' @param text.y.size Numeric. Font size of GO term labels.
#' @param text.x.size Numeric. Font size of cell type labels.
#' @param legend.title.size Numeric. Font size of the legend title.
#' @param legend.text.size Numeric. Font size of the legend text.
#' @param plot.margin A \code{grid::unit} vector of length 4 giving plot margins.
#' @return A \code{ggplot} dotplot of the selected GO terms.
#' @examples
#' markerlist <- FindAllMarkers(pbmc, only.pos = TRUE, logfc.threshold = 0.5)
#' GOmat <- clusterGO(markerlist)
#' GOplot(GOmat)
#' @export
GOplot <- function(
  GOmat,
  show.top.term = 5,
  same_rank_pick_one = F,
  simplify.terms = F,
  simplify.terms.word = F,
  simplify.cutoff = 0.7,
  simplify.verbose = F,
  log.adj.P = F,
  cell.order = NULL,
  term.order = NULL,
  coord_flip = F,
  color.use = NULL,
  max.length = 100,
  yaxis.lineheight = 0.5,
  text.y.size = 8,
  text.x.size = 10,
  legend.title.size = 10,
  legend.text.size = 10,
  plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm")){
  if (isTRUE(simplify.terms.word)) {
    GOmat <- .simplify_go_terms_by_similarity(
      GOmat, cutoff = simplify.cutoff, verbose = simplify.verbose)
  }
  if (isTRUE(simplify.terms)) {
    GOmat <- .simplify_go_terms_by_semantics(
      GOmat, cutoff = simplify.cutoff, verbose = simplify.verbose)
  }
  topnGO <- GOmat %>% group_by(celltype) %>% top_n(show.top.term,-p.adjust)
  if (same_rank_pick_one) {
    topnGO <- topnGO %>% group_by(celltype) %>% dplyr::slice(1:show.top.term)
  }
  plot.go.id<- unique(topnGO$ID)
  plotdata <- GOmat[GOmat$ID %in% plot.go.id,]
  plotdata <- plotdata[,c('Description','p.adjust','celltype',"GeneRatio")]
  plotdata$log.p.adjust <- round(-log10(plotdata$p.adjust),2)
  plotdata$log.p.adjust[plotdata$p.adjust > 0.05] <- 0
  plotdata$GeneRatio <- round(as.numeric(gsub('\\/.*$','',
                                              plotdata$GeneRatio)) / as.numeric(gsub('^.*\\/','',plotdata$GeneRatio)),2)
  colnames(plotdata) <- c('GO_term','adjust.P','Celltype','GeneRatio','log.adj.P')
  if(!is.null(cell.order)){
    plotdata$Celltype <- factor(plotdata$Celltype,levels = cell.order)
  }else{
    plotdata$Celltype <- factor(plotdata$Celltype,levels = unique(topnGO$celltype))
  }
  if(!is.null(term.order)){
    plotdata$GO_term <- factor(plotdata$GO_term,levels = term.order)
  }else{
    plotdata$GO_term <- factor(plotdata$GO_term,levels = rev(unique(topnGO$Description)))
  }
  if (!is.null(color.use)){
    color.use <- color.use
  }else{
    color.use <- RColorBrewer::brewer.pal(11,"RdYlBu")
  }
  legend.title <- 'adjust P value'
  if (log.adj.P) {
    p <- ggplot(plotdata, aes(x=Celltype, y=GO_term, colour = log.adj.P, size=GeneRatio))
    color.use <- rev(RColorBrewer::brewer.pal(11,"RdYlBu"))
    legend.title = '-log10(adj P)'
  }else{
    p <- ggplot(plotdata, aes(x=Celltype, y=GO_term, colour = adjust.P, size=GeneRatio))
  }
  mytheme <- theme(#plot.title = element_blank(),
                   #element_text(family="ArialMT", size=25, hjust = 0.5),
                   #panel.grid= element_blank(),
                   axis.title = element_blank(),
                   axis.ticks.length = unit(0.1, "cm"),
                   axis.text.y=element_text(family="ArialMT", size = text.y.size, lineheight = yaxis.lineheight),
                   axis.text.x=element_text(angle=90, vjust=0.5, hjust=1,size= text.x.size),
                   legend.title=element_text(family="ArialMT", size=legend.title.size),
                   legend.text=element_text(family="ArialMT", size=legend.text.size),
                   legend.background=element_rect(fill="transparent"),
                   plot.margin = plot.margin)
  p <- p + geom_point() +
    scale_color_gradientn(name=legend.title, colors=color.use) +
    guides(size=guide_legend(title="GeneRatio")) +theme_bw() +
    mytheme
  p <- p + scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = max.length))
  if (coord_flip) {
    p <- p + coord_flip()
  }
  return(p)
}

#' Heatmap of GO enrichment.
#'
#' @param GOmat Result of GO enrichment from clusterGO.
#' @param show.top.term Number of top GO terms of each cluster showed in dotplot.
#' @param log.adj.P Show -log(adjust p value) instead of adjust p value.
#' @param cell.order Cell order showed in dotplot.
#' @param term.order GO terms order showed in dotplot.
#' @param coord_flip Parameter in ggplot.
#' @param text.y.size Text size of GO terms.
#' @param text.x.size Text size of Celltypes.
#' @param color.use Color patterns used for showing p value.
#' @param legend.title.size Text size of legend title.
#' @param legend.text.size Text size of legend text.
#' @examples
#' markerlist <- FindAllMarkers(pbmc,only.pos = TRUE,logfc.threshold = 0.5)
#' GOmat <- clusterGO(markerlist)
#' GOheatmap(GOmat)
#' @export

#' Bar plot to show the result of all clusters' GESA.
#' 
#' @examples
#' DEG_GSEA <- parallel::mclapply(levels(Idents(pbmc)), function(x) {
#' mmk <- FindMarkers(pbmc, ident.1 = x, test.use = 'wilcox',
#'                    min.pct = 0.25,logfc.threshold = 0)
#' mmk$gene <- rownames(mmk)
#' mmk$cluster <- x
#' mmk$cluster[mmk$avg_logFC < 0] <- paste0(x,'_Others')
#' mmk
#' }, mc.cores = 10)
#' names(DEG_GSEA) <- levels(Idents(pbmc))
#' gsealist <- GSEA_all(DEG_GSEA, category = 'C2',subcategory = NULL, n.cores = 10)
#' fgsea_df <- do.call(rbind, gsealist)
#' GSEA_all_plot(fgsea_df, show.num = 3)
#' 
#' @export
#' @param fgsea_df A data.frame of fGSEA results.
#' @param only.pos Logical. Keep only positive fold changes.
#' @param color.use Character vector. Colors for plotting.
#' @param show.num Integer. Number of top items to show.
#' @param pvalue Parameter passed to the underlying implementation.
#' @param text.gap Parameter passed to the underlying implementation.
#' @param title Character. Plot title.
GSEA_all_plot <- function (fgsea_df, only.pos = T, color.use = NULL, show.num = 15, 
    pvalue = 0.05, text.gap = 0.1, title = NULL) 
{
    if (only.pos) {
        fgsea_df <- fgsea_df[fgsea_df$NES > 0, ]
    }
    df <- fgsea_df %>% group_by(celltype) %>% filter(pval < pvalue) %>% 
        arrange(desc(abs(NES))) %>% top_n(n = show.num, wt = NES) %>% 
        mutate(pathway = tidytext::reorder_within(pathway, NES, 
            celltype))
    df$hjust <- ifelse(df$NES > 0, 1, 0)
    df$ypos <- ifelse(df$NES < 0, text.gap, -text.gap)
    if (is.null(color.use)) {
        color.use <- scPalette2(length(unique(df$celltype)))
    }
    p <- ggplot(df, aes(pathway, NES, label = pathway, hjust = hjust)) + 
        geom_col(aes(fill = celltype)) + coord_flip() + facet_grid(rows = vars(celltype), 
        scales = "free", space = "free") + labs(x = "", y = "Normalized Enrichment Score", 
        title = title) + theme_classic() + scale_fill_manual(values = color.use, 
        name = "Cell types") + theme(legend.position = "top", 
        strip.text = element_blank())
    p <- p + tidytext::scale_x_reordered()
    if (any(df$NES < 0)) {
        p <- p + geom_text(aes(y = ypos), colour = "black", size = 3) + 
            scale_x_discrete(breaks = NULL) + theme(axis.line.y = element_blank())
    }
    return(p)
}

#' pairs barplot showing the result of GESA.
#' 
#' @examples 
#' celltype_1 <- 'CD8 T'
#' celltype_2 <- 'NK'
#' DEG_pair <- FindMarkers(pbmc, ident.1 = celltype_1, ident.2 = celltype_2, min.pct = 0.25, logfc.threshold = 0)
#' DEG_pair$gene <- rownames(DEG_pair)
#' DEG_pair$cluster <- celltype_1
#' DEG_pair$cluster[DEG_pair$avg_logFC < 0] <- celltype_2
#' 
#' GSEA_KEGG <- GSEA_pair(DEG_pair, category = 'C2', subcategory = 'KEGG')
#' GSEA_KEGG <- GSEA_KEGG[GSEA_KEGG$padj < 0.05, ]
#' GSEA_C2 <- GSEA_pair(DEG_pair, category = 'C2', subcategory = NULL)
#' GSEA_C2 <- GSEA_C2[GSEA_C2$padj < 0.05, ]
#' 
#' GSEA_pair_plot(GSEA_C2)
#' 
#' @export
#' @param fgsea_df A data.frame of fGSEA results.
#' @param show.num Integer. Number of top items to show.
#' @param pvalue.adj Numeric. Adjusted p-value cutoff.
#' @param text.gap Parameter passed to the underlying implementation.
#' @param text.max.length Integer. Maximum text length before wrapping.
#' @param bar.width Parameter passed to the underlying implementation.
#' @param text.lineheight Parameter passed to the underlying implementation.
#' @param text.size Numeric. Text size.
#' @param show.gene.on.bar Parameter passed to the underlying implementation.
#' @param gene.max.length Integer. Maximum gene-list length before truncation.
#' @param gene.size Parameter passed to the underlying implementation.
#' @param gene.gap Parameter passed to the underlying implementation.
#' @param color Character vector. Colors for plotting.
#' @param title Character. Plot title.
#' @param legend.title Parameter passed to the underlying implementation.
GSEA_pair_plot <- function (fgsea_df, show.num = 15, pvalue.adj = 0.05,
                            text.gap = 0.1, text.max.length = 50, 
                            bar.width = 0.8, text.lineheight = 0.6, text.size = 3,
                            show.gene.on.bar = F, gene.max.length = 10, 
                            gene.size = 3, gene.gap = 0.1,
                            color = NULL, 
                            title = NULL, legend.title = NULL) {
  df <- fgsea_df %>% group_by(celltype) %>% arrange(desc(abs(NES))) %>% 
    filter(padj < pvalue.adj) %>% top_n(n = show.num, wt = NES)
  df$hjust <- ifelse(df$NES > 0, 1, 0)
  df$hjust.gene <- ifelse(df$NES > 0, 0, 1)
  df$ypos <- ifelse(df$NES < 0, text.gap, -text.gap)
  df$ypos.gene <- ifelse(df$NES < 0, -gene.gap, gene.gap)
  if (is.null(color)) {
    color <- scPalette2(2)
  }
  df$pathway <- sapply(df$pathway, function(x) text_multi_lines(x,text.max.length = text.max.length))
  p <- ggplot(df, aes(reorder(pathway, NES), NES, label = pathway, 
                      hjust = hjust)) + 
    geom_col(aes(fill = celltype), width = bar.width) + coord_flip() + 
    labs(x = "", y = "Normalized Enrichment Score", title = title) + 
    theme_classic() + scale_fill_manual(values = color, 
                                        name = legend.title) + 
    theme(legend.position = "top")
  if (any(df$NES < 0)) {
    p <- p + geom_text(aes(y = ypos), 
                       colour = "black", size = text.size, 
                       lineheight = text.lineheight) + 
      scale_x_discrete(breaks = NULL) + theme(axis.line.y = element_blank())
  }
  if (show.gene.on.bar) {
    p$data$leadingEdge <- sapply(p$data$leadingEdge, function(x) {
      text_ellipsis(x,gene.max.length = gene.max.length)})
    p <- p + geom_text(aes(y = ypos.gene, label = leadingEdge, hjust = hjust.gene), 
                       colour = "black", size = gene.size, 
                       lineheight = text.lineheight)
      
  }
  return(p)
}

#' Convert string to multi lines.
#' 
#' @export
#' @param string Character string to process.
#' @param text.max.length Integer. Maximum text length before wrapping.
text_multi_lines <- function(string, text.max.length = 50) {
  char_num <- nchar(string)
  if (char_num < text.max.length) {
    return(string)
  }
  strlist <- strsplit(string, split = ' ')[[1]]
  len_per_word <- sapply(strlist, function(x) nchar(x))
  new_string <- c()
  cumlen <- 0
  for(i in 1:length(strlist)) {
    cumlen <- cumlen + len_per_word[i]
    if (cumlen < text.max.length) {
      new_string <- c(new_string, strlist[i])
      new_string <- paste(new_string, collapse = ' ')
    }else{
      new_string <- paste0(new_string, '\n', strlist[i])
      cumlen <- len_per_word[i]
    }
  }
  return(new_string)
}
#' Convert string to ellipsis.
#' 
#' @export
#' @param string Character string to process.
#' @param gene.max.length Integer. Maximum gene-list length before truncation.
#' @param sep Parameter passed to the underlying implementation.
#' @param replaceby Parameter passed to the underlying implementation.
text_ellipsis <- function(string, gene.max.length = 5, sep = ',', replaceby = '...') {
  genelist <- strsplit(string, split = sep)[[1]]
  gene_num <- length(genelist)
  if (gene_num > gene.max.length) {
    genelist <- c(genelist[1:gene.max.length], replaceby)
  }
  new_string <- paste(genelist, collapse = sep)
  return(new_string)
}

#' GO bar plot
#' 
#' @export
#' @param GOmat A data.frame of GO enrichment results.
#' @param color.use Character vector. Colors for plotting.
#' @param show.num Integer. Number of top items to show.
#' @param p.adjust.cutoff Numeric. Adjusted p-value cutoff.
#' @param text.gap Parameter passed to the underlying implementation.
#' @param top.p.adjust Parameter passed to the underlying implementation.
#' @param title Character. Plot title.
GO_all_plot <- function(GOmat,color.use = NULL,
                        show.num = 15, p.adjust.cutoff = 0.05, text.gap = 0.1,
                        top.p.adjust = 1e-30,
                        title = NULL
) {
  GOmat$p.adjust[GOmat$pvalue < top.p.adjust] <- top.p.adjust
  GOmat$log10_p_adj <- -log10(GOmat$p.adjust)
  df <- GOmat %>% group_by(celltype) %>% filter(p.adjust < p.adjust.cutoff) %>%
    arrange(desc(log10_p_adj)) %>% top_n(n = show.num, wt = log10_p_adj) %>%
    mutate(Description = tidytext::reorder_within(Description, log10_p_adj, celltype))
  df$hjust <- ifelse(df$log10_p_adj > 0, 1, 0)
  df$ypos <- ifelse(df$log10_p_adj < 0, text.gap, -text.gap)
  if (is.null(color.use)) {
    color.use <- scPalette2(length(unique(df$celltype)))
  }
  p <- ggplot(df, aes(Description,log10_p_adj, label = Description, hjust = hjust)) +
    geom_col(aes(fill = celltype)) +
    coord_flip() +
    facet_grid(rows = vars(celltype), scales = "free",space = "free") +
    labs(x="", y="-log10(adjust P value)",title = title) +
    theme_classic() +
    scale_fill_manual(values = color.use, name = 'Cell types') +
    theme(legend.position = "top",
          strip.text = element_blank())
  p <- p + tidytext::scale_x_reordered()
  if (any(df$log10_p_adj < 0)) {
    p <- p + geom_text(aes(y = ypos), colour = 'black', size = 3) +
      scale_x_discrete(breaks = NULL) +
      theme(axis.line.y = element_blank())
  }
  return(p)
}
#' pairs barplot showing the result of GO.
#' 
#' 
#' @export
#' @param GOmat A data.frame of GO enrichment results.
#' @param show.num Integer. Number of top items to show.
#' @param pvalue.adj Numeric. Adjusted p-value cutoff.
#' @param text.gap Parameter passed to the underlying implementation.
#' @param top.p.adjust Parameter passed to the underlying implementation.
#' @param text.max.length Integer. Maximum text length before wrapping.
#' @param bar.width Parameter passed to the underlying implementation.
#' @param text.lineheight Parameter passed to the underlying implementation.
#' @param text.size Numeric. Text size.
#' @param show.gene.on.bar Parameter passed to the underlying implementation.
#' @param gene.max.length Integer. Maximum gene-list length before truncation.
#' @param gene.size Parameter passed to the underlying implementation.
#' @param gene.gap Parameter passed to the underlying implementation.
#' @param color Character vector. Colors for plotting.
#' @param plot.title Logical. Whether to draw the corresponding plot.
#' @param legend.title Parameter passed to the underlying implementation.
GO_pair_plot <- function (GOmat,
                          show.num = 15, pvalue.adj = 0.05, text.gap = 0.1,
                          top.p.adjust = 1e-30, text.max.length = 50, 
                          bar.width = 0.8, text.lineheight = 0.6, text.size = 3,
                          show.gene.on.bar = F, gene.max.length = 10, 
                          gene.size = 3, gene.gap = 0.1,
                          color = NULL, 
                          plot.title = NULL, legend.title = NULL) {
  GOmat$p.adjust[GOmat$pvalue < top.p.adjust] <- top.p.adjust
  GOmat$log10_p_adj <- -log10(GOmat$p.adjust)
  pos <- GOmat$celltype == unique(GOmat$celltype)[1]
  GOmat$log10_p_adj[pos] <- -GOmat$log10_p_adj[pos]
  df <- GOmat %>% group_by(celltype) %>% 
    filter(p.adjust < pvalue.adj) %>%
    top_n(n = show.num, wt = abs(log10_p_adj)) %>% 
    arrange(desc(abs(log10_p_adj)))
  df <- df[order(df$celltype, df$p.adjust),]
  df$Description <- as.vector(df$Description)
  df$hjust <- ifelse(df$log10_p_adj > 0, 1, 0)
  df$ypos <- ifelse(df$log10_p_adj < 0, text.gap, -text.gap)
  df$hjust.gene <- ifelse(df$log10_p_adj > 0, 0, 1)
  df$ypos.gene <- ifelse(df$log10_p_adj < 0, -gene.gap, gene.gap)
  if (is.null(color)) {
    color <- scPalette2(2)
  }
  df$Description <- sapply(df$Description, function(x) {
    text_multi_lines(as.character(x), text.max.length = text.max.length)
    })
  df$Description <- factor(df$Description, levels = rev(unique(df$Description)))
  p <- ggplot(df, aes(Description, log10_p_adj, label = Description, 
                      hjust = hjust)) + 
    geom_col(aes(fill = celltype), width = bar.width) + coord_flip() + 
    labs(x = "", y = "-log10(adjust P value)", title = plot.title) + 
    theme_classic() + scale_fill_manual(values = color, 
                                        name = legend.title) + 
    theme(legend.position = "top")
  if (any(df$log10_p_adj < 0)) {
    p <- p + geom_text(aes(y = ypos), 
                       colour = "black", size = text.size, 
                       lineheight = text.lineheight) + 
      scale_x_discrete(breaks = NULL) + theme(axis.line.y = element_blank())
  }
  if (show.gene.on.bar) {
    p$data$geneID <- sapply(p$data$geneID, function(x) {
      text_ellipsis(x,gene.max.length = gene.max.length, sep = '/')})
    p <- p + geom_text(aes(y = ypos.gene, label = geneID, hjust = hjust.gene), 
                       colour = "black", size = gene.size, 
                       lineheight = text.lineheight)
    
  }
  return(p)
}
