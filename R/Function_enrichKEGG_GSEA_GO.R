# clusterProfiler-based Gene Set Enrichment Analysis
# These functions provide GSEA and KEGG pathway analysis using clusterProfiler and fgsea.
# Functions prefixed with 'cluster' use clusterProfiler; run_GSEA uses fgsea.

#' Gene set enrichment analysis using clusterProfiler::gseKEGG
#'
#' Runs KEGG gene set enrichment analysis (GSEA) on marker lists using clusterProfiler.
#' Converts gene symbols to ENTREZ IDs, performs GSEA, and maps results back to symbols.
#'
#' @param markerlist Data frame with gene symbols and log2 fold changes.
#' @param gene_colname Column name for gene symbols in markerlist. Default "gene".
#' @param log2FC_colname Column name for log2 fold changes. Default "avg_log2FC".
#' @param filter.gene.pattern Regex pattern to filter genes. Default NULL.
#' @param geneType Gene type for bitr conversion. Default "SYMBOL".
#' @param OrgDb Organism database. Default "org.Hs.eg.db".
#' @param organism KEGG organism code. Default "hsa".
#' @param minGSSize Minimum gene set size. Default 10.
#' @param maxGSSize Maximum gene set size. Default 500.
#' @param pvalueCutoff P-value cutoff. Default 0.05.
#' @param pAdjustMethod P-value adjustment method. Default "BH".
#' @param verbose Print progress messages. Default TRUE.
#' @param seed Random seed for reproducibility. Default FALSE.
#' @param return.gsea_obj Return gseaResult object instead of data.frame. Default FALSE.
#' @param by GSEA method, "fgsea" or "DOSE". Default "fgsea".
#' @param ... Additional parameters passed to clusterProfiler::gseKEGG.
#'
#' @return Data frame with KEGG GSEA results, or gseaResult object if return.gsea_obj=TRUE.
#' @export
clusterGseKEGG <- function (markerlist, 
                         gene_colname = 'gene', 
                         log2FC_colname = 'avg_log2FC',
                         filter.gene.pattern = NULL, 
                         geneType = "SYMBOL", OrgDb = "org.Hs.eg.db", 
                         organism = 'hsa',
                         minGSSize = 10,
                         maxGSSize = 500,
                         pvalueCutoff = 0.05,
                         pAdjustMethod = "BH",
                         verbose = TRUE,
                         seed = FALSE,
                         return.gsea_obj = FALSE,
                         by = "fgsea",
                         ...) 
{
  markerlist <- markerlist[,c(gene_colname, log2FC_colname)]
  colnames(markerlist) <- c('gene','avg_log2FC')
  if (!is.null(filter.gene.pattern)) {
    markerlist <- markerlist %>% filter(!grepl(filter.gene.pattern, 
                                               markerlist$gene))
  }
  
  if (geneType != 'ENTREZID') {
    eg <- clusterProfiler::bitr(markerlist$gene, fromType = geneType, 
                                toType = c("ENTREZID",geneType), OrgDb = OrgDb)
    eg$gene <- eg[,geneType]
    markerlist <- left_join(markerlist, eg)
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$ENTREZID
    genelist <- sort(genelist, decreasing = T)
  }else{
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$gene
    genelist <- sort(genelist, decreasing = T)
  }

  kegg_gsea <- gseKEGG(genelist,
                       organism = organism,
                       minGSSize = minGSSize,
                       maxGSSize = maxGSSize,
                       pvalueCutoff = pvalueCutoff,
                       pAdjustMethod = pAdjustMethod,
                       verbose = verbose,
                       seed = seed,
                       by = by,
                          ...)
  if (return.gsea_obj) return(kegg_gsea)
  df <- as.data.frame(kegg_gsea)
  if (nrow(df) == 0) {
    message("Warning: NO significant term found")
    return(df)
  }
  for (i in 1:nrow(df)) {
    if (is.na(df$core_enrichment[i])) next
    geneset <- strsplit(df$core_enrichment[i],'/')[[1]]
    df$core_enrichment[i] <- paste(eg[eg$ENTREZID %in% geneset, 'SYMBOL'], collapse = '/')
  }
  return(df)
}

#' Gene-Disease GSEA using DOSE::gseDO
#'
#' Runs Disease Ontology GSEA (HDO/HPO/MPO) on marker lists using DOSE.
#' Converts gene symbols to ENTREZ IDs and runs over-representation test.
#'
#' @param markerlist Data frame with gene symbols and log2 fold changes.
#' @param gene_colname Column name for gene symbols. Default "gene".
#' @param log2FC_colname Column name for log2 fold changes. Default "avg_log2FC".
#' @param filter.gene.pattern Regex pattern to filter genes. Default NULL.
#' @param geneType Gene type for bitr conversion. Default "SYMBOL".
#' @param OrgDb Organism database. Default "org.Hs.eg.db".
#' @param ont Disease ontology: "HDO", "HPO", or "MPO". Default "HDO".
#' @param organism Species: "hsa" or "mmu". Default "hsa".
#' @param exponent Weight exponent. Default 1.
#' @param minGSSize Minimum gene set size. Default 10.
#' @param maxGSSize Maximum gene set size. Default 500.
#' @param pvalueCutoff P-value cutoff. Default 0.05.
#' @param pAdjustMethod P-value adjustment method. Default "BH".
#' @param verbose Print progress messages. Default TRUE.
#' @param seed Random seed. Default FALSE.
#' @param return.gsea_obj Return gseaResult object. Default FALSE.
#' @param by GSEA method. Default "fgsea".
#' @param ... Additional parameters to DOSE::gseDO.
#'
#' @return Data frame with disease ontology enrichment results.
#' @export
clusterGSEA <- function (markerlist, 
                         gene_colname = 'gene', 
                         log2FC_colname = 'avg_log2FC',
                         filter.gene.pattern = NULL, 
                         geneType = "SYMBOL", OrgDb = "org.Hs.eg.db", 
                         ont = c("HDO", "HPO", "MPO"),
                         organism	= c("hsa", "mmu"),
                         exponent = 1,
                         minGSSize = 10,
                         maxGSSize = 500,
                         pvalueCutoff = 0.05,
                         pAdjustMethod = "BH",
                         verbose = TRUE,
                         seed = FALSE,
                         return.gsea_obj = FALSE,
                         by = "fgsea",
                         ...) 
{
  ont = match.arg(arg = ont, choices = c("HDO", "HPO", "MPO"))
  organism = match.arg(arg = organism, choices = c("hsa", "mmu"))
  markerlist <- markerlist[,c(gene_colname, log2FC_colname)]
  colnames(markerlist) <- c('gene','avg_log2FC')
  if (!is.null(filter.gene.pattern)) {
    markerlist <- markerlist %>% filter(!grepl(filter.gene.pattern, 
                                         markerlist$gene))
  }
  
  if (geneType != 'ENTREZID') {
    eg <- clusterProfiler::bitr(markerlist$gene, fromType = geneType, 
                                toType = c("ENTREZID",geneType), OrgDb = OrgDb)
    eg$gene <- eg[,geneType]
    markerlist <- left_join(markerlist, eg)
    markerlist <- markerlist[!is.na(markerlist$ENTREZID),]
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$ENTREZID
    genelist <- sort(genelist, decreasing = T)
  }else{
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$gene
    genelist <- sort(genelist, decreasing = T)
  }
  
  markers_gsea <- DOSE::gseDO(genelist,
                              ont = ont,
                              organism = organism,
                              exponent = exponent,
                              minGSSize = minGSSize,
                              maxGSSize = maxGSSize,
                              pvalueCutoff = pvalueCutoff,
                              pAdjustMethod = pAdjustMethod,
                              verbose = verbose,
                              seed = seed,
                              by = by,
                              ...)
  if (return.gsea_obj) return(markers_gsea)
  df <- as.data.frame(markers_gsea)
  if (nrow(df) == 0) {
    message("Warning: NO significant term found")
    return(df)
  }
  for (i in 1:nrow(df)) {
    if (is.na(df$core_enrichment[i])) next
    geneset <- strsplit(df$core_enrichment[i],'/')[[1]]
    df$core_enrichment[i] <- paste(eg[eg$ENTREZID %in% geneset, 'SYMBOL'], collapse = '/')
  }
  return(df)
}

#' Reactome pathway GSEA using fgsea
#'
#' Runs Reactome pathway enrichment analysis using the fgsea algorithm.
#' Converts gene symbols to ENTREZ IDs, runs fgsea against Reactome pathways,
#' and optionally collapses redundant pathways and converts leading edge genes to symbols.
#'
#' @param markerlist Data frame with gene symbols and log2 fold changes.
#' @param gene_colname Column name for gene symbols. Default "gene".
#' @param log2FC_colname Column name for log2 fold changes. Default "avg_log2FC".
#' @param filter.gene.pattern Regex pattern to filter genes. Default NULL.
#' @param geneType Gene type for bitr conversion. Default "SYMBOL".
#' @param OrgDb Organism database. Default "org.Hs.eg.db".
#' @param eps Boundary for p-value calculation. Default 1e-10.
#' @param minSize Minimum pathway size. Default 15.
#' @param maxSize Maximum pathway size. Default 500.
#' @param return.gsea_obj Return data.table instead of data.frame. Default TRUE.
#' @param return.symbol Convert leading edge ENTREZ IDs to symbols. Default TRUE.
#' @param reduce.pathways Collapse redundant pathways. Default FALSE.
#' @param padj.cutoff Adjusted p-value cutoff for filtering results. Default 0.05.
#' @param ... Additional parameters passed to fgsea::fgsea.
#'
#' @return Data frame or data.table with Reactome pathway enrichment results.
#' @export
run_GSEA <- function (markerlist, 
                     gene_colname = 'gene', 
                     log2FC_colname = 'avg_log2FC',
                     filter.gene.pattern = NULL, 
                     geneType = "SYMBOL", 
                     OrgDb = "org.Hs.eg.db", 
                     eps = 1e-10,
                     #nperm=1000, # only for  fgseaSimple function
                     minSize = 15,
                     maxSize = 500,
                     return.gsea_obj = TRUE,
                     return.symbol = TRUE,
                     reduce.pathways = FALSE,
                     padj.cutoff = 0.05,
                     ...) 
{
  markerlist <- markerlist[,c(gene_colname, log2FC_colname)]
  colnames(markerlist) <- c('gene','avg_log2FC')
  if (!is.null(filter.gene.pattern)) {
    markerlist <- markerlist %>% filter(!grepl(filter.gene.pattern, 
                                               markerlist$gene))
  }
  
  if (geneType != 'ENTREZID') {
    eg <- clusterProfiler::bitr(markerlist$gene, fromType = geneType, 
                                toType = c("ENTREZID",geneType), OrgDb = OrgDb)
    eg$gene <- eg[,geneType]
    markerlist <- left_join(markerlist, eg)
    markerlist <- markerlist[!is.na(markerlist$ENTREZID),]
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$ENTREZID
    genelist <- sort(genelist, decreasing = T)
  }else{
    genelist <- markerlist$avg_log2FC
    names(genelist) <- markerlist$gene
    genelist <- sort(genelist, decreasing = T)
  }
  pathways <- reactomePathways(names(genelist))
  fgseaRes <- fgsea::fgsea(pathways = pathways, 
                           stats = genelist,
                           minSize = minSize,
                           maxSize = maxSize,
                           eps = eps,
                           ...
  )
  fgseaRes <- fgseaRes[order(pval)][padj < padj.cutoff]
  if (reduce.pathways) {
    collapsedPathways <- collapsePathways(fgseaRes, pathways, genelist)
    fgseaRes <- fgseaRes[pathway %in% collapsedPathways$mainPathways][
      order(-NES), ]
  }
  fgseaRes <- fgseaRes[order(fgseaRes$padj),]
  df <- as.data.frame(fgseaRes)
  if (nrow(df) == 0) {
    message("Warning: NO significant term found")
    return(df)
  }
  if (return.symbol) {
    if (OrgDb == 'org.Hs.eg.db') {
      fgseaRes[, leadingEdge := mapIdsList(
        x=org.Hs.eg.db, 
        keys=leadingEdge,
        keytype="ENTREZID", 
        column="SYMBOL")]
    }else{
      fgseaRes[, leadingEdge := mapIdsList(
        x=org.Mm.eg.db, 
        keys=leadingEdge,
        keytype="ENTREZID", 
        column="SYMBOL")]
    }
  }
  
  if (return.gsea_obj) return(fgseaRes)
  df <- as.data.frame(fgseaRes)
  return(df)
}

