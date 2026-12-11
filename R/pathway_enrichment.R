#' List all categories available in MSigDB.
#'
#' @return A data.frame with columns: category (MSigDB category code),
#'   sub_category (sub-class abbreviations), and genesets (description of each category).
#' @export
list_all_GSEA_categories <- function () {
    df <- data.frame(category = c("H", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"), 
        sub_category = c("-", "-", "CGP,CP,BIOCARTA,KEGG,PID,REACTOME,WikiPathways", 
        "MIR,mkRDB,MIR_Legacy,TFT,GTRD,TFT_Legacy", "CGN,CM", 
        "GO,BP,CC,MF,HPO", "-", "ImmuneSigDB,VAX", "_"), genesets = c("hallmark gene sets", 
        "positional gene sets", "curated gene sets", "regulatory target gene sets", 
        "computational gene sets", "ontology gene sets", "oncogenic signature gene sets", 
        "immunologic signature gene sets", "cell type signature gene sets"), 
        stringsAsFactors = F)
    return(df)
}


#' Read GMT file from MSigDB and export as a data.frame.
#'
#' @param gmtfile Character. Path to the GMT file.
#' @return A data.frame with two columns: "Annotation" (pathway/term name) and
#'   "geneSymbol" (comma-separated list of genes in that term).
#' @export
readGMT <- function(gmtfile){
  x <- readLines(gmtfile)
  res <- strsplit(x, "\t")
  names(res) <- sapply(res, function(x) x[1])
  res <- lapply(res, function(x) paste(x[-c(1:2)], collapse = ','))
  db <- stack(res)
  db <- db[, c("ind", "values")]
  colnames(db) <- c("Annotation", "geneSymbol")
  return(db)
}


#' Hypergeometric test for gene set enrichment against MSigDB.
#'
#' Performs a hypergeometric test (using \code{phyper}) to evaluate over-representation
#' of a candidate gene list in each term of the selected MSigDB database.
#'
#' @param candidate Character vector. List of candidate genes (gene symbols).
#' @param N Integer. Total number of genes in the background (universe).
#' @param dbname Character vector. Names of MSigDB databases to query (e.g.,
#'   \code{"c2.cgp.v7.1"}). Use \code{listMSigDBnames()} to see available names.
#' @return A data.frame with columns: Database, Description, Term.p.value, p.adjust,
#'   Gene_in_Term, GeneRatio, and All_Term_Genes, sorted by ascending p-value.
#' @export
get_terms_P_MsigDB <- function(candidate, N, dbname) {
  pos <- dbname %in% names(MSigDBlist)
  if (sum(pos) < length(dbname)) {
    stop(paste0(paste(dbname[!pos],collapse = ','), ' not in MsigDB.'))
  }
  db <- MSigDBlist[dbname]
  db <- lapply(seq_along(db), function(x,y,i){cbind(x[[i]], y[[i]])},x = db, y = names(db))
  db <- do.call(rbind,db)
  colnames(db) <- c('Annotation','geneSymbol','Database')
  pvalue <- c()
  termpct <- c()
  Gene_in_Term <- c()
  for (t in 1:nrow(db)) {
    term_gene <- gsub(" ", "", strsplit(db$geneSymbol[t], ",")[[1]])
    m = length(term_gene)
    n = N - m
    k = length(candidate)
    x = sum(candidate %in% term_gene)
    termpct <- c(termpct, paste0(x, "/",m))
    Gene_in_Term_set <- intersect(candidate, term_gene)
    Gene_in_Term_set <- paste(Gene_in_Term_set, collapse = ",")
    Gene_in_Term <- c(Gene_in_Term, Gene_in_Term_set)
    p <-  phyper(q=x - 1, m=m, n=n, k=k, lower.tail=FALSE)
    if (p < 0) {p = 0}
    pvalue <- c(pvalue, p)
  }
  adjp <- p.adjust(pvalue, "BH")
  termp <- data.frame(as.vector(db$Database), as.vector(db$Annotation), pvalue, adjp, Gene_in_Term,
                      termpct, as.vector(db$geneSymbol), stringsAsFactors = F)
  termp <- termp[order(termp[, 3]), ]
  colnames(termp) <- c("Database","Description", "Term.p.value", "p.adjust", "Gene_in_Term",
                       "GeneRatio", "All_Term_Genes")
  return(termp)
}


#' Convert gene ID format using biomaRt.
#'
#' Converts gene identifiers (e.g., SYMBOL, ENTREZID, ENSEMBL) between different
#' formats using the biomaRt package.
#'
#' @param genelist Character vector. Gene IDs to convert.
#' @param species Character. Either \code{"Homosapiens"} or \code{"mm10"}.
#' @param biomart Character. BioMart database name. Default is
#'   \code{"ENSEMBL_MART_ENSEMBL"}.
#' @param host Character. BioMart host URL. Default is
#'   \code{"dec2016.archive.ensembl.org"}.
#' @param keyType Character. Input gene ID type. One of \code{"SYMBOL"},
#'   \code{"ENTREZID"}, or \code{"ENSEMBL"}.
#' @param toType Character. Output gene ID type. One of \code{"SYMBOL"},
#'   \code{"ENTREZID"}, or \code{"ENSEMBL"}.
#' @return A data.frame with two columns: the input gene IDs and the converted IDs.
#' @export
changeID <- function(genelist, species = c('Homosapiens','mm10')[1],
                     biomart = "ENSEMBL_MART_ENSEMBL",
                     host = "dec2016.archive.ensembl.org",
                     keyType = c('SYMBOL',"ENTREZID","ENSEMBL")[3],
                     toType = c('SYMBOL',"ENTREZID","ENSEMBL")[1]) {
  if (species == 'Homosapiens') {
    dataset <- 'hsapiens_gene_ensembl'
    SYMBOL <- 'hgnc_symbol'
  }else if (species == 'mm10') {
    dataset <- 'mmusculus_gene_ensembl'
    SYMBOL <- 'mgi_symbol'
  }else{
    stop('Only Homosapiens or mm10 available.')
  }
  keyTypelist <- list('SYMBOL' = SYMBOL,
                      'ENTREZID' = 'entrezgene_id',
                      'ENSEMBL' = 'ensembl_gene_id')
  toTypelist <- list('SYMBOL' = SYMBOL,
                     'ENTREZID' = 'entrezgene_id',
                     'ENSEMBL' = 'ensembl_gene_id')
  ensembl = biomaRt::useMart(biomart = biomart,
                             dataset = dataset, host = host)
  geneID <- biomaRt::getBM(attributes = c(keyTypelist[[keyType]], toTypelist[[toType]]),
                           filters = toTypelist[[toType]], values = genelist)
  geneID$pos <- which(genelist %in% geneID[,1])
  message(paste0('Change ID. ',nrow(geneID)*100 / length(genelist),'% genes left.'))
  return(geneID)
}

#' List all available MSigDB database names.
#'
#' Prints the names of all MSigDB gene set databases available for enrichment.
#' @return Invisibly returns NULL; called for its side effect of printing names.
#' @export
listMSigDBnames <- function(){
  print(MSigDBnames)
}

#' Enrichment analysis using MSigDB gene sets.
#'
#' Performs hypergeometric enrichment of candidate gene sets against MSigDB
#' databases. Accepts either a vector of marker genes or a DEG data.frame from
#' Seurat's \code{FindAllMarkers}.
#'
#' @param markerlist Character vector. Candidate differentially expressed genes
#'   for enrichment. If provided, \code{DEGfile} is ignored.
#' @param DEGfile Data.frame. DEG result from Seurat's \code{FindAllMarkers}.
#'   Must contain columns \code{gene}, \code{cluster}, and \code{avg_logFC}.
#' @param N Integer. Total number of background genes.
#' @param species Character. Either \code{"Homosapiens"} or \code{"mm10"}.
#' @param keyType Character. Gene ID type in input. One of \code{"SYMBOL"},
#'   \code{"ENTREZID"}, or \code{"ENSEMBL"}.
#' @param use.top.marker Integer. Number of top marker genes per cluster to use
#'   when \code{DEGfile} is provided. Default is 100.
#' @param filter.gene.pattern Character. Regex pattern to filter out genes
#'   (e.g., \code{"^MT-"} to remove mitochondrial genes).
#' @param ont Character. MSigDB database name. Use \code{listMSigDBnames()}
#'   to list available names. Default is \code{"c2.cgp.v7.1"}.
#' @param pvalueCutoff Numeric. P-value cutoff for significance. Default is 0.05.
#' @param qvalueCutoff Numeric. Adjusted p-value (BH) cutoff. Default is 0.2.
#' @return A data.frame of enriched terms with columns: Database, Description,
#'   Term.p.value, p.adjust, Gene_in_Term, GeneRatio, All_Term_Genes, and
#'   (if \code{DEGfile} is used) celltype.
#' @export
enrichMSigDB <- function(
  markerlist = NULL,
  DEGfile = NULL,
  N,
  species = c('Homosapiens','mm10')[1],
  keyType = c('SYMBOL',"ENTREZID","ENSEMBL")[1],
  use.top.marker = 100,
  filter.gene.pattern = NULL,
  ont='c2.cgp.v7.1',
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2)
{
  if (!is.null(markerlist)) {
    if (species == 'Homosapiens' & keyType == 'SYMBOL') {
      markerlist <- markerlist
    }else{
      markermat <- changeID(markerlist, species = species, keyType = keyType, toType = 'SYMBOL')
      markerlist <- markermat[,2]
    }
    MSigmat <- get_terms_P_MsigDB(markerlist, N, ont)
    MSigmat <- MSigmat[MSigmat$Term.p.value < pvalueCutoff & MSigmat$p.adjust < qvalueCutoff,]
    return(MSigmat)
  }else if (!is.null(DEGfile)) {
    #change gene ID if necessary
    if (species == 'Homosapiens' & keyType == 'SYMBOL') {
      DEGfile <- DEGfile
    }else{
      markermat <- changeID(DEGfile$gene, species = species, keyType = keyType, toType = 'SYMBOL')
      DEGfile <- DEGfile[markermat$pos,]
      DEGfile$gene <- markermat[,2]
    }
    #filter.gene.pattern
    if (!is.null(filter.gene.pattern)) {
      topn <- DEGfile %>%  filter(!grepl(filter.gene.pattern,DEGfile$gene)) %>%
        group_by(cluster) %>%  top_n(n =use.top.marker, wt = avg_logFC)
    }else{
      topn <- DEGfile %>%  group_by(cluster) %>% top_n(n =use.top.marker, wt = avg_logFC)
    }
    #enrichment for each cluster
    MSiglist <- list()
    for (t in unique(topn$cluster)){
      markers <- topn$gene[topn$cluster == t]
      MSienrichmat <-  get_terms_P_MsigDB(markers, N, ont)
      df <- as.data.frame(MSienrichmat)
      df$celltype <- t
      MSiglist[[paste0('cluster_',t)]] <- df
    }
    MSigmat <- do.call(rbind,MSiglist)
    MSigmat <- MSigmat[MSigmat$Term.p.value < pvalueCutoff & MSigmat$p.adjust < qvalueCutoff,]
    return(MSigmat)
  }else{
    stop('Please input gene set.')
  }
}


#' GO enrichment analysis for marker lists.
#'
#' Runs Gene Ontology (GO) enrichment using \code{clusterProfiler::enrichGO} for
#' each cluster in a DEG data.frame. Gene symbols are converted to ENTREZ IDs
#' internally.
#'
#' @param markerlist A data.frame of DEGs from Seurat's \code{FindAllMarkers}.
#'   Must contain columns \code{gene}, \code{cluster}, and \code{avg_logFC}.
#' @param use.top.marker Integer. Number of top markers per cluster to test.
#'   Default is 100.
#' @param filter.gene.pattern Character. Regex pattern to exclude genes (e.g.,
#'   \code{"^MT-"}).
#' @param ont Character. GO ontology to test. One of \code{"BP"}, \code{"MF"},
#'   \code{"CC"}. Default is \code{"BP"}.
#' @param pAdjustMethod Character. P-value adjustment method. Default is \code{"BH"}.
#' @param pvalueCutoff Numeric. P-value cutoff. Default is 0.05.
#' @param qvalueCutoff Numeric. Adjusted p-value cutoff. Default is 0.2.
#' @param keyType Character. Key type for \code{clusterProfiler::bitr}.
#'   Default is \code{"SYMBOL"}.
#' @param OrgDb Character. OrgDb package name. Default is \code{"org.Hs.eg.db"}.
#' @param n.cores Integer. Number of cores for parallel processing. Default is 1.
#' @param ... Additional parameters passed to \code{clusterProfiler::enrichGO}.
#' @return A data.frame of GO enrichment results with an added \code{celltype} column.
#' @examples
#' markerlist <- FindAllMarkers(pbmc,only.pos = TRUE,logfc.threshold = 0.5)
#' GOmat <- clusterGO(markerlist)
#' @importFrom parallel mclapply
#' @importFrom clusterProfiler bitr enrichGO
#' @importFrom dplyr filter group_by top_n
#' @export
clusterGO <- function(
  markerlist,
  use.top.marker = 100,
  filter.gene.pattern = NULL,
  ont='BP',
  pAdjustMethod = 'BH',
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  keyType = 'SYMBOL',
  OrgDb = "org.Hs.eg.db",
  n.cores = 1,
  ...){
  if (!is.null(filter.gene.pattern)) {
    topn <- markerlist %>%  filter(!grepl(filter.gene.pattern,markerlist$gene)) %>%
      group_by(cluster) %>%  top_n(n =use.top.marker, wt = avg_logFC)
  }else{
    topn <- markerlist %>%  group_by(cluster) %>% top_n(n =use.top.marker, wt = avg_logFC)
  }
  GOlist <- parallel::mclapply(unique(topn$cluster), function(t) {
    markers <- topn$gene[topn$cluster == t]
    eg <- clusterProfiler::bitr(markers, fromType="SYMBOL", toType=c("ENTREZID","ENSEMBL"),
                                OrgDb=OrgDb)
    genelist <- eg[,keyType]
    cluster0_markers_go <- clusterProfiler::enrichGO(genelist, 
                                                     OrgDb = OrgDb,
                                                     ont=ont,
                                                     pAdjustMethod = pAdjustMethod,
                                                     pvalueCutoff = pvalueCutoff,
                                                     qvalueCutoff = qvalueCutoff, 
                                                     keyType = keyType,
                                                     ...)
    df <- as.data.frame(cluster0_markers_go)
    if (nrow(df) == 0) {
      message(paste0('Warning: NO significant GO term found for cluster: ',t))
      df <- as.data.frame(matrix(nrow = nrow(df), ncol = ncol(df) + 1, 
                                dimnames = list(NULL,c(colnames(df),'celltype')))
                          )
    }else{
      df$celltype <- t
    }
    df
  }, mc.cores = n.cores)
  names(GOlist) <- unique(topn$cluster)
  GOmat <- do.call(rbind,GOlist)
  return(GOmat)
}

#' KEGG enrichment analysis for marker lists.
#'
#' Runs KEGG pathway enrichment using \code{clusterProfiler::enrichKEGG} for
#' each cluster in a DEG data.frame. Gene symbols are converted to ENTREZ IDs.
#'
#' @param markerlist A data.frame of DEGs from Seurat's \code{FindAllMarkers}.
#'   Must contain columns \code{gene}, \code{cluster}, and \code{avg_logFC}.
#' @param use.top.marker Integer. Number of top markers per cluster to test.
#'   Default is 100.
#' @param organism Character. KEGG organism code (\code{"hsa"} for human,
#'   \code{"mmu"} for mouse). Default is \code{"hsa"}.
#' @param keyType Character. Key type for \code{clusterProfiler::enrichKEGG}.
#'   Default is \code{"kegg"}.
#' @param filter.gene.pattern Character. Regex pattern to exclude genes (e.g.,
#'   \code{"^MT-"}).
#' @param pAdjustMethod Character. P-value adjustment method. Default is \code{"BH"}.
#' @param pvalueCutoff Numeric. P-value cutoff. Default is 0.05.
#' @param qvalueCutoff Numeric. Adjusted p-value cutoff. Default is 0.2.
#' @param ... Additional parameters passed to \code{clusterProfiler::enrichKEGG}.
#' @return A data.frame of KEGG enrichment results with an added \code{celltype} column.
#' @examples
#' markerlist <- FindAllMarkers(pbmc,only.pos = TRUE,logfc.threshold = 0.5)
#' KEGGmat <- clusterKEGG(markerlist)
#' @importFrom dplyr filter group_by top_n
#' @importFrom clusterProfiler bitr enrichKEGG
#' @export
clusterKEGG <- function (markerlist, 
                         use.top.marker = 100, 
                         organism = "hsa",
                         keyType = "kegg",
                         filter.gene.pattern = NULL, 
                         pAdjustMethod = "BH", 
                         pvalueCutoff = 0.05, qvalueCutoff = 0.2, 
          ...) {
  if (!is.null(filter.gene.pattern)) {
    topn <- markerlist %>% filter(!grepl(filter.gene.pattern,markerlist$gene)) %>%
      group_by(cluster) %>% top_n(n = use.top.marker, wt = avg_logFC)
  }
  else {
    topn <- markerlist %>% group_by(cluster) %>% top_n(n = use.top.marker, 
                                                       wt = avg_logFC)
  }
  KEGGlist <- list()
  for (t in unique(topn$cluster)) {
    markers <- topn$gene[topn$cluster == t]
    if (organism == 'hsa') {
      eg <- clusterProfiler::bitr(markers, fromType = "SYMBOL", 
                                  toType = c("ENTREZID", "ENSEMBL"), OrgDb = "org.Hs.eg.db")
      genelist <- eg[, "ENTREZID"]
    }else if (organism == 'mmu') {
      eg <- clusterProfiler::bitr(markers, fromType = "SYMBOL", 
                                  toType = c("ENTREZID", "ENSEMBL"), OrgDb = "org.Mm.eg.db")
      genelist <- eg[, "ENTREZID"]
    }else{stop('Only hsa or mmu allowed.')}
    cluster0_markers_KEGG <- clusterProfiler::enrichKEGG(genelist, 
                                                         organism = organism,
                                                         keyType = keyType,
                                                         pAdjustMethod = pAdjustMethod, 
                                                         pvalueCutoff = pvalueCutoff, 
                                                         qvalueCutoff = qvalueCutoff,
                                                         ...)
    df <- as.data.frame(cluster0_markers_KEGG)
    if (nrow(df) == 0) {
      message(paste0('Warning: NO significant KEGG term found for cluster: ',t))
      df <- as.data.frame(matrix(nrow = nrow(df), ncol = ncol(df) + 1, 
                                 dimnames = list(NULL,c(colnames(df),'celltype')))
      )
    }else{
      df$celltype <- t
    }
    KEGGlist[[t]] <- df
  }
  KEGGmat <- do.call(rbind, KEGGlist)
  return(KEGGmat)
}

#' GSEA analysis for a list of DEG results using fGSEA.
#'
#' Runs Gene Set Enrichment Analysis (GSEA) via \code{fgsea::fgseaMultilevel}
#' on a list of DEG data.frames (one per cluster). Only positively enriched
#' pathways (NES > 0) are returned.
#'
#' @param DEGdflist List of data.frames. Each element is the result of
#'   \code{Seurat::FindMarkers} for one cluster, containing at least columns
#'   \code{gene}, \code{avg_logFC}, and \code{cluster}. Recommend using
#'   \code{logfc.threshold = 0}.
#' @param species Character. Species name for msigdbr, e.g. \code{"Homo sapiens"}.
#' @param category Character. MSigDB category (e.g., \code{"C2"}, \code{"H"}).
#'   Use \code{list_all_GSEA_categories()} to see available options.
#' @param subcategory Character. Sub-category within the MSigDB category
#'   (e.g., \code{"KEGG"}, \code{"REACTOME"}).
#' @param simplify_pathways Logical. If TRUE, simplify pathway names by
#'   removing prefixes, converting to lowercase, and replacing underscores
#'   with spaces. Default is TRUE.
#' @param return.enrichment.plot Logical. If TRUE, return enrichment plots
#'   instead of results. Default is FALSE.
#' @param enrichment.plot.pathways Character. Pathway name to plot when
#'   \code{return.enrichment.plot = TRUE}.
#' @param eps Numeric. Minimum p-value threshold for fgseaMultilevel.
#'   See \code{?fgseaMultilevel}. Default is 0.
#' @param nPermSimple Integer. Number of permutations for simple p-value
#'   estimation. See \code{?fgseaMultilevel}. Default is 1000.
#' @param n.cores Integer. Number of cores for parallel processing via
#'   \code{pbapply::pblapply}. Default is 4.
#' @return A list of data.frames, one per cluster, each containing fGSEA results
#'   (pathway, pval, padj, log2err, ES, NES, size, leadingEdge) with an added
#'   \code{celltype} column. If \code{return.enrichment.plot = TRUE}, returns
#'   a list of ggplot objects.
#' @examples
#' DEG_GSEA <- parallel::mclapply(levels(Idents(pbmc)), function(x) {
#' mmk <- FindMarkers(pbmc, ident.1 = x, test.use = 'wilcox',
#' min.pct = 0.25,logfc.threshold = 0)
#' mmk$gene <- rownames(mmk)
#' mmk$cluster <- x
#' mmk$cluster[mmk$avg_logFC < 0] <- paste0(x,'_Others')
#' mmk
#' }, mc.cores = 10)
#' names(DEG_GSEA) <- levels(Idents(pbmc))
#' gsealist <- GSEA_all(DEG_GSEA, category = 'C2',subcategory = NULL, n.cores = 10)
#' fgsea_df <- do.call(rbind, gsealist)
#' @importFrom pbapply pblapply
#' @importFrom dplyr arrange desc select
#' @importFrom tibble deframe
#' @importFrom fgsea fgseaMultilevel
#' @importFrom msigdbr msigdbr
#' @export
GSEA_all <- function (DEGdflist, species = "Homo sapiens", category = NULL, 
    subcategory = NULL, simplify_pathways = T, return.enrichment.plot = F, 
    enrichment.plot.pathways = NULL, eps = 0, nPermSimple = 1000, 
    n.cores = 4) 
{
    if (!is.null(subcategory)) {
        mdblist <- lapply(subcategory, function(x) {
            mdb <- msigdbr::msigdbr(species = species, category = category, 
                subcategory = x)
        })
        mdb <- do.call(rbind, mdblist)
    }
    else {
        mdb <- msigdbr::msigdbr(species = species, category = category)
    }
    fgsea_sets <- mdb %>% split(x = .$gene_symbol, f = .$gs_name)
    firstup <- function(x) {
        substr(x, 1, 1) <- toupper(substr(x, 1, 1))
        x
    }
    if (simplify_pathways) {
        paths <- gsub("^.*?_", "", names(fgsea_sets))
        paths <- tolower(paths)
        paths <- gsub("_", " ", paths)
        paths <- firstup(paths)
        names(fgsea_sets) <- paths
    }
    enrichplotlist <- list()
    clustername <- names(DEGdflist)
    gsealist <- pbapply::pblapply(clustername, cl = n.cores, 
        function(x) {
            DEGdf_one <- DEGdflist[[x]]
            cluster01.genes <- DEGdf_one %>% arrange(desc(avg_logFC)) %>% 
                dplyr::select(gene, avg_logFC)
            ranks <- tibble::deframe(cluster01.genes)
            if (return.enrichment.plot) {
                is.exist <- enrichment.plot.pathways %in% names(fgsea_sets)
                if (!is.exist) {
                  stop(paste0("Pathway '", enrichment.plot.pathways, 
                    "' was not in Category: ", category, " ", 
                    category_prefix))
                }
                p <- plotEnrichment(fgsea_sets[[enrichment.plot.pathways]], 
                  ranks) + labs(title = enrichment.plot.pathways)
                enrichplotlist[[x]] <- p
            }
            fgseaRes <- fgsea::fgseaMultilevel(pathways = fgsea_sets, 
                stats = ranks, eps = eps, nPermSimple = nPermSimple)
            fgseaRes <- fgseaRes[fgseaRes$NES > 0, ]
            fgseaRes$celltype <- x
            fgseaRes
        })
    names(gsealist) <- clustername
    if (return.enrichment.plot) {
        return(enrichplotlist)
    }
    return(gsealist)
}

#' GSEA analysis comparing two cell types using fGSEA.
#'
#' Runs GSEA via \code{fgsea::fgseaMultilevel} for a pairwise comparison
#' between two cell types. Positive NES indicates enrichment in cell type 1;
#' negative NES indicates enrichment in cell type 2.
#'
#' @param DEGdf A data.frame from \code{Seurat::FindMarkers} comparing two
#'   cell types. Must contain columns \code{gene}, \code{avg_logFC}, and
#'   \code{cluster} (with values for both cell types). Recommend using
#'   \code{logfc.threshold = 0}.
#' @param species Character. Species name for msigdbr, e.g. \code{"Homo sapiens"}.
#' @param category Character. MSigDB category (e.g., \code{"C2"}, \code{"H"}).
#' @param subcategory Character. Sub-category within the MSigDB category
#'   (e.g., \code{"KEGG"}, \code{"REACTOME"}).
#' @param simplify_pathways Logical. If TRUE, simplify pathway names by
#'   removing prefixes, converting to lowercase, and replacing underscores
#'   with spaces. Default is TRUE.
#' @param return.enrichment.plot Logical. If TRUE, return enrichment plot
#'   instead of results. Default is FALSE.
#' @param enrichment.plot.pathways Character. Pathway name to plot when
#'   \code{return.enrichment.plot = TRUE}.
#' @param eps Numeric. Minimum p-value threshold for fgseaMultilevel.
#'   Default is 0.
#' @param nPermSimple Integer. Number of permutations for simple p-value
#'   estimation. Default is 1000.
#' @return A data.frame of fGSEA results with columns: pathway, pval, padj,
#'   log2err, ES, NES, size, leadingEdge, and celltype. Positive NES values
#'   correspond to enrichment in cell type 1; negative NES in cell type 2.
#' @examples
#' celltype_1 <- 'CD8 T'
#' celltype_2 <- 'NK'
#' DEG_pair <- FindMarkers(pbmc, ident.1 = celltype_1, ident.2 = celltype_2,
#'   min.pct = 0.25, logfc.threshold = 0)
#' DEG_pair$gene <- rownames(DEG_pair)
#' DEG_pair$cluster <- celltype_1
#' DEG_pair$cluster[DEG_pair$avg_logFC < 0] <- celltype_2
#' GSEA_KEGG <- GSEA_pair(DEG_pair, category = 'C2', subcategory = 'KEGG')
#' GSEA_KEGG <- GSEA_KEGG[GSEA_KEGG$padj < 0.05, ]
#' GSEA_C2 <- GSEA_pair(DEG_pair, category = 'C2', subcategory = NULL)
#' GSEA_C2 <- GSEA_C2[GSEA_C2$padj < 0.05, ]
#' @importFrom dplyr arrange desc select
#' @importFrom tibble deframe
#' @importFrom fgsea fgseaMultilevel
#' @importFrom msigdbr msigdbr
#' @export
GSEA_pair <- function (DEGdf, species = "Homo sapiens", category = NULL, subcategory = NULL, 
          simplify_pathways = T, return.enrichment.plot = F, enrichment.plot.pathways = NULL, 
          eps = 0, nPermSimple = 1000) 
{
  if (!is.null(subcategory)) {
    mdblist <- lapply(subcategory, function(x) {
      mdb <- msigdbr::msigdbr(species = species, category = category, 
                              subcategory = x)
    })
    mdb <- do.call(rbind, mdblist)
  }
  else {
    mdb <- msigdbr::msigdbr(species = species, category = category)
  }
  fgsea_sets <- mdb %>% split(x = .$gene_symbol, f = .$gs_name)
  firstup <- function(x) {
    substr(x, 1, 1) <- toupper(substr(x, 1, 1))
    x
  }
  if (simplify_pathways) {
    paths <- gsub("^.*?_", "", names(fgsea_sets))
    paths <- tolower(paths)
    paths <- gsub("_", " ", paths)
    paths <- firstup(paths)
    names(fgsea_sets) <- paths
  }
  cluster01.genes <- DEGdf %>% arrange(desc(avg_logFC)) %>% 
    dplyr::select(gene, avg_logFC)
  ranks <- tibble::deframe(cluster01.genes)
  if (return.enrichment.plot) {
    is.exist <- enrichment.plot.pathways %in% names(fgsea_sets)
    if (!is.exist) {
      stop(paste0("Pathway '", enrichment.plot.pathways, 
                  "' was not in Category: ", category, " ", category_prefix))
    }
    p <- plotEnrichment(fgsea_sets[[enrichment.plot.pathways]], 
                        ranks) + labs(title = enrichment.plot.pathways)
    return(p)
  }
  cellname_1 <- unique(DEGdf$cluster[DEGdf$avg_logFC > 0])
  cellname_2 <- unique(DEGdf$cluster[DEGdf$avg_logFC < 0])
  message(paste0('Celltype 1: ',cellname_1))
  message(paste0('Celltype 2: ',cellname_2))
  rank1 <- ranks
  fgseaRes_cell1 <- fgsea::fgseaMultilevel(pathways = fgsea_sets, 
                                           stats = rank1, eps = eps, nPermSimple = nPermSimple)
  fgseaRes_cell1 <- fgseaRes_cell1[fgseaRes_cell1$NES > 0, 
  ]
  fgseaRes_cell1$celltype <- cellname_1
  rank2 <- -ranks
  fgseaRes_cell2 <- fgsea::fgseaMultilevel(pathways = fgsea_sets, 
                                           stats = rank2, eps = eps, nPermSimple = nPermSimple)
  fgseaRes_cell2 <- fgseaRes_cell2[fgseaRes_cell2$NES > 0, 
  ]
  fgseaRes_cell2$NES <- -fgseaRes_cell2$NES
  fgseaRes_cell2$celltype <- cellname_2
  fgseaRes <- rbind(fgseaRes_cell1, fgseaRes_cell2)
  # list to character
  fgseaRes$leadingEdge <- unlist(lapply(fgseaRes$leadingEdge, function(x) paste(x, collapse = ',')))
  return(fgseaRes)
}

