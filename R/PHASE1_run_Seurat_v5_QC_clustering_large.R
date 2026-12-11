#' Define outlier by MAD. Refer to https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html
#'
#' @export
#' @param metadata A data.frame of cell metadata.
#' @param metric Character. QC metric column in metadata.
#' @param nmads Numeric. Number of MADs used as the outlier threshold.
#' @param mad.scale.factor Numeric. Scaling factor for the MAD threshold.
is_outlier_self_large <- function(metadata, metric, nmads = 5, mad.scale.factor = 1.0) {
  M <- metadata[,metric]
  coefMAD <- nmads * mad(M, constant = mad.scale.factor)
  outlier <- (M < median(M) - coefMAD) | (median(M) + coefMAD < M)
  return(outlier)
}
#' filter cells by MAD method
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
QC_MAD_large <- function(SeuratS4, param) {
  if (param[['mad_method']] == 'scuttle') {
    message('Define outlier if it is more than a specified number of MADs...')
    sce <- as.SingleCellExperiment(SeuratS4)
    metadata <- SeuratS4@meta.data
    poslist <- list()
    metricdf <- data.frame(param[['mad.outlier.metric']], param[['mad.outlier.coef']], param[['mad.outlier.constant']])
    colnames(metricdf) <- c('Metric', 'MADs', 'mad.scale.factor')
    print(metricdf)
    for (i in 1:nrow(metricdf)) {
      metric.type <- param[['mad.outlier.type']][i]
      discard.mt <- isOutlier(metadata[, metricdf[i,1]],
                              nmads = metricdf[i,2],
                              type= metric.type,
                              batch=metadata$Sample)
      p  <- scater::plotColData(sce, x="Sample", y=metricdf[i,1],
                        colour_by=I(discard.mt)) + ggtitle('allBatchs')
      # To identify problematic batches, one useful rule of thumb is to find batches with QC thresholds that are themselves outliers compared to the thresholds of other batches.
      mt.thresholds <- attr(discard.mt, "thresholds")[metric.type,]

      problematic_batches <- names(mt.thresholds)[isOutlier(mt.thresholds, type=metric.type)]
      if (length(problematic_batches) > 0) {
        message('Problematic batches measured by ',metricdf[i,1],': ', paste(problematic_batches, collapse = ', '))
        discard.mt <- scuttle::isOutlier(metric = sce@colData[, metricdf[i,1]],
                                         nmads = metricdf[i,2],
                                         type = metric.type,
                                         batch = sce$Sample,
                                         subset= !sce$Sample %in% problematic_batches
        )
        p2 <- scater::plotColData(sce, x="Sample", y=metricdf[i,1],
                          colour_by=I(discard.mt)) + ggtitle('subsetBatchs')
        p <- p + p2
      }
      ggsave(paste0(param[['outdir']], 'MAD_violin_',metricdf[i,1],'.png'), device = 'png', p,
             width = 12, height = 4.5)
      poslist[[i]] <- discard.mt
    }
    metadata$mad.outliers <- Reduce('|', poslist)
    message(paste0('Remove MAD outlier: ',sum(metadata$mad.outliers)))
    SeuratS4@meta.data <- metadata
  }
  else if (param[['mad_method']] == 'self') {
    metalist <- list()
    for (sam in unique(SeuratS4$Sample)) {
      subobj <- subset(SeuratS4, subset = Sample == sam)
      metadata <- subobj@meta.data
      poslist <- list()
      metricdf <- data.frame(param[['mad.outlier.metric']], param[['mad.outlier.coef']], param[['mad.outlier.constant']])
      for (i in 1:nrow(metricdf)) {
        poslist[[i]] <- is_outlier_self_large(metadata, metricdf[i,1], nmads = metricdf[i,2], mad.scale.factor = metricdf[i,3])
      }
    }
    metadata$mad.outliers <- Reduce('|', poslist)
    message(paste0('Remove MAD outlier of Sample ',sam,': ',sum(metadata$mad.outliers)))
    metalist[[sam]] <- metadata
    metadata <- do.call(rbind, metalist)
    rownames(metadata) <- metadata$Cellname
    metadata <- metadata[colnames(SeuratS4),]
    SeuratS4$mad.outliers <- metadata$mad.outliers
  }
 subset(SeuratS4, subset = mad.outliers == FALSE)
}

#' Blacklist is from doi.org/10.1038/s41586-022-05400-x
#' To avoid unexpected noise and expression artefacts by dissociation, a total of 1,514 genes associated with mitochondria (50 genes), heat-shock protein (178 genes), ribosome (1,253 genes) and dissociation (33 genes) were excluded (Supplementary Table 1).
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
get_blacklist_large <- function(SeuratS4,param) {
  # change blastlist for regress if species is mouse.
  blacklist <- blacklist
  if (param[['species']] == 'Mouse') {
    blacklistgene <- list()
    blacklistgene[['Mitochondria']] <- rownames(SeuratS4)[grepl("mt-", rownames(SeuratS4))]
    blacklistgene[['Ribosome']] <- rownames(SeuratS4)[grepl("^Rp[sl]", rownames(SeuratS4))]
    blacklistgene[['Heat.shock.protein']] <- rownames(SeuratS4)[grepl("^Hsp", rownames(SeuratS4))]
    df <- convert_symbol_mouse_human(blacklist$Dissociation, 'human',
                                                using.local.data = T)
    blacklistgene[['Dissociation']] <- df$MGI_symbol[!is.na(df$MGI_symbol)]
    maxl <- max(sapply(blacklistgene, length))
    n <- names(blacklistgene)
    blacklistgene <- lapply(blacklistgene, function(x) {
      if(length(x) < maxl) {
        c(x, rep(NA, maxl - length(x)))
      }else{x}
    })
    blacklist_mm10 <- do.call(cbind, blacklistgene)
    names(blacklist_mm10) <- n
    blacklist <- blacklist_mm10
  }
  return(blacklist)
}

#' Normalization module
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
run_normalization_large <- function(SeuratS4, param) {
  blacklist <- get_blacklist_large(SeuratS4,param)
  blacklist <- as.data.frame(blacklist)
  noiselist <- as.list(blacklist)
  noiselist <- lapply(noiselist, function(x) x[!(x == ''| is.na(x))])
  allgene <- as.vector(unlist(noiselist))
  noiselist[['noise_gene']] <- allgene
  geneset <- c("Mitochondria", "Heat.shock.protein", "Ribosome", "Dissociation","noise_gene")
  select_set <- 'noise_gene'
  regress_gene <- noiselist[select_set]
  message('Noise genes length: ', length(regress_gene[[select_set]]))
  # 5. Normalization
  if ('NULL' %in% param[['var.to.regress']]){
    vars.to.regress = NULL
  }else{
    vars.to.regress <- param[['var.to.regress']]
  }
  if (!'noise_gene' %in% colnames(SeuratS4@meta.data)) {
    # add noise gene score
    SeuratS4 <- AddModuleScore(SeuratS4, features = regress_gene,
                               name = 'noise_gene')
    colnames(SeuratS4@meta.data)[colnames(SeuratS4@meta.data) == 'noise_gene1'] <- 'noise_gene'
  }
  #############################################
  ### LogNormalize
  if (param[['normalize_method']] == 'LogNormalize') {
    assay <- 'RNA'
    SeuratS4 <- NormalizeData(object = SeuratS4,
                              normalization.method = "LogNormalize",
                              scale.factor = param[["scale.factor"]])
    if (param[['remove_noise']] == 'TRUE') {
      SeuratS4 <- SeuratS4[!rownames(SeuratS4) %in% unlist(regress_gene),  ]
    }

    # 6. Detection of variable genes across the single cells
    SeuratS4 <- FindVariableFeatures(object = SeuratS4,
                                     selection.method = param[['vargene.method']],
                                     nfeatures = param[['nFeatures']])
    if (sum(param[['var.to.regress']] %in% select_set) > 0) {
      message('Excluding noise genes in high variable genes.')
      pos <- rownames(SeuratS4) %in% unlist(regress_gene)
      SeuratS4@assays$RNA@meta.data$var.features[pos] <- NA
    }
    if (sum(param[['var.to.regress']] %in% c('S.Score','G2M.Score')) > 1) {
      message('Excluding cellcycle genes in high variable genes.')
      pos <- rownames(SeuratS4) %in% unlist(cc.genes)
      SeuratS4@assays$RNA@meta.data$var.features[pos] <- NA
    }
    # Identify the 10 most highly variable genes
    top10 <- head(VariableFeatures(SeuratS4), 10)
    # plot variable features with and without labels
    plot1 <- VariableFeaturePlot(SeuratS4)
    plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
    pdf(paste(param[['outdir']],"Filter_genes.pdf",sep=''),width = 8,height = 7)
    print(plot1)
    print(plot2)
    dev.off()
    ####
    # 7. Scaling the data
    message('7. Scaling the data.')
    ###regress
    if (param[['scale.all.gene']]) {
      scale.genes <- rownames(SeuratS4)
    }else{
      scale.genes <- VariableFeatures(SeuratS4)
    }
    SeuratS4 <- ScaleData(SeuratS4,features = scale.genes,
                          vars.to.regress = vars.to.regress)

  }else if (param[['normalize_method']] == 'SCT') {
    #############################################
    ### SCTransform
    if (param[['remove_noise']] == 'TRUE') {
      SeuratS4 <- SeuratS4[!rownames(SeuratS4) %in% unlist(regress_gene),  ]
    }

    samplenames <- unique(SeuratS4$Sample)
    if (length(samplenames) > 1) {
      obj.list <- SplitObject(SeuratS4, split.by=param[['batch_correct_colname']])
      obj.list <- parallel::mclapply(X =obj.list,
                         FUN = SCTransform,
                         method = "glmGamPoi",
                         vars.to.regress = vars.to.regress,
                         conserve.memory	= param[['conserve.memory']],
                         return.only.var.genes = param[['return.only.var.genes']],
                         variable.features.n = param[['nFeatures']],
                         mc.cores = param[['SCT.n.cores']])
      var.features <- SelectIntegrationFeatures(object.list =obj.list, nfeatures = param$nFeatures)
      SeuratS4 <- merge(x =obj.list[[1]], y =obj.list[2:length(obj.list)], merge.data=TRUE)
      VariableFeatures(SeuratS4) <- var.features
    }else{
      SeuratS4 <- SCTransform(SeuratS4, vars.to.regress = vars.to.regress,
                              conserve.memory	= param[['conserve.memory']],
                              return.only.var.genes = param[['return.only.var.genes']],
                              variable.features.n = param[['nFeatures']])
    }


    if (param[['var.to.regress']] %in% select_set) {
      pos <- SeuratS4@assays$SCT@var.features %in% unlist(regress_gene)
      SeuratS4@assays$SCT@var.features <- SeuratS4@assays$SCT@var.features[!pos]
    }
    if (sum(param[['var.to.regress']] %in% c('S.Score','G2M.Score')) > 1) {
      message('Excluding cellcycle genes in high variable genes.')
      pos <- rownames(SeuratS4) %in% unlist(regress_gene)
      SeuratS4@assays$SCT@var.features <- SeuratS4@assays$SCT@var.features[!pos]
    }
  }else{
    stop('Only support normalization methods: LogNormalize or SCT.')
  }
  return(SeuratS4)
}

#' Running PCA
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
run_pca_large <- function(SeuratS4, param) {
  plist <- list()
  SeuratS4 <- RunPCA(SeuratS4, npcs = param[['npcs']],
                     features = VariableFeatures(object = SeuratS4))
  p <- ElbowPlot(SeuratS4, ndims = param[['npcs']])
  ggsave(paste(param[['outdir']],"Select_pc.pdf",sep=''), p, width = 8,height = 7)
  plist[['ElbowPlot']] <- p
  p <- DimPlot(SeuratS4, reduction = "pca",group.by = 'Sample')
  plist[['pca']] <- p
  ggsave(paste(param[['outdir']],"pca.pdf",sep=''), p, width = 8,height = 7)
  return(list(object = SeuratS4, plotlist = plist))
}

#' Detect doublet and filter low-quality cells
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
run_doublet_and_filter_large <- function(SeuratS4, param) {
  if (param[['normalize_method']] == 'LogNormalize') {
    assay = 'RNA'
  }else if (param[['normalize_method']] == 'SCT') {
    assay = 'SCT'
  }
  plist <- list()
  if (param[['detect.doublet']] == 'scrublet_scanpy') {
    scrublet
    message('####################  Detect doublet by scrublet-scanpy  ####################')
    # filter and normalize for detecting doublet.
    if (!'NULL' %in% param[['mad_method']]) {
      SeuratS4 <- QC_MAD_large(SeuratS4, param)
    }
    SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                         nFeature_RNA < param[['max.features']] &
                         nCount_RNA > param[['min.UMIs']] &
                         nCount_RNA < param[['max.UMIs']] &
                         percent.mt < param[['max.mt']])
    message("Running scrublet...")
    scrublet_res <- scrublet_scanpy_R(SeuratS4, outdir = param[['outdir']],
                                      python_home = param[['python_home']],
                               return_results_only = T,
                               batch_key = param[['batch_correct_colname']],
                               expected_doublet_rate = param[['expected.doublet.rate']])
    message('#########################  Scrublet done.  #########################')
    rownames(scrublet_res) <- scrublet_res$Cellname
    scrublet_res <- scrublet_res[colnames(SeuratS4),]
    SeuratS4$doublet_scores <- scrublet_res$doublet_scores

  }
  if (param[['detect.doublet']] == 'scrublet') {
    ###########################################
    # scrublet
    message('#########################  Detect doublet by scrublet  #########################')
    if (!'NULL' %in% param[['mad_method']]) {
      SeuratS4 <- QC_MAD_large(SeuratS4, param)
    }
    SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                         nFeature_RNA < param[['max.features']] &
                         nCount_RNA > param[['min.UMIs']] &
                         nCount_RNA < param[['max.UMIs']] &
                         percent.mt < param[['max.mt']])

    #SeuratS4 <- run_normalization_large(SeuratS4, param)
    SeuratS4 <- SeuratS4 %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
    SeuratS4 <- RunUMAP(SeuratS4, reduction = param[['reduction_name']],
                        reduction.name = param[['umap_name']],
                        dims =  param[['select_PCs']])

    #SeuratS4 <- run_normalization(SeuratS4, param)
    SeuratS4 <- SeuratS4 %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
    SeuratS4 <- RunUMAP(SeuratS4, reduction = param[['reduction_name']],
                        reduction.name = param[['umap_name']],
                        dims =  param[['select_PCs']])
    message("Running scrublet...")
    scrublet_res <- scrublet_R(SeuratS4, python_home = param[['python_home']],
                               return_results_only = T,
                               min_cells = param[['min.cells']],
                               expected_doublet_rate = param[['expected.doublet.rate']])

    message('#########################  Scrublet done.  #########################')
    SeuratS4$doublet_scores <- scrublet_res$doublet_scores
  }
    ## plot of scrublet result
    if (grepl('scrublet',param[['detect.doublet']])){
    p <- ggplot(data.frame(doublet_scores = SeuratS4$doublet_scores),
                aes(x = doublet_scores)) + geom_histogram(bins = 200) +
      scale_y_log10() + theme_bw()
    p <- p + geom_vline(xintercept = param[['max.doublet.rate']],
                        linetype="dashed", color = "black", size=1)
    ggsave(paste0(param[['outdir']], 'hist_doublet.pdf'),p, width = 6, height = 3.2)
    dbpos <- SeuratS4$doublet_scores > param[['max.doublet.rate']]
    sum(dbpos)
    #[1] 1529

    SeuratS4$doublet <- 'singlet'
    SeuratS4$doublet[dbpos] <- 'doublet'
    p1 <- FeaturePlot2(SeuratS4, features = 'doublet_scores')
    p2 <- DimPlot(SeuratS4, group.by = 'doublet')
    p3 <- DimPlot(SeuratS4, group.by = 'Sample')
    SeuratMajorVersion <- gsub('\\..*$','',packageVersion('Seurat'))
    device <- ifelse(SeuratMajorVersion == 4, yes = 'pdf', no = 'png')
    ggsave(paste0(param[['outdir']],'doublet_score.',device), p1 + p2 + p3, device = device,
           width = 11, height = 3.9)
    saveRDS(SeuratS4, file = paste0(param[['outdir']],'rawObject.rds'))
    ##raw statistic. add doublet info. to raw meta data
    meta$Cellname <- rownames(meta)
    meta <- left_join(meta, SeuratS4@meta.data[,c("Cellname","doublet")], by = 'Cellname')
    rownames(meta) <- meta$Cellname
    meta$doublet[is.na(meta$doublet)] <- 'doublet'
    meta$Cellname <- NULL
    statmat <- stat_num(meta, min_nFeature_RNA = param[['min.features']],
                        max_nFeature_RNA = param[['max.features']],
                        percent.mt = param[['max.mt']],
                        str.param.list = list(doublet = 'singlet'))
    write.table(statmat, file = paste0(param[['outdir']], 'sample_cell_number.txt'),
                quote = F, sep = '\t')
    print(dim(SeuratS4))
    #[1] 23467 56089
    plist[['scrublet_histogram']] <- p
    plist[['doublet_scores']] <- p1
    plist[['doublet_umap']] <- p2
    if (param[['filter.doublet']]) {
      #SeuratS4 <- readRDS(paste0(outdir,'rawObject.rds'))
      SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                           nFeature_RNA < param[['max.features']] &
                           percent.mt < param[['max.mt']] &
                           doublet_scores <= param[['max.doublet.rate']])
    }

  }else if (param[['detect.doublet']] == 'scDblFinder') {
    message('#########################  Detect doublet by scDblFinder  #########################')
    # get raw meta data for statistic
    meta <- SeuratS4@meta.data[,c("Sample","percent.mt", "percent.ribo",
                                  "nFeature_RNA","nCount_RNA")]
    # get clusters
    if (!'NULL' %in% param[['mad_method']]) {
      SeuratS4 <- QC_MAD_large(SeuratS4, param)
    }
    SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                         nFeature_RNA < param[['max.features']] &
                         nCount_RNA > param[['min.UMIs']] &
                         nCount_RNA < param[['max.UMIs']] &
                         percent.mt < param[['max.mt']])

    #SeuratS4 <- run_normalization_large(SeuratS4, param)
    SeuratS4 <- SeuratS4 %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
    set.seed(123)
    SeuratS4 <- RunUMAP(SeuratS4, dims =  param[['select_PCs_dbl']],
                        reduction = param[['reduction_name']],
                        reduction.name = param[['umap_name']])
    SeuratS4 <- FindNeighbors(SeuratS4, dims = param[['select_PCs_dbl']],
                              reduction = param[['reduction_name']],
                              k.param = param[['k.param']],
                              prune.SNN = param[['prune.SNN']])
    # resolution was set to low value for remaining main clusters
    SeuratS4 <- FindClusters(SeuratS4, resolution = param[['resolution_dbl']],
                             algorithm = param[['cluster_algorithm']])
    # detect doublet using scDblFinder
    message('#########################  Running scDblFinder...  #########################')
    if ( param[['scdblFinder_dbr']] == 'NULL') param[['scdblFinder_dbr']] <- NULL
    if ( param[['scdblFinder_dbr.sd']] == 'NULL') param[['scdblFinder_dbr.sd']] <- NULL
    count_layers <- Layers(SeuratS4[[assay]], search = "^counts")
    if (length(count_layers) > 1) {
      message("Processing ", length(count_layers), " layers individually for scDblFinder...")
      all_scores <- setNames(rep(NA_real_, ncol(SeuratS4)), colnames(SeuratS4))
      all_classes <- setNames(rep(NA_character_, ncol(SeuratS4)), colnames(SeuratS4))
      if (param[['is_multidata']] == 'TRUE') {
        ncores <- min(parallel::detectCores() - 2, length(count_layers), 8)
        message('Number of cores available: ', ncores)
        bp <- BiocParallel::MulticoreParam(ncores, RNGseed = 123)
        dbl_list <- BiocParallel::bplapply(count_layers, function(layer) {
          cmat <- tryCatch(GetAssayData(SeuratS4, assay = assay, layer = layer),
                           error = function(e) SeuratS4[[assay]]@layers[[layer]])
          if (is.null(cmat) || is.null(dim(cmat)) || ncol(cmat) < 3) return(NULL)
          scDblFinder::scDblFinder(cmat,
                                    dbr = param[['scdblFinder_dbr']],
                                    dbr.sd = param[['scdblFinder_dbr.sd']])
        }, BPPARAM = bp)
      } else {
        set.seed(123)
        dbl_list <- lapply(count_layers, function(layer) {
          cmat <- tryCatch(GetAssayData(SeuratS4, assay = assay, layer = layer),
                           error = function(e) SeuratS4[[assay]]@layers[[layer]])
          if (is.null(cmat) || is.null(dim(cmat)) || ncol(cmat) < 3) return(NULL)
          scDblFinder::scDblFinder(cmat,
                                    dbr = param[['scdblFinder_dbr']],
                                    dbr.sd = param[['scdblFinder_dbr.sd']])
        })
      }
      for (i in seq_along(count_layers)) {
        if (is.null(dbl_list[[i]])) next
        layer_cells <- colnames(dbl_list[[i]])
        all_scores[layer_cells] <- dbl_list[[i]]$scDblFinder.score
        all_classes[layer_cells] <- as.character(dbl_list[[i]]$scDblFinder.class)
      }
      SeuratS4$doublet_scores <- all_scores[colnames(SeuratS4)]
      SeuratS4$doublet <- all_classes[colnames(SeuratS4)]
      sce <- list(scDblFinder.score = SeuratS4$doublet_scores,
                  scDblFinder.class = SeuratS4$doublet)
    } else {
      if (param[['is_multidata']] == 'TRUE') {
        ncores <- min(parallel::detectCores() - 2, 8)
        message('Number of cores available: ', ncores)
        bp <- BiocParallel::MulticoreParam(ncores, RNGseed = 123)
        sce <- scDblFinder::scDblFinder(GetAssayData(SeuratS4, assay = assay, layer = "counts"),
                                        clusters = Idents(SeuratS4),
                                        samples = SeuratS4$Sample,
                                        BPPARAM = bp,
                                        dbr = param[['scdblFinder_dbr']],
                                        dbr.sd = param[['scdblFinder_dbr.sd']])
      } else {
        set.seed(123)
        sce <- scDblFinder::scDblFinder(GetAssayData(SeuratS4, assay = assay, layer = "counts"),
                                        clusters = Idents(SeuratS4),
                                        dbr = param[['scdblFinder_dbr']],
                                        dbr.sd = param[['scdblFinder_dbr.sd']])
      }
    }
    message('######################### scDblFinder done.  #########################')
    # port the resulting scores back to the Seurat object:
    SeuratS4$doublet_scores <- sce$scDblFinder.score
    SeuratS4$doublet <- sce$scDblFinder.class
    p1 <- FeaturePlot2(SeuratS4, features = 'doublet_scores')
    p2 <- DimPlot(SeuratS4, group.by = 'doublet')
    p3 <- DimPlot(SeuratS4, group.by = 'Sample')
    SeuratMajorVersion <- gsub('\\..*$','',packageVersion('Seurat'))
    device <- ifelse(SeuratMajorVersion == 4, yes = 'pdf', no = 'png')
    ggsave(paste0(param[['outdir']],'doublet_score.',device), p1 + p2 + p3, device = device,
           width = 11, height = 3.9)
    saveRDS(SeuratS4, file = paste0(param[['outdir']],'rawObject.rds'))
    plist[['doublet_scores']] <- p1
    plist[['doublet_umap']] <- p2
    ##raw statistic. add doublet info. to raw meta data
    meta$Cellname <- rownames(meta)
    SeuratS4$Cellname <- rownames(SeuratS4@meta.data)
    meta <- left_join(meta, SeuratS4@meta.data[,c("Cellname","doublet")], by = 'Cellname')
    rownames(meta) <- meta$Cellname
    meta$doublet[is.na(meta$doublet)] <- 'doublet'
    meta$Cellname <- NULL
    statmat <- stat_num(meta, min_nFeature_RNA = param[['min.features']],
                        max_nFeature_RNA = param[['max.features']],
                        percent.mt = param[['max.mt']],
                        str.param.list = list(doublet = 'singlet'))
    write.table(statmat, file = paste0(param[['outdir']], 'sample_cell_number.txt'),
                quote = F, sep = '\t')
    print(dim(SeuratS4))
    if (param[['filter.doublet']]) {
      #SeuratS4 <- readRDS(paste0(outdir,'rawObject.rds'))
      SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                           nFeature_RNA < param[['max.features']] &
                           percent.mt < param[['max.mt']] &
                           doublet == 'singlet')
    }
  }
  # not detect doublet
  else{
    ##raw statistic
    meta <- SeuratS4@meta.data[,c("Sample","percent.mt", "percent.ribo",
                                  "nFeature_RNA","nCount_RNA")]
    statmat <- stat_num(meta, min_nFeature_RNA = param[['min.features']],
                        max_nFeature_RNA = param[['max.features']],
                        percent.mt = param[['max.mt']])
    write.table(statmat, file = paste0(param[['outdir']], 'sample_cell_number.txt'),
                quote = F, sep = '\t')
    print(dim(SeuratS4))
    if (!'NULL' %in% param[['mad_method']]) {
      SeuratS4 <- QC_MAD_large(SeuratS4, param)
    }
    SeuratS4 <- subset(SeuratS4, subset = nFeature_RNA > param[['min.features']] &
                         nFeature_RNA < param[['max.features']] &
                         nCount_RNA > param[['min.UMIs']] &
                         nCount_RNA < param[['max.UMIs']] &
                         percent.mt < param[['max.mt']])
  }
  return(list(object = SeuratS4, plotlist = plist))
}

#' Run Batch effect correction for standard (non-sketch) workflows
#'
#' Splits the assay by sample batch, runs IntegrateLayers with the chosen method,
#' then performs JoinLayers for downstream analysis.
#' This function is NOT used in the sketch workflow (see run_batch_effect_correction_sketch).
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
run_batch_effect_correction_large <- function(SeuratS4, param) {
  if (param[['batch_correct_method']] != 'NULL') {
    if (param[['normalize_method']] == 'LogNormalize') {
      assay = 'RNA'
    }else if (param[['normalize_method']] == 'SCT') {
      assay = 'SCT'
    }

    if (param[['use_RunHarmony']]) {
      SeuratS4 <- harmony::RunHarmony(SeuratS4,
                             group.by.vars = param[['batch_correct_colname']],
                             theta = param[['harmony_theta']],
                             dims.use = param[['select_PCs']])
      param[['reduction_name']] <- 'harmony'
      param[['umap_name']] <- 'umap.Harmony'
      return(list(obj = SeuratS4, par = param))
    }

    SeuratS4[[assay]] <- split(SeuratS4[[assay]],drop = T,
                               f = SeuratS4@meta.data[,param[['batch_correct_colname']]])

    message('Number of High Variable Genes: ', length(VariableFeatures(SeuratS4)))
    if (param[['batch_correct_method']] == 'harmony') {
      message('Perform integraton by harmony')
      # b. harmony
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = HarmonyIntegration,
        orig.reduction = "pca", new.reduction = "harmony",
        verbose = T, dims = param[['select_PCs']],
        assay = assay,
        features = VariableFeatures(SeuratS4),
        normalization.method = param[['normalize_method']],
        theta = param[['harmony_theta']]
      )
      param[['reduction_name']] <- 'harmony'
      param[['umap_name']] <- 'umap.Harmony'
    }

    # SeuratV3-CCA and harmony are available
    if (param[['batch_correct_method']] == 'cca') {
      message('Perform integraton by CCA')
      # a. SeuratV5-CCA
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = CCAIntegration,
        orig.reduction = "pca", new.reduction = "integrated.cca",
        verbose = T, dims = param[['select_PCs']],
        normalization.method = param[['normalize_method']],
        assay = assay,
        features = VariableFeatures(SeuratS4),
        k.weight = param[['k.weight']]
      )
      param[['reduction_name']] <- 'integrated.cca'
      param[['umap_name']] <- 'umap.CCA'
    }

    if (param[['batch_correct_method']] == 'rpca') {
      message('Perform integraton by rpca')
      # b. RPCA
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = RPCAIntegration,
        orig.reduction = "pca", new.reduction = "integrated.rpca",
        verbose = T, dims = param[['select_PCs']],
        normalization.method = param[['normalize_method']],
        assay = assay,
        features = VariableFeatures(SeuratS4),
        k.weight = param[['k.weight']]
      )
      param[['reduction_name']] <- 'integrated.rpca'
      param[['umap_name']] <- 'umap.RPCA'
    }
    if (param[['batch_correct_method']] == 'mnn') {
      message('Perform integraton by mnn')
      # c. FastMNN
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = FastMNNIntegration,
        orig.reduction = "pca", new.reduction = "integrated.mnn",
        assay = assay,
        features = VariableFeatures(SeuratS4),
        verbose = T
      )
      param[['reduction_name']] <- 'integrated.mnn'
      param[['umap_name']] <- 'umap.MNN'
    }
    if (param[['batch_correct_method']] == 'scvi') {
      message('Perform integraton by scvi')
      # Must use specific version of Seurat before running scvi. See https://github.com/satijalab/seurat/issues/7944
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = scVIIntegration,
        groups = param[['batch_correct_colname']], dims = param[['select_PCs']],
        normalization.method = param[['normalize_method']],
        orig.reduction = "pca", new.reduction = "integrated.scvi",
        assay = assay,
        features = VariableFeatures(SeuratS4),
        conda_env = param[['python_env']], verbose = T
      )
      param[['reduction_name']] <- 'integrated.scvi'
      param[['umap_name']] <- 'umap.SCVI'
    }
    # JoinLayers — safe here because this function is only called for non-sketch workflows
    # (smaller data where joining all layers into memory is acceptable).
    # For large data, use sketch workflow instead.
    SeuratS4 <- JoinLayers(SeuratS4, assay = assay)
  }else{
    message('Skip batch effect correction.')
  }
  return(list(obj = SeuratS4, par = param))
}

#' Run batch effect correction on the sketch assay (sketch workflow)
#'
#' The sketch assay already has per-sample layers (preserved from SketchData).
#' This function runs IntegrateLayers directly on the sketch assay using the
#' chosen method. No JoinLayers is performed — layers remain split for optional
#' downstream projection to the full dataset.
#'
#' @export
#' @param SeuratS4 A Seurat object.
#' @param param List. Named list of parameters for the pipeline step.
run_batch_effect_correction_sketch <- function(SeuratS4, param) {
  method <- param[['batch_correct_method']]
  if (method == 'NULL') {
    message('No batch correction requested for sketch workflow.')
    param[['reduction_name']] <- 'pca'
    param[['umap_name']] <- 'umap'
    return(list(obj = SeuratS4, par = param))
  }

  message('Integrating sketch cells using method: ', method)

  if (method == 'harmony') {
    if (isTRUE(param[['use_RunHarmony']])) {
      SeuratS4 <- harmony::RunHarmony(SeuratS4,
                             group.by.vars = param[['batch_correct_colname']],
                             theta = param[['harmony_theta']],
                             dims.use = param[['select_PCs']],
                             reduction = 'pca',
                             assay.use = 'sketch')
      param[['reduction_name']] <- 'harmony'
      param[['umap_name']] <- 'umap.Harmony'
    } else {
      SeuratS4 <- IntegrateLayers(
        object = SeuratS4, method = HarmonyIntegration,
        orig.reduction = "pca", new.reduction = "harmony",
        verbose = TRUE, dims = param[['select_PCs']],
        assay = "sketch",
        normalization.method = "LogNormalize"
      )
      param[['reduction_name']] <- 'harmony'
      param[['umap_name']] <- 'umap.Harmony'
    }
  } else if (method == 'rpca') {
    SeuratS4 <- IntegrateLayers(
      object = SeuratS4, method = RPCAIntegration,
      orig.reduction = "pca", new.reduction = "integrated.rpca",
      verbose = TRUE, dims = param[['select_PCs']],
      assay = "sketch",
      normalization.method = "LogNormalize",
      k.weight = param[['k.weight']]
    )
    param[['reduction_name']] <- 'integrated.rpca'
    param[['umap_name']] <- 'umap.RPCA'
  } else if (method == 'cca') {
    SeuratS4 <- IntegrateLayers(
      object = SeuratS4, method = CCAIntegration,
      orig.reduction = "pca", new.reduction = "integrated.cca",
      verbose = TRUE, dims = param[['select_PCs']],
      assay = "sketch",
      normalization.method = "LogNormalize",
      k.weight = param[['k.weight']]
    )
    param[['reduction_name']] <- 'integrated.cca'
    param[['umap_name']] <- 'umap.CCA'
  } else if (method == 'mnn') {
    SeuratS4 <- IntegrateLayers(
      object = SeuratS4, method = FastMNNIntegration,
      orig.reduction = "pca", new.reduction = "integrated.mnn",
      assay = "sketch",
      verbose = TRUE
    )
    param[['reduction_name']] <- 'integrated.mnn'
    param[['umap_name']] <- 'umap.MNN'
  } else if (method == 'scvi') {
    SeuratS4 <- IntegrateLayers(
      object = SeuratS4, method = scVIIntegration,
      groups = param[['batch_correct_colname']],
      dims = param[['select_PCs']],
      normalization.method = "LogNormalize",
      orig.reduction = "pca", new.reduction = "integrated.scvi",
      assay = "sketch",
      conda_env = param[['python_env']], verbose = TRUE
    )
    param[['reduction_name']] <- 'integrated.scvi'
    param[['umap_name']] <- 'umap.SCVI'
  }

  # NOTE: No JoinLayers here — the sketch assay keeps its per-sample layer structure.
  # This allows optional ProjectIntegration/ProjectData later.
  return(list(obj = SeuratS4, par = param))
}


#' Run QC and clustering using Seurat v5
#'
#' Two modes:
#' 1. Sketch workflow (sketch_integration = TRUE):
#'    - For large datasets with millions of cells
#'    - Samples representative cells via LeverageScore
#'    - Processes sketched cells in-memory (PCA, integration, clustering, UMAP)
#'    - Optionally projects integration back to full dataset
#'    - Avoids JoinLayers on the full RNA assay
#'    - Supports input: (a) multi-sample Seurat RDS with split layers, (b) merged 10X mtx data
#' 2. Standard workflow (sketch_integration = FALSE):
#'    - For smaller datasets where full in-memory processing is feasible
#'    - Normal JoinLayers workflow
#'
#' @export
#' @param param List. Named list of parameters for the pipeline step.
PHASE1_run_Seurat_v5_QC_clustering_large <- function(param) {
  ##########################################
  ##### check parameter list

  if (class(param) != 'list') {
    stop('Please input parameter using list object.')
  }
  template <- PHASE1_run_Seurat_v5_QC_clustering_param_template_large()
  missing <- names(template)[!names(template) %in% names(param)]
  if (length(missing) > 0) {
    message('Some parameters were not specified, and would be set to default as showed below.')
    print(template[names(template) %in% missing])
  }
  param[missing] <- template[missing]
  ###########################################
  if (!dir.exists(param[['outdir']])) dir.create(param[['outdir']])
  if (!dir.exists(param[['outdir']])) stop('Could not create out directory: ',param[['outdir']])
  ##########################################

  use_sketch <- isTRUE(param[['sketch_integration']] %in% c('TRUE', 'T', TRUE))
  if (use_sketch) {
    message('=== Sketch workflow enabled for large-scale data ===')
    message('Sketch cells per sample: ', param[['sketch_ncells']])
    if (param[['normalize_method']] == 'SCT') {
      warning('SCT normalization is not supported in sketch mode. Using LogNormalize.')
      param[['normalize_method']] <- 'LogNormalize'
    }
  }

  ##########################################
  # 1. Create / Load Seurat object
  message('#########################  1. Create / Load Seurat object.  #########################')

  if (param[['object']] == 'NULL') {
    # -------------------------------------------
    # Case A: Load from 10X mtx (sample list)
    # -------------------------------------------
    message('Load raw matrices from:')
    message(param[['samplelist']])
    samplelist <- read.table(param[['samplelist']], sep = '\t', header = T, stringsAsFactors = F)
    print(head(samplelist))
    objlist <- list()
    for (i in 1:nrow(samplelist)) {
      data <- Read10X(data.dir = samplelist$datadir[i])
      dataset_name <- samplelist$samplename[i]
      colnames(data) <- paste0(dataset_name, '_cell_', colnames(data))
      obj <- CreateSeuratObject(counts = data, min.cells = 0,
                                min.features = 0, project = param[['project']])
      objlist[[dataset_name]] <- obj
    }
    n_obj <- length(objlist)
    if (n_obj > 1) {
      SeuratS4 <- merge(objlist[[1]], y = unname(objlist[-1]))
      # merge() in Seurat v5 creates Assay5 with per-sample layers automatically
      # Do NOT JoinLayers — keep layers split for both sketch and standard workflows
    } else {
      SeuratS4 <- objlist[[1]]
    }
    SeuratS4$Cellname <- colnames(SeuratS4)
    if (param[['is_multidata']] == 'TRUE' | nrow(samplelist) > 1) {
      SeuratS4$Sample <- gsub('_cell_.*$', '', colnames(SeuratS4))
    } else {
      SeuratS4$Sample <- param[['project']]
    }
  } else {
    # -------------------------------------------
    # Case B: Load from Seurat RDS
    # -------------------------------------------
    message('Loading Seurat object from: ', param[['object']])
    main_obj <- readRDS(param[['object']])

    # Optional subsetting
    if (param[['subset_colname']] != 'NULL') {
      cells_keep <- colnames(main_obj)[main_obj@meta.data[, param[['subset_colname']]] %in% param[['subset_type']]]
      SeuratS4 <- subset(main_obj, cells = cells_keep)
      message(paste0('Subset ', paste(param[['subset_type']], collapse = ','), ' (', length(cells_keep), ')',
                     ' from main object (', ncol(main_obj), ')'))
    } else {
      SeuratS4 <- main_obj
    }
    if (param[['normalize_method']] == 'LogNormalize') {
      assay = 'RNA'
    }else if (param[['normalize_method']] == 'SCT') {
      assay = 'SCT'
    }
    # Ensure Assay5 format (required for layers, split, and SketchData)
    if (!inherits(SeuratS4[['RNA']], 'Assay5')) {
      message('Converting RNA assay from Assay (v3) to Assay5 (required for sketch/layer support)...')
      counts_mat <- GetAssayData(SeuratS4, assay = assay, layer = 'counts')
      meta_data <- SeuratS4@meta.data
      SeuratS4 <- CreateSeuratObject(counts = counts_mat,
                                     meta.data = meta_data,
                                     min.cells = 0,
                                     project = param[['project']])
    }
  }

  # Ensure Sample column exists in metadata
  if (!'Sample' %in% colnames(SeuratS4@meta.data)) {
    if (param[['sample_colname']] != 'NULL') {
      SeuratS4$Sample <- SeuratS4@meta.data[, param[['sample_colname']]]
    } else {
      message('Sample was not specified in meta.data. Use orig.ident instead.')
      SeuratS4$Sample <- SeuratS4$orig.ident
    }
  }
  SeuratS4$Sample <- as.vector(SeuratS4$Sample)
  SeuratS4$Cellname <- colnames(SeuratS4)
  SeuratS4$log1pCount <- log(SeuratS4$nCount_RNA + 1)
  SeuratS4$log1pGene <- log(SeuratS4$nFeature_RNA + 1)

  ############################################
  # 2. QC of raw data
  message('#########################  2. Run QC before filtering.  #########################')
  plist <- list()
  if (param[['perform.qc']]) {
    message(param[['species']])
    obj_list <- QC_raw(object = SeuratS4, species = param[['species']],
                       outdir = param[['outdir']],
                       max.mt = param[['max.mt']],
                       min.features = param[['min.features']],
                       max.features = param[['max.features']],
                       multi.samples = param[['is_multidata']],
                       do_cellcycle = param[['cal_cellcycle']],
                       plot.raw = param[['plot.raw']])
    SeuratS4 <- obj_list$object
    plist <- c(plist, obj_list$plotlist)
  }

  ###########################################
  # 3. Detect doublet and filter
  message('#########################  3. Find low-quality cells and filter.  #########################')
  obj_list <- run_doublet_and_filter_large(SeuratS4, param)
  SeuratS4 <- obj_list$object
  plist <- c(plist, obj_list$plotlist)

  message('#########################  4. Complete filtering.  #########################')
  print(dim(SeuratS4))

  ###########################################
  # === BRANCH: Sketch workflow vs Standard workflow ===

  if (use_sketch) {
    # ============================================================
    # SKETCH WORKFLOW (large data — no JoinLayers on RNA assay)
    # ============================================================
    #
    # Follows Seurat v5 official tutorial:
    #   1. Split RNA assay by sample → per-sample layers
    #   2. NormalizeData + FindVariableFeatures on split RNA (for LeverageScore)
    #   3. SketchData → creates sketch assay (~5000 cells per sample, in-memory)
    #   4. Switch to sketch assay for heavy computation
    #   5. Normalize, HVG, Scale, PCA on sketch assay
    #   6. IntegrateLayers on sketch assay (layers = samples)
    #   7. Cluster + UMAP on sketch cells
    #   8. (Optional) ProjectIntegration + ProjectData back to full RNA assay
    # ============================================================

    message('#########################  5. Sketch workflow (large data).  #########################')

    # ---- 5a. Split RNA assay into per-sample layers ----
    # In Seurat v5, split() creates one layer per unique value of f
    # SketchData will later downsample each layer independently
    message('Splitting RNA assay by sample...')
    current_counts_layers <- Layers(SeuratS4[['RNA']], search = 'counts')
    if (length(current_counts_layers) <= 1) {
      # Not yet split (single "counts" layer)
      SeuratS4[['RNA']] <- split(SeuratS4[['RNA']], f = SeuratS4$Sample)
      message('  -> Created ', length(Layers(SeuratS4[['RNA']], search = 'counts')), ' layers')
    } else {
      message('  -> RNA assay already split into ', length(current_counts_layers), ' layers. Skipping split.')
    }

    # ---- 5b. Quick normalization + HVG on RNA assay (for LeverageScore computation) ----
    message('Normalizing RNA assay (for LeverageScore)...')
    SeuratS4 <- NormalizeData(SeuratS4, verbose = FALSE)
    SeuratS4 <- FindVariableFeatures(SeuratS4, selection.method = 'vst',
                                     nfeatures = param[['nFeatures']], verbose = FALSE)

    # ---- 5c. SketchData: sample representative cells (atoms) ----
    # SketchData downsamples each layer to ncells cells using LeverageScore sampling.
    # The sketch assay is created in-memory with the sampled cells.
    message('Sampling representative cells via SketchData (', param[['sketch_ncells']], ' per sample)...')
    SeuratS4 <- SketchData(object = SeuratS4,
                           ncells = param[['sketch_ncells']],
                           method = "LeverageScore",
                           sketched.assay = "sketch")
    message('  -> Sketch assay contains ', ncol(SeuratS4), ' cells')

    # ---- 5d. Switch to sketch assay for downstream analysis ----
    DefaultAssay(SeuratS4) <- "sketch"

    # ---- 5e. Normalize, HVG, Scale, PCA on the sketch assay ----
    message('Processing sketch assay (normalize, HVG, scale, PCA)...')
    SeuratS4 <- NormalizeData(SeuratS4, normalization.method = "LogNormalize",
                              scale.factor = param[['scale.factor']], verbose = FALSE)
    SeuratS4 <- FindVariableFeatures(SeuratS4, selection.method = 'vst',
                                     nfeatures = param[['nFeatures']], verbose = FALSE)
    SeuratS4 <- ScaleData(SeuratS4, verbose = FALSE)
    SeuratS4 <- RunPCA(SeuratS4, npcs = param[['npcs']], verbose = FALSE)

    # Elbow plot
    p <- ElbowPlot(SeuratS4, ndims = param[['npcs']])
    ggsave(paste0(param[['outdir']], "Select_pc_sketch.pdf"), p, width = 8, height = 7)
    plist[['ElbowPlot_sketch']] <- p

    # ---- 5f. Integration on the sketch assay ----
    if (param[['batch_correct_method']] != 'NULL') {
      message('Integrating sketch cells across samples...')
      obj_param <- run_batch_effect_correction_sketch(SeuratS4, param)
      SeuratS4 <- obj_param$obj
      param <- obj_param$par
    } else {
      param[['reduction_name']] <- 'pca'
      param[['umap_name']] <- 'umap'
    }

    # ---- 5g. UMAP + Clustering on sketch cells ----
    message('Running UMAP and clustering on sketch cells...')
    set.seed(123)
    SeuratS4 <- RunUMAP(SeuratS4, reduction = param[['reduction_name']],
                        reduction.name = param[['umap_name']],
                        dims = param[['select_PCs']],
                        return.model = TRUE, verbose = FALSE)
    SeuratS4@reductions$umap <- SeuratS4@reductions[[param[['umap_name']]]]

    set.seed(123)
    SeuratS4 <- FindNeighbors(SeuratS4, dims = param[['select_PCs']],
                              reduction = param[['reduction_name']],
                              k.param = param[['k.param']],
                              prune.SNN = param[['prune.SNN']])
    SeuratS4 <- FindClusters(SeuratS4, resolution = param[['resolution']],
                             algorithm = param[['cluster_algorithm']])

    # Plot sketch UMAP
    p1 <- DimPlot(SeuratS4, reduction = param[['umap_name']]) + ggtitle('Sketch: Clusters')
    p2 <- DimPlot(SeuratS4, group.by = 'Sample', reduction = param[['umap_name']]) + ggtitle('Sketch: Sample')
    ggsave(paste0(param[['outdir']], 'UMAP_sketch.pdf'),
           patchwork::wrap_plots(p1, p2), width = 12, height = 4.8)
    plist[['umap_sketch_clusters']] <- p1
    plist[['umap_sketch_sample']] <- p2

    if (isTRUE(param[['save.final.rds']])) {
      saveRDS(SeuratS4, file = paste0(param[['outdir']], 'final_obj_sketch.rds'))
    }

    # ---- 5h. (Optional) Project integration back to full dataset ----
    project_back <- isTRUE(param[['sketch_project_back']] %in% c('TRUE', 'T', TRUE))
    if (project_back) {
      message('Projecting integration and labels to full dataset...')

      # Resplit sketch assay by sample (required by ProjectIntegration)
      SeuratS4[["sketch"]] <- split(SeuratS4[["sketch"]], f = SeuratS4$Sample)

      # Project the integration reduction to all cells in the RNA assay
      # This creates <reduction>.full in the RNA assay — no JoinLayers needed
      SeuratS4 <- ProjectIntegration(object = SeuratS4,
                                     sketched.assay = "sketch",
                                     assay = "RNA",
                                     reduction = param[['reduction_name']])

      # Project cluster labels to full dataset
      full_reduction <- paste0(param[['reduction_name']], '.full')
      SeuratS4 <- ProjectData(object = SeuratS4,
                              sketched.assay = "sketch",
                              assay = "RNA",
                              sketched.reduction = param[['reduction_name']],
                              full.reduction = full_reduction,
                              dims = param[['select_PCs']],
                              refdata = list(sketch_clusters = 'seurat_clusters'))

      # Compute UMAP on the full integrated space
      SeuratS4 <- RunUMAP(SeuratS4, reduction = full_reduction,
                          dims = 1:min(30, param[['dims.use']]),
                          reduction.name = "umap.full",
                          reduction.key = "UMAPfull_",
                          verbose = FALSE)

      # Plot full UMAP
      p3 <- DimPlot(SeuratS4, reduction = "umap.full", group.by = "Sample",
                     alpha = 0.1) + ggtitle('Full: Sample')
      p4 <- DimPlot(SeuratS4, reduction = "umap.full", group.by = "sketch_clusters",
                     alpha = 0.1) + ggtitle('Full: Projected Clusters')
      ggsave(paste0(param[['outdir']], 'UMAP_full.pdf'),
             patchwork::wrap_plots(p3, p4), width = 12, height = 4.8)

      if (isTRUE(param[['save.final.rds']])) {
        saveRDS(SeuratS4, file = paste0(param[['outdir']], 'final_obj_full.rds'))
      }
    }

    # ---- 5i. Differential expression on sketch cells ----
    if (param[['do_DEG_wilcox']] == 'TRUE') {
      message('Finding markers on sketch assay...')
      # JoinLayers on sketch is safe — it's small and in-memory
      SeuratS4[["sketch"]] <- JoinLayers(SeuratS4[["sketch"]])
      mmk <- FindAllMarkers(SeuratS4, only.pos = TRUE, assay = "sketch",
                            max.cells.per.ident = 500)
      write.table(mmk, quote = FALSE, sep = '\t',
                  file = paste0(param[['outdir']], 'FindAllMarkers_sketch.xls'))
    }

  } else {
    # ============================================================
    # STANDARD WORKFLOW (smaller data — JoinLayers acceptable)
    # ============================================================

    #################################################
    # 5. Normalization
    message('#########################  5. Perform normalization. #########################')
    if (param[['perform.normalize']]) SeuratS4 <- run_normalization_large(SeuratS4, param)

    ###########################################
    # 6. PCA
    message('#########################  6. Perform linear dimensional reduction (PCA). ########################')
    if (param[['perform.pca']]) {
      obj_list <- run_pca_large(SeuratS4, param)
      SeuratS4 <- obj_list$object
      plist <- c(plist, obj_list$plotlist)
    }
    if (isTRUE(param[['save.filtered.rds']])) {
      saveRDS(SeuratS4, file = paste0(param[['outdir']], 'filtered_obj.rds'))
    }

    ##############################################
    # 7. Batch effect correction
    message('#########################  7. Batch effect correction.  #########################')
    obj_param <- run_batch_effect_correction_large(SeuratS4, param)
    SeuratS4 <- obj_param$obj
    param <- obj_param$par

    ###############################################
    # 8. UMAP
    message('#########################  8. Run UMAP.  #########################')
    if (param[['normalize_method']] == 'LogNormalize') {
      assay <- 'RNA'
    } else if (param[['normalize_method']] == 'SCT') {
      assay <- 'SCT'
    }
    DefaultAssay(SeuratS4) <- assay
    set.seed(123)
    SeuratS4 <- RunUMAP(SeuratS4, reduction = param[['reduction_name']],
                        reduction.name = param[['umap_name']],
                        dims = param[['select_PCs']])
    SeuratS4@reductions$umap <- SeuratS4@reductions[[param[['umap_name']]]]
    SeuratS4$UMAP_1 <- SeuratS4@reductions[[param[['umap_name']]]]@cell.embeddings[, 1]
    SeuratS4$UMAP_2 <- SeuratS4@reductions[[param[['umap_name']]]]@cell.embeddings[, 2]

    #############################################
    # 9. Clustering
    message('#########################  9. Cluster the cells.  #########################')
    set.seed(123)
    SeuratS4 <- FindNeighbors(SeuratS4, dims = param[['select_PCs']],
                              reduction = param[['reduction_name']],
                              k.param = param[['k.param']],
                              prune.SNN = param[['prune.SNN']])
    SeuratS4 <- FindClusters(SeuratS4, resolution = param[['resolution']],
                             algorithm = param[['cluster_algorithm']])
    p1 <- DimPlot(SeuratS4, reduction = param[['umap_name']])
    p2 <- DimPlot(SeuratS4, group.by = 'Sample', reduction = param[['umap_name']])
    ggsave(paste0(param[['outdir']], 'UMAP.pdf'),
           patchwork::wrap_plots(p1, p2), width = 12, height = 4.8)
    plist[['umap_seurat_clusters']] <- p1
    plist[['umap_sample']] <- p2

    if (isTRUE(param[['save.final.rds']])) {
      saveRDS(SeuratS4, file = paste0(param[['outdir']], 'final_obj.rds'))
    }

    ############################################
    # 10. DEG analysis
    if (param[['do_DEG_wilcox']] == 'TRUE') {
      message('#########################  10. Do DEG analysis of clusters.  #########################')
      mmk <- FindAllMarkers(SeuratS4, only.pos = TRUE)
      write.table(mmk, quote = FALSE, sep = '\t',
                  file = paste0(param[['outdir']], 'FindAllMarkers.xls'))
    }
  }

  ############################################
  message('########################  PHASE1: QC and clustering were done.  #########################')
  message('All the results were stored at ', param[['outdir']], '\n\n PHASE1 was done successfully!')

  if (isTRUE(param[['return.plot']])) {
    return(list(object = SeuratS4, plotlist = plist))
  } else {
    return(SeuratS4)
  }
}

#' Parameter template for PHASE1_run_Seurat_v5_QC_clustering_large.
#'
#' @export
PHASE1_run_Seurat_v5_QC_clustering_param_template_large <- function() {
  ##config
  param <- list()
  param[['samplelist']] <- "NULL"
  param[['object']] <- "NULL"
  param[['subset_colname']] <- 'NULL'
  param[['subset_type']] <- c('Macrophage')
  param[['sample_colname']] <- 'NULL'
  param[['project']] <- 'Example_project'
  param[['outdir']] <- './result/'
  param[['min.cells']] <- 0
  param[['min.features']] <- 200
  param[['max.features']] <- Inf
  param[['min.UMIs']]  <- -Inf
  param[['max.UMIs']] <- Inf
  param[['max.mt']] <- 10
  param[['mad_method']] <- 'NULL' # scuttle or self
  param[['mad.outlier.metric']] <- 'percent.mt'
  param[['mad.outlier.coef']] <- 5
  param[['mad.outlier.constant']] <- 1
  param[['mad.outlier.type']] <- 'higher'
  param[['cal_cellcycle']] <- 'TRUE'
  param[['plot.raw']] <- 'TRUE'
  param[['normalize_method']] <- 'LogNormalize' #### 'LogNormalize','SCT'
  param[['conserve.memory']] <- FALSE # Set TRUE for large dataset when running SCT
  param[['return.only.var.genes']] <- FALSE
  param[['SCT.n.cores']]  <- 4
  param[["scale.factor"]] = 10000
  param[['var.to.regress']] <- c('NULL')
  param[['scale.all.gene']] <- FALSE
  param[['nFeatures']] <- 2000
  param[['vargene.method']] = 'vst'
  param[['tsne_method']] <- 'Rtsne'
  param[['npcs']] = 50
  param[['dims.use']] <- 30
  param[['select_PCs']] <- 1:param[['dims.use']]
  param[['reduction_name']] <- 'pca'
  param[['batch_correct_method']] <- 'NULL' #### 'cca','rpca','harmony','fastmnn','scvi'
  param[['batch_correct_colname']] <- 'Sample'
  param[['harmony_theta']] <- 2
  param[['use_RunHarmony']] <- FALSE
  param[['k.param']] <- 30
  param[['prune.SNN']] <- 1/15
  param[['resolution']] <- 0.8
  param[['cluster_algorithm']] <- 1
  param[['perplexity']] <- 30
  param[['nn.eps']] <- 0
  param[['n.start']] <- 50
  param[['min_mean']] <- 0.0125
  param[['max_mean']] <- 3
  param[['min_disp']] <- 0.5
  param[['detect.doublet']] <- 'NULL' ### scDblFinder or scrublet
  param[['scdblFinder_dbr']] <- 'NULL'
  param[['scdblFinder_dbr.sd']] <- 'NULL'
  param[['select_PCs_dbl']] <- param[['select_PCs']]
  param[['resolution_dbl']] <- 0.3
  param[['filter.doublet']] <- F
  param[['python_home']] <- '/home/jasper/.conda/envs/Seurat_v5/bin/python'
  param[['python_env']] <- gsub('bin.*$','',param[['python_home']])
  param[['expected.doublet.rate']] <- 0.05
  param[['max.doublet.rate']] <- 0.2
  param[['is_multidata']] <- 'TRUE'
  param[['species']] <- 'Human'
  param[['do_DEG_wilcox']] <- 'FALSE'
  param[['remove_noise']] <- 'FALSE'
  param[['k.weight']] <- 100
  param[['umap_name']] <- 'umap'
  param[['sketch_integration']] <- 'FALSE'
  param[['sketch_ncells']] <- 5000
  param[['sketch_project_back']] <- 'FALSE'  # Whether to project integration back to full dataset
  param[['return.plot']] <- F
  param[['save.filtered.rds']] <- F
  param[['save.final.rds']] <- F
  param[['perform.qc']] <- T
  param[['perform.normalize']] <- T
  param[['perform.pca']] <- T
  return(param)
}
