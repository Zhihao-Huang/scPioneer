#BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
#                       'limma', 'S4Vectors', 'SingleCellExperiment',
#                       'SummarizedExperiment', 'batchelor', 'Matrix.utils'))

#### There is still connection problem when installing local github package.
#devtools::install_local('/BGFS1/projectdata/jasper/software/monocle3-master/')
####Timeout was reached: [api.github.com] Resolving timed out after 10000 milliseconds
####remove the last 3 rows in DESCRIPTION files:
#Remotes:
#    VPetukhov/ggrastr,
#    cole-trapnell-lab/leidenbase
####install depended github packages from local files:
#install.packages('ggrastr')
#devtools::install_local('/BGFS1/projectdata/jasper/software/leidenbase-master')
#### re-install monocle3 again. It worked.
##devtools::install_local('/BGFS1/projectdata/jasper/software/monocle3-master/')

#library(monocle3)
#message('Version of monocle3: ')
#message(packageVersion('monocle3'))

#' Run monocle 3 trajectory analysis.
#'
#' @param object A Seurat object.
#' @param annotation Character. Column name in meta.data for cell type annotation used for root cell identification.
#' @param initial.celltype Character. Cell type to use as root for pseudotime. Default is NULL (uses first cell type).
#' @param batch.effect Character. Column name for batch effect correction. Default is NULL.
#' @param batch.effect.continuous Character. Formula string for continuous batch effect variables. Default is NULL.
#' @param max_components Integer. Maximum number of UMAP components. Default is 2.
#' @param use.seurat.preprocess Logical. If TRUE, use Seurat preprocessing embeddings. Default is FALSE.
#' @param seurat.preprocess.method Character. Seurat reduction method for preprocessing. Default is NULL.
#' @param use.seurat.reduction Logical. If TRUE, use Seurat reduction embeddings for UMAP. Default is FALSE.
#' @param seurat.embeddings.method Character. Seurat reduction method for embeddings. Default is NULL.
#' @param num_dim Integer. Number of dimensions for preprocessing. Default is 50.
#' @param preprocess_method Character. Preprocessing method ("PCA" or "Aligned"). Default is "PCA".
#' @param reduction_method Character. Dimensional reduction method for visualization. Default is "UMAP".
#' @param cluster_method Character. Clustering method. Default is "leiden".
#' @param k Integer. Number of nearest neighbors for clustering. Default is 20.
#' @param umap.metric Character. Distance metric for UMAP. Default is "cosine".
#' @param umap.min_dist Numeric. Minimum distance for UMAP (smaller = tighter clusters). Default is 0.1.
#' @param umap.n_neighbors Integer. Number of neighbors for UMAP. Default is 15L.
#' @param umap.fast_sgd Logical. Use fast SGD for UMAP. Default is FALSE.
#' @param umap.nn_method Character. Nearest neighbor method for UMAP. Default is "annoy".
#' @param n.cores Integer. Number of cores to use. Default is 16.
#' @param use_partition Logical. If TRUE, use partition-based clustering. Default is TRUE.
#' @param close_loop Logical. If TRUE, close loops in trajectory graph. Default is TRUE.
#' @param learn_graph_control List. Additional parameters for learn_graph. Default is NULL.
#' @param save.files Logical. If TRUE, save plots and model to outdir. Default is FALSE.
#' @param outdir Character. Output directory for saved files. Default is NULL.
#' @param pt.size Numeric. Point size in saved plots. Default is 0.5.
#' @param return.obj Logical. If TRUE, return the monocle3 CellDataSet object. Default is TRUE.
#' @return A Monocle3 \code{cell_data_set} object if \code{return.obj = TRUE};
#'   otherwise, saves results to files and returns nothing.
#' @examples
#' ## Don't run
#' run_monocle3(object = pbmc, annotation = 'Annotation',
#'  initial.celltype = 'NK',
#' use.seurat.preprocess = F, use.seurat.reduction = T,
#' seurat.preprocess.method = NULL, seurat.embeddings.method = 'umap',
#' save.files = T, outdir = './', return.obj = F, n.cores = 16)
#' mono3 <- readRDS('./mono3.rds')
#' plot_cells(mono3,color_cells_by = 'Annotation',
#' label_groups_by_cluster=FALSE, label_leaves=FALSE, label_branch_points=FALSE)
#' @export
run_monocle3 <- function(object,
                         annotation,
                         initial.celltype = NULL,
                         batch.effect = NULL,
                         batch.effect.continuous = NULL,
                         max_components = 2,
                         use.seurat.preprocess = F,
                         seurat.preprocess.method = NULL,
                         use.seurat.reduction = F,
                         seurat.embeddings.method = NULL,
                         num_dim = 50,
                         preprocess_method = 'PCA',
                         reduction_method = 'UMAP',
                         cluster_method = 'leiden',
                         k = 20,
                         umap.metric = "cosine",
                         umap.min_dist = 0.1,
                         umap.n_neighbors = 15L,
                         umap.fast_sgd = FALSE,
                         umap.nn_method = "annoy",
                         n.cores = 16,
                         use_partition = T,
                         close_loop = T,
                         learn_graph_control = NULL,
                         save.files = F, outdir = NULL,
                         pt.size = 0.5,
                         return.obj = T) {
  if (!is.null(outdir)) {
    if (!dir.exists(outdir)) {
      message(outdir)
      stop('Not such directory.')
    }
  }
  expression_matrix <- GetAssayData(object, slot = 'counts')
  cell_metadata <- object@meta.data
  gene_annotation <- data.frame(id = rownames(object),
                                gene_short_name = rownames(object),
                                num_cells_expressed = apply(expression_matrix,1,
                                                            function(x) sum(x>0)))
  cds <- new_cell_data_set(expression_matrix,
                           cell_metadata = cell_metadata,
                           gene_metadata = gene_annotation)
  
  #Pre-process the data
  cds <- preprocess_cds(cds, num_dim = num_dim, method = preprocess_method)
  if (use.seurat.preprocess) {
    reducedDim(cds,type = preprocess_method) <- object@reductions[[seurat.preprocess.method]]@cell.embeddings
  }
  if (!is.null(batch.effect)) {
    cds <- align_cds(cds, 
                     alignment_group = batch.effect, 
                     residual_model_formula_str = batch.effect.continuous)
    preprocess_method <- 'Aligned'
  }
   #Reduce dimensionality and visualize the results
  cds <- reduce_dimension(cds,
                          max_components = max_components, 
                          preprocess_method = preprocess_method,
                          reduction_method = reduction_method,
                          umap.metric = umap.metric,
                          umap.min_dist = umap.min_dist,
                          umap.n_neighbors = umap.n_neighbors,
                          umap.fast_sgd = umap.fast_sgd,
                          umap.nn_method = umap.nn_method,
                          cores = n.cores
                          )
  if (use.seurat.reduction) {
    reducedDim(cds,type = reduction_method) <- object@reductions[[seurat.embeddings.method]]@cell.embeddings
  }
  #Cluster your cells
  if (use_partition) {
    cds <- cluster_cells(cds,
                         reduction_method = reduction_method, 
                         k = k, 
                         cluster_method = cluster_method)
    #plot_cells(cds, color_cells_by = "partition")
  }
  #Learn the trajectory graph
  cds <- learn_graph(cds, 
                     use_partition = use_partition, 
                     close_loop = close_loop, 
                     learn_graph_control = learn_graph_control)
  #cds <- order_cells(cds)
  # a helper function to identify the root principal points:
  if (is.null(initial.celltype)) {
    initial.celltype <- unique(colData(cds)[, annotation])[1]
  }
  get_earliest_principal_node <- function(cds, annotation, initial.celltype){
    cell_ids <- which(colData(cds)[, annotation] == initial.celltype)
    closest_vertex <-cds@principal_graph_aux[[reduction_method]]$pr_graph_cell_proj_closest_vertex
    closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
    root_pr_nodes <- igraph::V(principal_graph(cds)[[reduction_method]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
    root_pr_nodes
  }
  cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds, annotation, initial.celltype))
  if (save.files) {
    #saveRDS(cds, file = paste0(outdir,'mono3.rds'))
    save(cds, file = paste0(outdir,"mono3.Rdata"))
    p1 <- plot_cells(cds,cell_size = pt.size,
                    color_cells_by = annotation,
                    label_groups_by_cluster=FALSE,
                    label_leaves=FALSE,
                    label_branch_points=FALSE)
    p2 <- plot_cells(cds,cell_size = pt.size,
                    color_cells_by = "pseudotime",
                    label_cell_groups=FALSE,
                    label_leaves=FALSE,
                    label_branch_points=FALSE,
                    graph_label_size=1.5)
    pdf(paste0(outdir, 'monocle3_annotation.pdf'),8,6)
    print(p1)
    dev.off()
    pdf(paste0(outdir, 'monocle3_pseudotime.pdf'),8,6)
    print(p2)
    dev.off()
  }
  if (return.obj) {
    return(cds)
  }
}

