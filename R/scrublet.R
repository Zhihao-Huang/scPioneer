#' Scrublet: computational identification of cell doublets in single-cell transcriptomic data
#'
#' See preprint: Scrublet: computational identification of cell doublets in single-cell transcriptomic data
#' Samuel L Wolock, Romain Lopez, Allon M Klein.  bioRxiv 357368; doi: https://doi.org/10.1101/357368
#' @param seurat_obj A Seurat object upon which to perform Scrublet.
#' @param python_home Character. The python home directory where Scrublet is installed. Default is system("which python").
#' @param return_results_only Logical. If TRUE, return only scrublet output list. Default is FALSE.
#' @param min_counts Integer. Minimum counts per gene (passed to scrublet). Default is 2.
#' @param min_cells Integer. Minimum cells per gene (passed to scrublet). Default is 3.
#' @param expected_doublet_rate Numeric. Expected fraction of transcriptomes that are doublets, typically 0.05-0.1. Default is 0.06.
#' @param min_gene_variability_pctl Integer. Minimum gene variability percentile. Default is 85.
#' @param n_prin_comps Integer. Number of principal components to use. Default is 50.
#' @param sim_doublet_ratio Integer. Number of doublets to simulate relative to observed transcriptomes. Default is 2.
#' @param n_neighbors Integer. Number of neighbors for KNN classifier. Default is round(0.5*sqrt(n_cells)).
#' @return If return_results_only is TRUE, a list with doublet_scores and predicted_doublets. Otherwise, the input Seurat object with added meta.data columns (doublet_scores, predicted_doublets).
#' @importFrom reticulate use_python
#' @importFrom reticulate source_python
#' @examples
#' cds <- as.CellDataSet(pbmc, assay = 'RNA', reduction = 'umap')
#' python_home <- '/BGFS1/home/jasper/.conda/envs/scrublet_0.2.2/bin/python'
#' scrublet_res <- scrublet_R(cds, python_home = python_home,
#' return_results_only = T,min_cells = 3,
#' expected_doublet_rate = 0.05)
#' SeuratS4$doublet_scores <- scrublet_res$doublet_scores
#' # plot hist
#' p <- ggplot(data.frame(doublet_scores = SeuratS4$doublet_scores),
#' aes(x = doublet_scores)) + geom_histogram(bins = 200) +
#' scale_y_log10() + theme_bw()
#' max.doublet.rate = 0.25
#' p + geom_vline(xintercept = max.doublet.rate,
#' linetype="dashed", color = "black", size=1)
#' @export
scrublet_R <- function (seurat_obj, python_home = system("which python", intern = TRUE), 
                        return_results_only = FALSE, min_counts=2, 
                        min_cells=3, expected_doublet_rate=0.06,
                        min_gene_variability_pctl=85, 
                        n_prin_comps=50, sim_doublet_ratio=2, n_neighbors=NULL) 
{
  print(reticulate::py_config())
  if(!reticulate::py_module_available("scrublet")) {
    message("Python package scrublet is not be installed; - try running 'py_config()'")
    message("install scrublet by py_install('scrublet')...")
    py_install('scrublet')
  }
  source_py_script <- system.file("scrublet.py", package = "scPioneer")
  if (source_py_script == '') {
    source_py_script <- paste(system.file(package = "m3addon"), 
                                    "scrublet.py", sep = "/")
  }
  reticulate::source_python(source_py_script)
  #mat <- Biobase::exprs(cds)
  mat <- GetAssayData(seurat_obj, slot = 'counts')
  print(class(mat))
  X <- bigdataTOmat(mat, min_num = 20000, transpose = T, as.type = "TsparseMatrix")
  #X <- as(Matrix::t(mat), "TsparseMatrix")
  i <- as.integer(X@i)
  j <- as.integer(X@j)
  val <- X@x
  dim <- as.integer(X@Dim)
  if(is.null(n_neighbors)){
    n_neighbors<-round(0.5*sqrt(nrow(X)))
  }
  scrublet_py_args<-c(list(i=i, j=j, val=val, dim=dim,
                           expected_doublet_rate=expected_doublet_rate, min_counts=min_counts, 
                           min_cells=min_cells, min_gene_variability_pctl=min_gene_variability_pctl, n_prin_comps=n_prin_comps, 
                           sim_doublet_ratio=sim_doublet_ratio, n_neighbors=n_neighbors))
  scrublet_res <- do.call(scrublet_py, scrublet_py_args)
  names(scrublet_res)<-c("doublet_scores", "predicted_doublets")
  if (return_results_only) {
    return(scrublet_res)
  }
  else {
    seurat_obj$doublet_scores<-scrublet_res$doublet_scores
    seurat_obj$predicted_doublets<-scrublet_res$predicted_doublets
    return(seurat_obj)
  }
}