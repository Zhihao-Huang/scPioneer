#' Calculate cell entropy based on cell group labels
#'
#' Compute the entropy of the k-nearest-neighbor composition for each cell
#' as a measure of batch mixing or group intermixing. Cells with high entropy
#' have neighbors from diverse groups, indicating good mixing. Adapted from
#' Liziyi's onco-fetal_utils.R.
#'
#' @param input.data A matrix with each cell in a row. Columns could be
#'   tSNE coordinates, expression values, or any feature space.
#' @param group.id A vector (or named list of vectors) with group labels for
#'   each cell (same length as nrow(input.data)). When a list is provided,
#'   entropy is computed for each grouping.
#' @param k.used Number of nearest neighbors used to build the kNN graph.
#'   Default is 30.
#' @param dimension.used Method for dimensionality reduction before building
#'   the kNN graph. One of 'raw' (no reduction), 'tSNE', or 'PCA'.
#'   Default is 'raw'.
#' @param n.cores Number of cores for parallel computation via
#'   \code{\link[parallel]{mclapply}}. Default is 1.
#'
#' @author Liziyi
#'
#' @return A named list of numeric vectors. Each vector contains per-cell
#'   entropy values for the corresponding \code{group.id} entry. Entropy is
#'   computed as \code{entropy(table(x))} over the k-nearest-neighbor group
#'   labels of each cell.
#'
#' @importFrom dbscan kNN
#' @importFrom entropy entropy
#' @importFrom parallel mclapply
#' @importFrom Rtsne Rtsne
#' @importFrom stats prcomp
#'
#' @export

BatchEntropy <- function(input.data, group.id, 
                         k.used = 30, 
                         dimension.used = "raw",
                         n.cores = 1) {
  library(dbscan)
  library(entropy)
  library(parallel)
  if (dimension.used == "raw") {
    knn_graph <- kNN(x = input.data, k = k.used, sort = FALSE, search = "dist")
  }
  if (dimension.used == "tSNE") {
    cat(paste("Reduce the dimension using", dimension.used, "at", Sys.time(), "\n"))
    tSNE.coor <- Rtsne::Rtsne(input.data)
    cat(paste("Buld a k-NN graph at", Sys.time(), "\n"))
    knn_graph <- kNN(x = tSNE.coor$Y, k = k.used, sort = FALSE, search = "dist")
  }
  if (dimension.used == "PCA") {
    cat(paste("Reduce the dimension using", dimension.used, "at", Sys.time(), "\n"))
    PCA.coor <- prcomp(input.data, center = FALSE)
    PCA.cumsd <- cumsum(PCA.coor$sdev) / sum(PCA.coor$sdev)
    nPCs.used <- which(PCA.cumsd > 0.9)[1]
    cat(paste("Buld a k-NN graph at", Sys.time(), "\n"))
    knn_graph <-
      kNN(x = PCA.coor$x[, 1:nPCs.used], k = k.used, sort = FALSE, search = "dist")
  }
  if (!is.list(group.id)) {
    group.id <- list(default = group.id)
  }
  cell_entropy <- mclapply(names(group.id), function(i) {
    knn_group <- matrix(group.id[[i]][knn_graph$id],
                        nrow = nrow(input.data),
                        byrow = FALSE)
    row.names(knn_group) <- row.names(input.data)
    colnames(knn_group) <- 1:k.used
    cat(paste("Calculate the cell entropy of", i, "at", Sys.time(), "\n"))
    apply(knn_group, 1, function(x) {entropy(table(x))})
  }, mc.cores = n.cores)
  names(cell_entropy) <- names(group.id)
  return(cell_entropy)
}
