#' Check whether there is special symbol in names of cell barcode or annotation to avoid error.
#'
#' @param celltype A character vector of cell barcodes or annotation names.
#' @param pattern Regex pattern to search for. Default NULL.
#' @param replacement Replacement string for matched pattern. Default NULL.
#' @param fixed Logical. If TRUE, pattern is a string to be matched as-is. Default FALSE.
#' @return Character vector with special symbols replaced.
#' @export
check_replace_name <- function(celltype, pattern = NULL, replacement = NULL, fixed = F) {
  # user pattern
  if (!is.null(pattern) & !is.null(replacement)) {
    if (any(grepl(pattern = pattern, x = celltype, fixed = fixed))) {
      warning(paste0("Feature names cannot have characters (",pattern,"), replacing with ampersand (",replacement,")"),
              call. = FALSE, immediate. = TRUE)
      celltype <- gsub(pattern = pattern, replacement = replacement,
                       x = celltype, fixed = fixed)
      
    }
  }
  return(celltype)
}

#' Filter genes by min.pct and logfc.threshold
#'
#' Applies Seurat's FoldChange to compute percentage expression and log2 fold change
#' for genes between two groups, then filters by minimum detection rate and logFC threshold.
#'
#' @param object A Seurat object.
#' @param group.by Grouping variable in meta.data. Default NULL (uses Idents).
#' @param ident.1 First identity class for comparison.
#' @param ident.2 Second identity class. Default NULL (all other cells).
#' @param min.pct Minimum detection percentage in either group. Default 0.01.
#' @param logfc.threshold Minimum absolute log2 fold change. Default 0.
#' @param assay Assay to use. Default 'RNA'.
#' @param slot Slot to use. Default 'counts'.
#' @param return.fcresult Logical. If TRUE, return fold change results instead of filtered object. Default FALSE.
#' @return If return.fcresult is TRUE, a data.frame with fold change results; otherwise, the filtered Seurat object.
#' @references Seurat::FoldChange
#' @export
filter_gene <- function(object, group.by = NULL, ident.1, ident.2 = NULL, 
                        min.pct = 0.01, logfc.threshold = 0,
                        assay = 'RNA', slot = 'counts', return.fcresult = F) {
  # filtering genes
  fcresult <- Seurat::FoldChange(object, ident.1, 
                                 group.by = group.by, assay = assay, slot = slot)
  # feature selection (based on percentages)
  alpha.min <- pmax(fcresult$pct.1, fcresult$pct.2)
  names(x = alpha.min) <- rownames(x = fcresult)
  features <- names(x = which(x = alpha.min >= min.pct))
  fcresult <- fcresult[features,]
  fcresult <- fcresult[abs(fcresult$avg_log2FC) >= logfc.threshold, ]
  message(paste0('Number of genes remained: ', nrow(fcresult)))
  if (return.fcresult) {
    return(fcresult)
  }else{
    object <- object[rownames(fcresult),]
    return(object)
  }
}