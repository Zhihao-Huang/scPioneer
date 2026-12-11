#' Retrieve gene symbol and Ensembl ID mapping.
#'
#' Uses biomaRt to fetch gene annotation (Ensembl gene ID, symbol, chromosome,
#' start/end positions) for human or mouse. Supports local cached files as an
#' alternative to online queries.
#'
#' @param version Integer. Ensembl version (e.g., 98, 104).
#' @param species Character. Species: \code{"Human"} or \code{"Mouse"}.
#' @param using.local.file Logical. If TRUE, read annotation from a local file
#'   instead of querying biomaRt online.
#' @param file.dir Character. Directory where the local annotation file is stored.
#' @param using.local.data Logical. If TRUE, use pre-loaded annotation data
#'   from the package environment instead of querying biomaRt.
#' @param remove.duplicated Logical. If TRUE, remove rows with empty symbols
#'   and duplicated Ensembl IDs or symbols. Default is TRUE.
#' @param only.one.to.one Logical. If TRUE, keep only rows where both the
#'   gene symbol and Ensembl ID are unique (one-to-one mapping). Default is FALSE.
#' @return A data.frame with columns: ensembl_gene_id, symbol, chromosome_name,
#'   start_position, end_position.
#' @examples
#' df <- Get_symbol_ensembl_ID(version = 98)
#' df <- Get_orthologs_mouse_human(version = 98, using.local.data = T)
#' @export
Get_symbol_ensembl_ID <- function (version = 98, species = "Human", 
                                   using.local.file = F, file.dir = NULL, 
                                   using.local.data = F,
                                   remove.duplicated = T, only.one.to.one = F) 
{
  if (using.local.file) {
    gene_anno <- read.table(file = paste0(file.dir, "symbol_ensembl_ID_version_", 
                                          version, ".txt"), sep = "\t")
  }else if (using.local.data) {
    gene_anno <- symbol_ensembl_list[[species]][[paste0('v',version)]]
  }else {
    if (species == "Human") {
      ensembl <- tryCatch(biomaRt::useEnsembl(biomart = "ensembl", 
                                              dataset = "hsapiens_gene_ensembl", version = version), 
                          error = function(cond) {
                            message("Could not connect to the ensembl URL, recommend to use local file by setting using.local.file = T.")
                            message("Here's the original error message:")
                            stop(cond)
                          })
    }
    else if (species == "Mouse") {
      ensembl <- tryCatch(biomaRt::useEnsembl(biomart = "ensembl", 
                                              dataset = "mmusculus_gene_ensembl", version = version), 
                          error = function(cond) {
                            message("Could not connect to the ensembl URL, recommend to use local file by setting using.local.file = T.")
                            message("Here's the original error message:")
                            stop(cond)
                          })
    }
    else {
      stop("Only human or mouse is allowed.")
    }
    gene_anno <- biomaRt::getBM(attributes = c("ensembl_gene_id", 
                                               "hgnc_symbol", "chromosome_name", "start_position", 
                                               "end_position"), filters = "chromosome_name", values = c(as.character(1:22), 
                                                                                                        "X", "Y"), mart = ensembl)
    colnames(gene_anno) <- c("ensembl_gene_id", "symbol", 
                             "chromosome_name", "start_position", "end_position")
  }
  if (remove.duplicated) {
    pos_empty <- gene_anno$symbol != ""
    gene_anno_filter <- gene_anno[pos_empty, ]
    pos_redup <- !duplicated(gene_anno_filter$ensembl_gene_id) & 
      !duplicated(gene_anno_filter$symbol)
    gene_anno_filter <- gene_anno_filter[pos_redup, ]
  }
  else if (only.one.to.one) {
    duplicated_symbol <- unique(gene_anno$symbol[duplicated(gene_anno$symbol)])
    duplicated_ensembl <- unique(gene_anno$ensembl_gene_id[duplicated(gene_anno$ensembl_gene_id)])
    gene_anno_filter <- gene_anno[!gene_anno$symbol %in% 
                                    duplicated_symbol & !gene_anno$ensembl_gene_id %in% 
                                    duplicated_ensembl, ]
  }
  else {
    gene_anno_filter <- gene_anno
  }
  return(gene_anno_filter)
}
