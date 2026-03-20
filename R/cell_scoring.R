#' Calculate cell type scores for tissue samples
#'
#' Computes mean expression scores for five cell types (luminal epithelial,
#' basal epithelial, stromal, immune, endothelial) using canonical marker
#' genes. Scores are the mean normalised expression of available marker genes
#' per cell type.
#'
#' Note: marker genes are defined for prostate tissue. Users working with
#' other tissue types should verify that the marker genes are appropriate
#' for their context.
#'
#' @param data_norm A data frame with samples as rows. The first column must
#'   be a sample identifier (e.g. seqID); remaining columns are Ensembl gene
#'   IDs containing normalised expression values.
#' @param ensembl_to_symbol A data frame with columns \code{gene_symbol} and
#'   \code{original_ensembl} mapping gene symbols to the Ensembl IDs used as
#'   column names in \code{data_norm}.
#'
#' @return A data frame with one row per sample and columns for each cell type
#'   score: \code{luminal_epithelial}, \code{basal_epithelial}, \code{stromal},
#'   \code{immune}, and \code{endothelial}.
#' @export
#'
#' @examples
#' \dontrun{
#' scores <- calculate_cell_scores(data_norm, ensembl_to_symbol)
#' }
calculate_cell_scores <- function(data_norm, ensembl_to_symbol) {

  # Marker gene definitions
  luminal_markers     <- c("KLK3", "AR", "NKX3-1", "FOLH1")
  basal_markers       <- c("KRT5", "KRT14", "TP63")
  stromal_markers     <- c("ACTA2", "COL1A1", "VIM", "TAGLN")
  immune_markers      <- c("CD68", "CD3E", "TNF", "CXCL8", "IL6", "CCL2")
  endothelial_markers <- c("PECAM1", "VEGFA", "FLT1")

  # Helper: mean expression across available marker genes
  safe_mean <- function(gene_names, data_cols, ensembl_to_symbol) {
    available_genes <- gene_names[gene_names %in% ensembl_to_symbol$gene_symbol]
    if (length(available_genes) == 0) return(rep(NA, nrow(data_norm)))

    ensembl_ids <- ensembl_to_symbol$original_ensembl[
      ensembl_to_symbol$gene_symbol %in% available_genes]
    matching_cols <- ensembl_ids[ensembl_ids %in% colnames(data_cols)]

    if (length(matching_cols) == 0) return(rep(NA, nrow(data_norm)))
    if (length(matching_cols) == 1) return(data_cols[, matching_cols])
    rowMeans(data_cols[, matching_cols], na.rm = TRUE)
  }

  expr_data <- data_norm[, -1, drop = FALSE]

  cell_type_scores <- data.frame(
    seqID              = data_norm[, 1],
    luminal_epithelial = safe_mean(luminal_markers, expr_data, ensembl_to_symbol),
    basal_epithelial   = safe_mean(basal_markers, expr_data, ensembl_to_symbol),
    stromal            = safe_mean(stromal_markers, expr_data, ensembl_to_symbol),
    immune             = safe_mean(immune_markers, expr_data, ensembl_to_symbol),
    endothelial        = safe_mean(endothelial_markers, expr_data, ensembl_to_symbol),
    stringsAsFactors   = FALSE
  )
  rownames(cell_type_scores) <- rownames(data_norm)

  # Gene availability summary
  all_markers <- list(
    Luminal     = luminal_markers,
    Basal       = basal_markers,
    Stromal     = stromal_markers,
    Immune      = immune_markers,
    Endothelial = endothelial_markers
  )
  cat("\n--- Gene availability summary ---\n")
  for (ct in names(all_markers)) {
    n_found <- sum(all_markers[[ct]] %in% ensembl_to_symbol$gene_symbol)
    n_total <- length(all_markers[[ct]])
    cat(sprintf("%s: %d/%d marker genes found\n", ct, n_found, n_total))
  }

  return(cell_type_scores)
}
