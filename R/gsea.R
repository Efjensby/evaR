#' Prepare ranked gene list for GSEA
#'
#' Filters a DESeq2 results data frame to one entry per gene symbol (retaining
#' the entry with the highest absolute log2 fold-change) and returns a named
#' numeric vector of log2 fold-changes suitable for input to \code{fgsea()}.
#'
#' @param deg_data A data frame of DESeq2 results with at least columns for
#'   gene symbol and log2 fold-change.
#' @param gene_symbol_col Character. Name of the gene symbol column.
#'   Default \code{"gene_symbol"}.
#' @param lfc_col Character. Name of the log2 fold-change column.
#'   Default \code{"log2FoldChange"}.
#'
#' @return A named numeric vector of log2 fold-changes, sorted by absolute
#'   value descending.
#' @export
#'
#' @examples
#' \dontrun{
#' ranks <- prepare_gsea_ranks(deg_results)
#' }
prepare_gsea_ranks <- function(deg_data,
                               gene_symbol_col = "gene_symbol",
                               lfc_col = "log2FoldChange") {

  ranks <- deg_data %>%
    dplyr::group_by(.data[[gene_symbol_col]]) %>%
    dplyr::filter(abs(.data[[lfc_col]]) == max(abs(.data[[lfc_col]]))) %>%
    dplyr::ungroup() %>%
    dplyr::select(dplyr::all_of(c(gene_symbol_col, lfc_col))) %>%
    dplyr::distinct(.data[[gene_symbol_col]], .keep_all = TRUE) %>%
    tibble::deframe()

  return(ranks)
}


#' Run fgsea and tidy results
#'
#' Runs \code{fgsea::fgsea()} with 100,000 permutations and returns a tidy
#' tibble with a Regulation column indicating direction of enrichment.
#'
#' Note: a fixed random seed (set.seed(1)) is set immediately before the
#' fgsea call to ensure reproducibility across runs.
#'
#' @param pathways Named list of gene sets (e.g. from MSigDB Hallmark
#'   collection).
#' @param ranks Named numeric vector of gene-level statistics (e.g. output of
#'   \code{prepare_gsea_ranks()}).
#'
#' @return A tibble of fgsea results with columns from \code{fgsea()} plus
#'   \code{Regulation} (character: "Upregulated" or "Downregulated").
#' @export
#'
#' @examples
#' \dontrun{
#' gsea_results <- run_gsea(pathways = hallmark_gene_sets, ranks = ranks)
#' }
run_gsea <- function(pathways, ranks) {

  set.seed(1)

  fgsea_result <- fgsea::fgsea(pathways = pathways,
                               stats = ranks,
                               nPermSimple = 100000)

  fgsea_tidy <- fgsea_result %>%
    tibble::as_tibble() %>%
    dplyr::arrange(dplyr::desc(NES)) %>%
    dplyr::mutate(Regulation = ifelse(NES > 0, "Upregulated",
                                      ifelse(NES < 0, "Downregulated", NA)))

  return(fgsea_tidy)
}


#' Dot plot of GSEA results
#'
#' Plots significant GSEA pathways as a dot plot with normalised enrichment
#' score (NES) on the x-axis, coloured by NES and sized by -log10(padj).
#' Panels are split by direction of regulation. HALLMARK_ prefixes are
#' stripped from pathway names automatically.
#'
#' @param gsea_result A tibble of fgsea results, e.g. from \code{run_gsea()}.
#' @param title Character. Plot title.
#' @param colors Character vector of two or more colours for the NES colour
#'   gradient (passed to \code{scale_color_gradientn()}).
#' @param nes_threshold Numeric. Minimum absolute NES to display. Default 0
#'   (no threshold beyond significance filter).
#' @param padj_cutoff Numeric. Adjusted p-value threshold. Default 0.05.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' plot_gsea(gsea_results, title = "Hallmark Pathways",
#'           colors = c("royalblue", "white", "firebrick3"))
#' }
plot_gsea <- function(gsea_result,
                      title,
                      colors,
                      nes_threshold = 0,
                      padj_cutoff = 0.05) {

  plot_data <- gsea_result %>%
    dplyr::filter(abs(NES) > nes_threshold, padj <= padj_cutoff)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(reorder(pathway, NES), NES)) +
    ggplot2::geom_point(ggplot2::aes(color = NES, size = -log10(padj))) +
    ggplot2::scale_size_continuous(range = c(2, 5)) +
    ggplot2::scale_x_discrete(labels = function(labels) gsub("^HALLMARK_", "", labels)) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Normalized Enrichment Score", title = title) +
    ggplot2::scale_color_gradientn(colors = colors) +
    ggplot2::facet_wrap(~ Regulation, scales = "free_x") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12),
      strip.text = ggplot2::element_text(size = 14, face = "bold"))

  return(p)
}
