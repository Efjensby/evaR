#' Extract up- and down-regulated gene lists from DESeq2 results
#'
#' Filters a DESeq2 results data frame by a p-value threshold and fold-change
#' direction, returning separate character vectors of upregulated and
#' downregulated gene symbols for use in ORA.
#'
#' @param deg_data A data frame of DESeq2 results.
#' @param p_cutoff Numeric. P-value threshold for significance.
#' @param p_col Character. Name of the p-value column to filter on.
#'   Default \code{"padj"}.
#' @param gene_symbol_col Character. Name of the gene symbol column.
#'   Default \code{"gene_symbol"}.
#'
#' @return A named list with elements \code{up} and \code{down}, each a
#'   character vector of unique gene symbols.
#' @export
#'
#' @examples
#' \dontrun{
#' gene_lists <- extract_deg_genes(deg_results, p_cutoff = 0.05)
#' }
extract_deg_genes <- function(deg_data,
                              p_cutoff,
                              p_col = "padj",
                              gene_symbol_col = "gene_symbol") {

  up_genes <- deg_data %>%
    dplyr::filter(.data[[p_col]] < p_cutoff,
                  log2FoldChange > 0,
                  !is.na(.data[[gene_symbol_col]]),
                  .data[[gene_symbol_col]] != "") %>%
    dplyr::pull(.data[[gene_symbol_col]]) %>%
    unique()

  down_genes <- deg_data %>%
    dplyr::filter(.data[[p_col]] < p_cutoff,
                  log2FoldChange < 0,
                  !is.na(.data[[gene_symbol_col]]),
                  .data[[gene_symbol_col]] != "") %>%
    dplyr::pull(.data[[gene_symbol_col]]) %>%
    unique()

  return(list(up = up_genes, down = down_genes))
}


#' Dot plot of ORA results
#'
#' Plots significant ORA terms as a dot plot with gene ratio on the x-axis,
#' gene count mapped to colour, and -log10(p-value) mapped to point size.
#' HALLMARK_ prefixes are stripped from term names automatically.
#'
#' @param ora_result A clusterProfiler enrichResult object.
#' @param title Character. Plot title.
#' @param colors Character vector of colours for the gene count colour gradient.
#' @param p_col Character. Name of the p-value column used for filtering and
#'   point sizing. Default \code{"p.adjust"}.
#' @param p_cutoff Numeric. Significance threshold. Default 0.05.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' plot_ora(ora_result, title = "ORA Results",
#'          colors = c("royalblue", "firebrick3"))
#' }
plot_ora <- function(ora_result,
                     title,
                     colors,
                     p_col = "p.adjust",
                     p_cutoff = 0.05) {

  plot_data <- ora_result@result %>%
    dplyr::mutate(
      GeneRatio_numeric = sapply(strsplit(GeneRatio, "/"), function(x) {
        as.numeric(x[1]) / as.numeric(x[2])
      }),
      log_p = -log10(.data[[p_col]]),
      Description = gsub("^HALLMARK_", "", Description)
    ) %>%
    dplyr::filter(.data[[p_col]] < p_cutoff)

  p_label <- ifelse(p_col == "p.adjust",
                    expression(-log[10](padj)),
                    expression(-log[10](pvalue)))

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = GeneRatio_numeric,
                                               y = reorder(Description, GeneRatio_numeric))) +
    ggplot2::geom_point(ggplot2::aes(size = log_p, colour = Count)) +
    ggplot2::scale_size_continuous(range = c(3, 6)) +
    ggplot2::scale_colour_gradientn(colours = colors, name = "Gene Count") +
    ggplot2::labs(x = "Gene Ratio", y = NULL, title = title, size = p_label) +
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
