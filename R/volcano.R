#' Volcano plot for DESeq2 results
#'
#' Wraps \code{EnhancedVolcano::EnhancedVolcano()} with a fixed colour scheme
#' distinguishing upregulated, downregulated, and non-significant genes.
#'
#' @param res A DESeq2 results data frame with columns \code{log2FoldChange},
#'   \code{padj}, and \code{gene_symbol}.
#' @param title Character. Plot title.
#' @param padj_cutoff Numeric. Adjusted p-value threshold for significance.
#' @param fc_cutoff Numeric. Absolute log2 fold-change threshold.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' deseq_volcano(res, title = "Group A vs Group B",
#'               padj_cutoff = 0.05, fc_cutoff = 1)
#' }
deseq_volcano <- function(res,
                          title,
                          padj_cutoff,
                          fc_cutoff) {

  keyvals <- ifelse(
    is.na(res$padj) | res$padj >= padj_cutoff, "grey30",
    ifelse(res$log2FoldChange > fc_cutoff, "firebrick3",
           ifelse(res$log2FoldChange < -fc_cutoff, "royalblue", "grey")))

  names(keyvals)[keyvals == 'firebrick3'] <- 'Upregulated'
  names(keyvals)[keyvals == 'royalblue'] <- 'Downregulated'
  names(keyvals)[keyvals == 'grey30'] <- 'Not Significant'
  names(keyvals)[keyvals == 'grey'] <- 'Padj < 0.05, |log2FC| < 2'

  p <- EnhancedVolcano::EnhancedVolcano(res,
                                        x = "log2FoldChange",
                                        y = "padj",
                                        lab = res$gene_symbol,
                                        title = title,
                                        subtitle = bquote(italic("Differential Expression")),
                                        caption = paste0("total = ",
                                                         sum(res$padj <= padj_cutoff, na.rm = TRUE),
                                                         " significant genes"),
                                        xlab = bquote(Log[2] ~ "Fold Change"),
                                        ylab = bquote(-Log[10] ~ "(padj)"),
                                        labSize = 4,
                                        pointSize = 1.5,
                                        axisLabSize = 14,
                                        titleLabSize = 16,
                                        subtitleLabSize = 12,
                                        captionLabSize = 12,
                                        drawConnectors = TRUE,
                                        max.overlaps = 20,
                                        boxedLabels = TRUE,
                                        legendPosition = "right",
                                        legendLabSize = 12,
                                        legendIconSize = 5,
                                        pCutoff = padj_cutoff,
                                        FCcutoff = fc_cutoff,
                                        colCustom = keyvals) +
    ggplot2::theme(
      legend.margin = ggplot2::margin(l = -20, unit = "pt"),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      legend.text = ggplot2::element_text(size = 12))

  return(p)
}
