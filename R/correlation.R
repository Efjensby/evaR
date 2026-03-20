#' Scatter plot with correlation statistics
#'
#' Produces a scatter plot with a linear smoother and Spearman (or other)
#' correlation coefficient and p-value annotated per group.
#'
#' @param data A data frame.
#' @param x_var Character. Column name for the x-axis variable.
#' @param y_var Character. Column name for the y-axis variable.
#' @param group Character. Column name for the grouping variable (colour).
#' @param colors Named character vector of colour values per group level.
#'   Pass NULL to use ggplot2 defaults.
#' @param title Character. Plot title. Default NULL produces no title.
#' @param method Character. Correlation method passed to
#'   \code{ggpubr::stat_cor()}. Default \code{"spearman"}.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' correlation_scatter(mydata, x_var = "age", y_var = "score",
#'                     group = "group", colors = c(A = "red", B = "blue"))
#' }
correlation_scatter <- function(data, x_var, y_var,
                                group,
                                colors,
                                title = NULL,
                                method = "spearman") {

  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]],
                                          color = .data[[group]])) +
    ggplot2::geom_point(size = 3, alpha = 0.7) +
    ggplot2::geom_smooth(method = "lm", se = TRUE) +
    ggpubr::stat_cor(ggplot2::aes(label = paste(ggplot2::after_stat(r.label),
                                                ggplot2::after_stat(p.label),
                                                sep = "~`,`~")),
                     method = method, show.legend = FALSE,
                     label.y = Inf, vjust = c(1.5, 3), digits = 2, size = 5) +
    ggplot2::labs(title = title, x = x_var, y = y_var) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12))

  if (!is.null(colors)) {
    p <- p + ggplot2::scale_color_manual(values = colors)
  }

  return(p)
}
