#' Sankey (alluvial) diagram for sample flow
#'
#' Produces a three-axis alluvial diagram showing how samples are distributed
#' across three categorical variables. Useful for visualising sample
#' classification or grouping flow.
#'
#' @param df A data frame where each row is a sample.
#' @param flow_vars Character vector of exactly three column names in \code{df}
#'   defining the three axes of the diagram (left to right).
#' @param color_by Integer or character. Either the index (1--3) or name of the
#'   variable in \code{flow_vars} to use for colouring flows. Default 1.
#' @param flow_colors Named character vector of colours for flow fills. If NULL,
#'   viridis discrete scale is used.
#' @param stratum_colors Named list with one entry per variable in
#'   \code{flow_vars}, each a named character vector of colours for strata.
#' @param title Character. Plot title.
#' @param subtitle Character. Plot subtitle. Auto-generated from \code{flow_vars}
#'   and sample count if NULL.
#' @param axis_labels Character vector of length 3. Display labels for the three
#'   axes.
#' @param bar_labels Named list with one entry per variable in \code{flow_vars},
#'   each a named character vector mapping stratum values to display labels.
#' @param width Numeric. Width of strata and flows. Default \code{1/12}.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' plot_sankey(df, flow_vars = c("cohort", "grade", "treatment"),
#'             title = "Sample Flow")
#' }
plot_sankey <- function(df,
                        flow_vars,
                        color_by = 1,
                        flow_colors = NULL,
                        stratum_colors = NULL,
                        title = "Sample Flow Diagram",
                        subtitle = NULL,
                        axis_labels = NULL,
                        bar_labels = NULL,
                        width = 1/12) {

  color_var <- if (is.numeric(color_by)) flow_vars[color_by] else color_by

  if (is.null(subtitle)) {
    display_names <- if (!is.null(axis_labels)) axis_labels else flow_vars
    subtitle <- paste0("Flow: ", display_names[1], " > ", display_names[2],
                       " > ", display_names[3], " (n = ", nrow(df), ")")
  }

  x_labels_named <- if (!is.null(axis_labels)) {
    setNames(axis_labels, flow_vars)
  } else {
    setNames(flow_vars, flow_vars)
  }

  if (!is.null(stratum_colors)) {
    all_stratum_colors <- c(stratum_colors[[flow_vars[1]]],
                            stratum_colors[[flow_vars[2]]],
                            stratum_colors[[flow_vars[3]]])
  }

  if (!is.null(bar_labels)) {
    all_bar_labels <- c(bar_labels[[flow_vars[1]]],
                        bar_labels[[flow_vars[2]]],
                        bar_labels[[flow_vars[3]]])
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(axis1 = !!rlang::sym(flow_vars[1]),
                                        axis2 = !!rlang::sym(flow_vars[2]),
                                        axis3 = !!rlang::sym(flow_vars[3]))) +
    ggalluvial::geom_alluvium(ggplot2::aes(fill = !!rlang::sym(color_var)),
                              width = width, alpha = 0.7)

  if (!is.null(flow_colors)) {
    p <- p + ggplot2::scale_fill_manual(values = flow_colors, guide = "none")
  } else {
    p <- p + ggplot2::scale_fill_viridis_d(guide = "none")
  }

  if (!is.null(stratum_colors)) {
    p <- p +
      ggalluvial::geom_stratum(ggplot2::aes(
        color = ggplot2::after_stat(stratum),
        fill = ggplot2::after_scale(color)),
        width = width, linewidth = 0.5) +
      ggplot2::scale_color_manual(values = all_stratum_colors, guide = "none")
  } else {
    p <- p + ggalluvial::geom_stratum(width = width, color = "white",
                                      fill = "lightgray")
  }

  if (!is.null(bar_labels)) {
    p <- p + ggplot2::geom_label(stat = ggalluvial::StatStratum,
                                 ggplot2::aes(label = paste0(
                                   ifelse(as.character(ggplot2::after_stat(stratum)) %in% names(all_bar_labels),
                                          all_bar_labels[as.character(ggplot2::after_stat(stratum))],
                                          as.character(ggplot2::after_stat(stratum))),
                                   "\n(n = ", ggplot2::after_stat(count), ")")),
                                 size = 4)
  } else {
    p <- p + ggplot2::geom_label(stat = ggalluvial::StatStratum,
                                 ggplot2::aes(label = paste0(
                                   ggplot2::after_stat(stratum),
                                   "\n(n = ", ggplot2::after_stat(count), ")")),
                                 size = 4)
  }

  p +
    ggplot2::scale_x_discrete(limits = flow_vars, labels = x_labels_named,
                              expand = c(0.05, 0.05)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 16, face = "bold"),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "none",
      plot.title = ggplot2::element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 14)
    ) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = NULL, y = "Number of Samples")
}
