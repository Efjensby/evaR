#' Raincloud plot with statistical comparisons
#'
#' Produces a combined half-violin, jitter, and boxplot (raincloud) for
#' comparing expression or continuous variables across groups. Statistical
#' comparisons are drawn using ggpubr::stat_compare_means().
#'
#' @param data A data frame in long format.
#' @param x_var Character. Column name for the grouping variable (x-axis).
#' @param y_var Character. Column name for the continuous variable (y-axis).
#' @param colors Named character vector of fill/colour values, one per group level.
#' @param custom_x_labels Character vector of x-axis tick labels, in the same
#'   order as the factor levels of \code{x_var}.
#' @param legend_labels Character vector of legend labels, in the same order as
#'   \code{custom_x_labels}.
#' @param legend_title Character. Title for the colour/fill legend.
#' @param title Character. Plot title.
#' @param x_label Character. x-axis label. Defaults to \code{x_var} if NULL.
#' @param y_label Character. y-axis label. Defaults to \code{y_var} if NULL.
#' @param sample_id Character. Column name of a sample identifier. When
#'   provided, sample sizes are counted as unique IDs per group (useful for
#'   long-format data where rows are not one-per-sample).
#' @param comparisons List of length-2 character vectors passed to
#'   \code{stat_compare_means()} specifying which groups to compare.
#' @param method Character. Statistical test passed to \code{stat_compare_means()}.
#'   Default is \code{"wilcox.test"}.
#' @param shape Character. Optional column name to map to point shape aesthetic.
#' @param facet_by Character. Optional column name to facet the plot by.
#' @param facet_order Character vector. Factor level order for the facet variable.
#' @param facet_labels Named character vector. Custom labels for facet panels,
#'   passed to \code{ggplot2::as_labeller()}.
#' @param show_sample_size Logical. If TRUE (default), appends "n = X" to each
#'   x-axis tick label.
#' @param return_stats Logical. If TRUE, returns a list with elements \code{plot}
#'   and \code{stats} (output of \code{ggpubr::compare_means()}). Default FALSE.
#'
#' @return A ggplot object, or a named list with elements \code{plot} and
#'   \code{stats} if \code{return_stats = TRUE}.
#' @export
#'
#' @examples
#' \dontrun{
#' raincloud_plot(data = mydata, x_var = "group", y_var = "expression",
#'                colors = c(A = "red", B = "blue"),
#'                custom_x_labels = c("Group A", "Group B"),
#'                legend_labels = c("Group A", "Group B"),
#'                legend_title = "Group", title = "Expression by Group")
#' }
raincloud_plot <- function(data,
                           x_var,
                           y_var,
                           colors,
                           custom_x_labels,
                           legend_labels,
                           legend_title,
                           title,
                           x_label = NULL,
                           y_label = NULL,
                           sample_id = NULL,
                           comparisons = NULL,
                           method = "wilcox.test",
                           shape = NULL,
                           facet_by = NULL,
                           facet_order = NULL,
                           facet_labels = NULL,
                           show_sample_size = TRUE,
                           return_stats = FALSE) {

  # Filter missing values
  data_filtered <- data %>%
    dplyr::filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))

  # Set facet order
  if (!is.null(facet_by) && !is.null(facet_order)) {
    data_filtered[[facet_by]] <- factor(data_filtered[[facet_by]], levels = facet_order)
  }

  # Set factor levels for x variable
  group_levels <- levels(factor(data_filtered[[x_var]]))
  data_filtered[[x_var]] <- factor(data_filtered[[x_var]], levels = group_levels)

  # Build x-axis labels with optional sample sizes
  if (show_sample_size) {
    if (!is.null(sample_id)) {
      group_labels <- sapply(seq_along(group_levels), function(i) {
        n <- length(unique(data_filtered[data_filtered[[x_var]] == group_levels[i], ][[sample_id]]))
        paste0(custom_x_labels[i], "\nn = ", n)
      })
    } else {
      group_labels <- sapply(seq_along(group_levels), function(i) {
        n <- sum(data_filtered[[x_var]] == group_levels[i], na.rm = TRUE)
        paste0(custom_x_labels[i], "\nn = ", n)
      })
    }
  } else {
    group_labels <- custom_x_labels
  }
  names(group_labels) <- group_levels

  # Base plot
  p <- ggplot2::ggplot(data_filtered,
                       ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]],
                                    fill = .data[[x_var]])) +
    ggdist::stat_slab(adjust = 2, alpha = 0.8, side = "right",
                      scale = 0.5, normalize = "groups",
                      position = ggplot2::position_nudge(x = 0.2))

  # Jitter layer
  if (!is.null(shape)) {
    p <- p + ggplot2::geom_point(
      position = ggplot2::position_jitter(width = .15), size = 1,
      ggplot2::aes(color = .data[[x_var]], shape = .data[[shape]]))
  } else {
    p <- p + ggplot2::geom_point(
      position = ggplot2::position_jitter(width = .15), size = 1,
      ggplot2::aes(color = .data[[x_var]]))
  }

  # Boxplot and statistics
  p <- p +
    ggplot2::geom_boxplot(alpha = 0.8, width = 0.3, median.linewidth = 1.5,
                          outlier.shape = NA) +
    ggpubr::stat_compare_means(method = method, comparisons = comparisons,
                               label = "p.format", size = 5, vjust = -0.5)

  # Faceting
  if (!is.null(facet_by)) {
    if (!is.null(facet_labels)) {
      p <- p + ggplot2::facet_wrap(as.formula(paste("~", facet_by)),
                                   scales = "free_y",
                                   labeller = ggplot2::as_labeller(facet_labels))
    } else {
      p <- p + ggplot2::facet_wrap(as.formula(paste("~", facet_by)),
                                   scales = "free_y")
    }
  }

  # Scales, labels, theme
  legend_labels_named <- setNames(legend_labels, group_levels)

  p <- p +
    ggplot2::scale_x_discrete(labels = group_labels) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::scale_fill_manual(values = colors, labels = legend_labels_named,
                               name = legend_title) +
    ggplot2::scale_color_manual(values = colors, labels = legend_labels_named,
                                name = legend_title) +
    ggplot2::labs(title = title,
                  x = ifelse(!is.null(x_label), x_label, x_var),
                  y = ifelse(!is.null(y_label), y_label, y_var)) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      axis.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12),
      strip.text = ggplot2::element_text(size = 14, face = "bold"))

  if (return_stats) {
    stats <- ggpubr::compare_means(as.formula(paste(y_var, "~", x_var)),
                                   data = data_filtered, method = method,
                                   comparisons = comparisons)
    return(list(plot = p, stats = stats))
  } else {
    return(p)
  }
}


#' Raincloud plot with DESeq2 adjusted p-values
#'
#' Variant of \code{raincloud_plot()} for displaying DESeq2 results. Instead of
#' computing pairwise statistics from the data, this function accepts
#' pre-computed adjusted p-values from a DESeq2 results table and annotates
#' each facet panel accordingly.
#'
#' @param data A data frame in long format.
#' @param x_var Character. Column name for the grouping variable (x-axis).
#' @param y_var Character. Column name for the continuous variable (y-axis).
#' @param colors Named character vector of fill/colour values, one per group level.
#' @param custom_x_labels Character vector of x-axis tick labels.
#' @param legend_labels Character vector of legend labels.
#' @param legend_title Character. Title for the colour/fill legend.
#' @param title Character. Plot title.
#' @param x_label Character. x-axis label. Defaults to \code{x_var} if NULL.
#' @param y_label Character. y-axis label. Defaults to \code{y_var} if NULL.
#' @param sample_id Character. Optional column name of a sample identifier for
#'   counting unique samples per group.
#' @param facet_by Character. Column name to facet by (typically gene name or
#'   gene symbol).
#' @param deseq_pvalues Data frame with columns matching \code{facet_by} and
#'   \code{padj}, used to annotate each facet panel.
#' @param shape Character. Optional column name to map to point shape.
#' @param facet_order Character vector. Factor level order for the facet variable.
#' @param show_sample_size Logical. If TRUE (default), appends "n = X" to each
#'   x-axis tick label.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' deseq_raincloud_plot(data = mydata, x_var = "group", y_var = "expression",
#'                      colors = c(A = "red", B = "blue"),
#'                      custom_x_labels = c("Group A", "Group B"),
#'                      legend_labels = c("Group A", "Group B"),
#'                      legend_title = "Group", title = "Expression by Group",
#'                      facet_by = "gene", deseq_pvalues = pval_df)
#' }
deseq_raincloud_plot <- function(data,
                                 x_var,
                                 y_var,
                                 colors,
                                 custom_x_labels,
                                 legend_labels,
                                 legend_title,
                                 title,
                                 x_label = NULL,
                                 y_label = NULL,
                                 sample_id = NULL,
                                 facet_by = NULL,
                                 deseq_pvalues = NULL,
                                 shape = NULL,
                                 facet_order = NULL,
                                 show_sample_size = TRUE) {

  # Filter missing values
  data_filtered <- data %>%
    dplyr::filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))

  # Set facet order
  if (!is.null(facet_by) && !is.null(facet_order)) {
    data_filtered[[facet_by]] <- factor(data_filtered[[facet_by]], levels = facet_order)
  }

  # Set factor levels for x variable
  group_levels <- levels(factor(data_filtered[[x_var]]))
  data_filtered[[x_var]] <- factor(data_filtered[[x_var]], levels = group_levels)

  # Build x-axis labels with optional sample sizes
  if (show_sample_size) {
    if (!is.null(sample_id)) {
      group_labels <- sapply(seq_along(group_levels), function(i) {
        n <- length(unique(data_filtered[data_filtered[[x_var]] == group_levels[i], ][[sample_id]]))
        paste0(custom_x_labels[i], "\nn = ", n)
      })
    } else {
      group_labels <- sapply(seq_along(group_levels), function(i) {
        n <- sum(data_filtered[[x_var]] == group_levels[i], na.rm = TRUE)
        paste0(custom_x_labels[i], "\nn = ", n)
      })
    }
  } else {
    group_labels <- custom_x_labels
  }
  names(group_labels) <- group_levels

  # Base plot
  p <- ggplot2::ggplot(data_filtered,
                       ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]],
                                    fill = .data[[x_var]])) +
    ggdist::stat_slab(adjust = 2, alpha = 0.8, side = "right",
                      scale = 0.5, normalize = "groups",
                      position = ggplot2::position_nudge(x = 0.2))

  # Jitter layer
  if (!is.null(shape)) {
    p <- p + ggplot2::geom_point(
      position = ggplot2::position_jitter(width = .15), size = 1,
      ggplot2::aes(color = .data[[x_var]], shape = .data[[shape]]))
  } else {
    p <- p + ggplot2::geom_point(
      position = ggplot2::position_jitter(width = .15), size = 1,
      ggplot2::aes(color = .data[[x_var]]))
  }

  # Boxplot
  p <- p + ggplot2::geom_boxplot(alpha = 0.8, width = 0.3, median.linewidth = 1.5,
                                 outlier.shape = NA)

  # Faceting with DESeq2 p-value annotations
  if (!is.null(facet_by) && !is.null(deseq_pvalues)) {

    format_pvalue <- function(p) {
      if (is.na(p)) return("p = NA")
      sprintf("p = %.3e", p)
    }

    facet_levels <- if (!is.null(facet_order)) facet_order else unique(data_filtered[[facet_by]])

    annotation_df <- data.frame()
    for (facet_val in facet_levels) {
      p_val <- deseq_pvalues[deseq_pvalues[[facet_by]] == facet_val, "padj"][1]

      facet_data <- data_filtered[data_filtered[[facet_by]] == facet_val, ]
      y_max <- max(facet_data[[y_var]], na.rm = TRUE)
      y_min <- min(facet_data[[y_var]], na.rm = TRUE)
      y_position <- y_max + 0.08 * (y_max - y_min)

      temp_df <- data.frame(x = 1.5, y = y_position,
                            label = format_pvalue(p_val),
                            stringsAsFactors = FALSE)
      temp_df[[facet_by]] <- facet_val
      annotation_df <- rbind(annotation_df, temp_df)
    }

    if (!is.null(facet_order)) {
      annotation_df[[facet_by]] <- factor(annotation_df[[facet_by]], levels = facet_order)
    }

    p <- p +
      ggplot2::facet_wrap(as.formula(paste("~", facet_by)), scales = "free_y") +
      ggplot2::geom_text(data = annotation_df,
                         ggplot2::aes(x = x, y = y, label = label),
                         inherit.aes = FALSE, size = 5, vjust = 0)
  }

  # Scales, labels, theme
  legend_labels_named <- setNames(legend_labels, group_levels)

  p <- p +
    ggplot2::scale_x_discrete(labels = group_labels) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::scale_fill_manual(values = colors, labels = legend_labels_named,
                               name = legend_title) +
    ggplot2::scale_color_manual(values = colors, labels = legend_labels_named,
                                name = legend_title) +
    ggplot2::labs(title = title,
                  x = ifelse(!is.null(x_label), x_label, x_var),
                  y = ifelse(!is.null(y_label), y_label, y_var)) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      axis.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 12),
      strip.text = ggplot2::element_text(size = 14, face = "bold"))

  return(p)
}
