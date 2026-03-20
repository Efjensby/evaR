#' Generic expression heatmap using ComplexHeatmap
#'
#' Scales features (columns) to z-scores, transposes the matrix, and renders a
#' ComplexHeatmap with column annotations derived from sample metadata.
#' Supports both discrete and continuous annotation variables.
#'
#' @param dataframe A data frame with samples as rows and features as columns.
#'   Row names must match row names of \code{metadata}.
#' @param metadata A data frame of sample-level annotations. Row names must
#'   match row names of \code{dataframe}.
#' @param feature_cols Character vector of column names in \code{dataframe} to
#'   include in the heatmap (e.g. gene names or score names).
#' @param annotation_vars Character vector of column names from \code{metadata}
#'   to display as column annotations.
#' @param color_palettes Named list of colour vectors for discrete annotation
#'   variables. Names must match \code{annotation_vars}.
#' @param annotation_labels Character vector of display labels for annotations.
#'   If provided, must be the same length and order as \code{annotation_vars}.
#' @param row_labels Named character vector mapping feature column names to
#'   display labels for heatmap rows. Optional.
#' @param continuous_vars Character vector of \code{annotation_vars} that are
#'   continuous rather than discrete. Optional.
#' @param continuous_colors Named character vector mapping continuous variable
#'   names to a single colour used as the high end of a white-to-colour
#'   gradient. Optional.
#' @param legend_params Named list of annotation legend parameters passed to
#'   \code{HeatmapAnnotation()}. Optional.
#' @param heatmap_legend_param List of legend parameters for the main heatmap
#'   colour key.
#' @param column_title Character. Title displayed above the heatmap.
#' @param column_title_gp A \code{gpar()} object controlling column title
#'   appearance.
#' @param annotation_name_fontsize Numeric. Font size for annotation labels.
#' @param name Character. Label for the heatmap colour key.
#' @param column_gap,row_gap \code{unit()} objects controlling gap sizes
#'   between column/row slices.
#' @param column_split Numeric or factor. Number of column clusters or a factor
#'   vector defining column groupings.
#' @param cluster_column_slices Logical. Whether to cluster column slices.
#' @param show_column_names,show_row_names Logical. Whether to display column
#'   or row names.
#' @param cluster_rows,cluster_columns Logical. Whether to cluster
#'   rows/columns.
#' @param clustering_distance_columns,clustering_distance_rows Character.
#'   Distance metric for clustering. Default \code{"spearman"}.
#' @param clustering_method_columns,clustering_method_rows Character.
#'   Agglomeration method for clustering. Default \code{"ward.D"}.
#' @param ... Additional arguments passed to \code{ComplexHeatmap::Heatmap()}.
#'
#' @return A \code{ComplexHeatmap::Heatmap} object.
#' @export
#'
#' @examples
#' \dontrun{
#' expression_heatmap(dataframe = expr_df, metadata = meta_df,
#'                    feature_cols = gene_list,
#'                    annotation_vars = c("group", "PSA"),
#'                    color_palettes = list(group = c(A = "red", B = "blue")))
#' }
expression_heatmap <- function(dataframe,
                               metadata,
                               feature_cols,
                               annotation_vars,
                               color_palettes,
                               annotation_labels = NULL,
                               row_labels = NULL,
                               continuous_vars = NULL,
                               continuous_colors = NULL,
                               legend_params = NULL,
                               heatmap_legend_param = list(
                                 title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                                 labels_gp = grid::gpar(fontsize = 12)
                               ),
                               column_title = "Heatmap",
                               column_title_gp = grid::gpar(fontsize = 20, fontface = "bold"),
                               annotation_name_fontsize = 14,
                               name = "Scaled score (z)",
                               column_gap = grid::unit(4, "mm"),
                               column_split = 2,
                               row_gap = grid::unit(2, "mm"),
                               cluster_column_slices = FALSE,
                               show_column_names = FALSE,
                               show_row_names = TRUE,
                               cluster_rows = TRUE,
                               cluster_columns = TRUE,
                               clustering_distance_columns = "spearman",
                               clustering_method_columns = "ward.D",
                               clustering_distance_rows = "spearman",
                               clustering_method_rows = "ward.D",
                               ...) {

  stopifnot(identical(rownames(dataframe), rownames(metadata)))

  # Scale and transpose
  scaled_df <- dataframe[, feature_cols] %>%
    scale() %>%
    t()
  colnames(scaled_df) <- rownames(dataframe)

  if (!is.null(row_labels)) {
    rownames(scaled_df) <- row_labels[rownames(scaled_df)]
  }

  # Build annotation colour list
  annotation_colors <- list()
  for (var_name in annotation_vars) {
    if (!is.null(continuous_vars) && var_name %in% continuous_vars) {
      col <- if (!is.null(continuous_colors) && var_name %in% names(continuous_colors)) {
        continuous_colors[[var_name]]
      } else {
        "blue"
      }
      var_values <- metadata[[var_name]]
      annotation_colors[[var_name]] <- circlize::colorRamp2(
        c(min(var_values, na.rm = TRUE), max(var_values, na.rm = TRUE)),
        c("white", col))
    } else {
      annotation_colors[[var_name]] <- color_palettes[[var_name]]
    }
  }

  # Prepare annotation data frame
  annotation_df <- metadata[rownames(dataframe), annotation_vars, drop = FALSE]

  # Rename if labels provided
  if (!is.null(annotation_labels)) {
    colnames(annotation_df) <- annotation_labels
    names(annotation_colors) <- annotation_labels

    if (!is.null(legend_params)) {
      new_names <- character(length(names(legend_params)))
      for (i in seq_along(names(legend_params))) {
        idx <- match(names(legend_params)[i], annotation_vars)
        new_names[i] <- if (!is.na(idx)) annotation_labels[idx] else names(legend_params)[i]
      }
      names(legend_params) <- new_names
    }
  }

  annotation <- ComplexHeatmap::HeatmapAnnotation(
    df = annotation_df,
    col = annotation_colors,
    annotation_legend_param = legend_params,
    annotation_name_gp = grid::gpar(fontsize = annotation_name_fontsize),
    na_col = "white",
    show_legend = TRUE
  )

  scaled_df %>%
    ComplexHeatmap::Heatmap(
      top_annotation = annotation,
      column_title = column_title,
      column_title_gp = column_title_gp,
      name = name,
      heatmap_legend_param = heatmap_legend_param,
      column_gap = column_gap,
      column_split = column_split,
      row_gap = row_gap,
      cluster_column_slices = cluster_column_slices,
      show_column_names = show_column_names,
      show_row_names = show_row_names,
      cluster_rows = cluster_rows,
      cluster_columns = cluster_columns,
      clustering_distance_columns = clustering_distance_columns,
      clustering_method_columns = clustering_method_columns,
      clustering_distance_rows = clustering_distance_rows,
      clustering_method_rows = clustering_method_rows,
      ...)
}
