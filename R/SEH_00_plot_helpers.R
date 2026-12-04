# 00_plot_helpers.R
# Shared helpers for DASH atlas scripts (plots + registries)
# Loading the new renvironment and the seurat object

library(SeuratObject)
library(Seurat)
library(dplyr)
library(stringr)
library(openxlsx)
library(tidyverse)
library(readr)
library(patchwork)
library(scCustomize)
library(tidyr)
library(RCurl)
library(ggplot2)
library(grid)  
library(tibble)
library(scales)
library(cowplot)
library(shadowtext)
library(readr)
library(bit64)
library(clustree)
library(grid)
library(sctransform)
library(DT)
library(knitr)
library(leidenbase)
library(pheatmap)
library(RColorBrewer)
library(readr)
library(scCustomize)
library(future)
library(presto)
library(ComplexHeatmap)
library(BiocManager)
library(glmGamPoi)
library(clustree)

# Load in annotation file
# Path to a CSV file containing annotation metadata.
# A data frame with one row per gene and columns such as `gene`, `Length`, `Pfam_annotation`, and homolog fields.
ann_df <- read_csv("/home/hogese/Excel_Spreadsheets/Parsed_annotation.csv", show_col_types = FALSE)

# No axes theme
#' Remove all axis elements from a ggplot theme
#'
#' A convenience theme fragment for UMAP and other dimensionality reduction plots
#' where axis titles, tick marks, and grid lines are not needed.
#'
#' @format A ggplot2 theme object.
#'
#' @details
#' This object is intended to be added to an existing plot with `+`.
#' It removes axis text, titles, ticks, lines, grids, and borders.
#'
#' @examples
#' p + theme_no_axes
#' where p = any ggplot2 object
  # Typical input: any ggplot2 object.
  # Typical use: UMAPs, feature plots, and highlight plots. 

theme_no_axes <- theme(
  axis.title   = element_blank(),
  axis.text    = element_blank(),
  axis.ticks   = element_blank(),
  axis.line    = element_blank(),
  panel.grid   = element_blank(),
  panel.border = element_blank()
)


  # Clean UMAP theme
#' Apply a clean white background theme for UMAP-style plots
#'
#' @param legend_pos Legend position passed to `theme(legend.position = ...)`.
#'   Common values are `"right"`, `"left"`, `"bottom"`, `"top"`, or `"none"`.
#' @param title Logical; whether to show the plot title.
#' @param title_size Title font size when `title = TRUE`.
#'
#' @return A `ggplot2` theme object.
#'
#' @details
#' This theme assumes a white background and is intended for dimensionality
#' reduction plots rendered on a white canvas.
#' If `title = FALSE`, the title is removed entirely.
#'
#' @examples
#' p + clean_umap_theme(legend_pos = "right", title = TRUE, title_size = 14)
#' 

## Input requirements: a ggplot2 object to which the theme will be added.
## Use case: consistent formatting across all UMAP and highlight plots.

clean_umap_theme <- function(legend_pos = "right",
                             title = FALSE,
                             title_size = 16) {
  base <- theme_void() +
    theme(
      legend.position = legend_pos,
      legend.title    = element_blank(),
      plot.margin     = margin(10, 10, 10, 10),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key       = element_rect(fill = "white", color = NA)
    )
  
  if (isTRUE(title)) {
    base + theme(
      plot.title = element_text(hjust = 0.5, size = title_size, face = "bold"),
      plot.title.position = "plot"
    )
  } else {
    base + theme(
      plot.title = element_blank(),
      plot.title.position = "plot"
    )
  }
}

  # Clean file names
#' Make a string safe for use as a file name
#'
#' @param x A character vector of file names or labels.
#'
#' @return A character vector with whitespace replaced by underscores and unsafe
#'   characters removed.
#'
#' @details
#' This function keeps only letters, numbers, underscores, and hyphens.
#' Multiple underscores are collapsed into one and leading/trailing underscores
#' are removed.
#'
#' @examples
#' sanitize_filename("Adult stage / replicate 1")
#' sanitize_filename(c("Cluster A", "Cluster/B"))
#' 
    ## Input requirements: character strings.
    ## Use case: creating stable output file names for plots, tables, and exports.
sanitize_filename <- function(x) {
  x %>%
    gsub("[[:space:]]+", "_", .) %>%
    gsub("[^A-Za-z0-9_\\-]+", "", .) %>%
    gsub("_+", "_", .) %>%
    gsub("^_|_$", "", .)
}

# UMAP compass
#' Add a small compass-style axis annotation to a UMAP plot
#'
#' @param p A ggplot object, typically a UMAP plot.
#' @param anchor_frac Numeric vector of length 2 giving the anchor position as a
#'   fraction of the plot range, in x and y.
#' @param arrow_frac Fraction of the plot range used as the arrow length.
#' @param arrow_lwd Line width for the compass arrows.
#' @param text_size Text size for the `UMAP 1` and `UMAP 2` labels.
#' @param x_label Label for the horizontal axis arrow.
#' @param y_label Label for the vertical axis arrow.
#' @param hjust_x Horizontal justification for the x-axis label.
#'
#' @return A ggplot object with arrow annotations added.
#'
#' @details
#' The function uses `ggplot_build()` to infer the panel range, so the plot should
#' already be fully constructed before calling this helper.
#'
#' @examples
#' p2 <- add_umap_compass(p)
add_umap_compass <- function(p,
                             anchor_frac = c(0.05, 0.05),
                             arrow_frac  = 0.096,
                             arrow_lwd   = 0.6,
                             text_size   = 3.0,
                             x_label = "UMAP 1",
                             y_label = "UMAP 2",
                             hjust_x = -0.02) {
  
  b  <- ggplot_build(p)
  pp <- b$layout$panel_params[[1]]
  xr <- pp$x.range
  yr <- pp$y.range
  
  arrow_len <- arrow_frac * min(diff(xr), diff(yr))
  x0 <- xr[1] + anchor_frac[1] * diff(xr)
  y0 <- yr[1] + anchor_frac[2] * diff(yr)
  
  p +
    annotate(
      "segment",
      x = x0, xend = x0 + arrow_len, y = y0, yend = y0,
      linewidth = arrow_lwd,
      arrow = arrow(length = grid::unit(2.0, "mm"), type = "closed")
    ) +
    annotate(
      "segment",
      x = x0, xend = x0, y = y0, yend = y0 + arrow_len,
      linewidth = arrow_lwd,
      arrow = arrow(length = grid::unit(2.0, "mm"), type = "closed")
    ) +
    annotate(
      "text",
      x = x0 + arrow_len, y = y0,
      label = x_label,
      hjust = hjust_x, vjust = 0.5,
      size = text_size
    ) +
    annotate(
      "text",
      x = x0, y = y0 + arrow_len,
      label = y_label,
      hjust = 0.5, vjust = -0.25,
      size = text_size
    )
}

#' Add winner-take-all module annotations to a Seurat object
#'
#' Assign a single module-based annotation to each cluster and add the resulting
#' annotations to the Seurat object's metadata for downstream plotting and
#' annotated object export.
#'
#' @param obj A Seurat object.
#' @param cluster_col Name of the metadata column containing cluster labels.
#' @param module_cols Character vector of metadata columns containing module scores.
#' @param label_map Named character vector mapping each module score column
#'   name to its display label.
#' @param level_order Character vector specifying the factor level order for the
#'   output annotation column. If `"Unassigned"` is present, it is moved to the
#'   final level.
#' @param cell_score_cutoff Minimum module score required for a cell to count as
#'   positive for that module. Defaults to `0.25`.
#' @param pct_cutoff Minimum fraction of cells within a cluster that must meet
#'   `cell_score_cutoff` for a module to be eligible as the cluster winner.
#'   Defaults to `0.20`.
#' @param out_col Name of the new metadata column containing the mapped annotation
#'   labels.
#' @param out_raw_col Name of the new metadata column containing the raw winning
#'   module names.
#'
#' @return The Seurat object with `out_col` and `out_raw_col` added to its metadata.
#'
#' @details
#' For each cluster, the function calculates the fraction of cells whose module
#' score is greater than or equal to `cell_score_cutoff` for each module.
#' Modules that do not exceed `pct_cutoff` are excluded from consideration.
#' Among the remaining modules, the one with the highest fraction of qualifying
#' cells is selected as the cluster winner.
#'
#' If no module exceeds `pct_cutoff` in a cluster, that cluster is labeled
#' `"Unassigned"`.
#'
#' The winning module name is stored in `out_raw_col`, while `label_map` is used
#' to create the display label stored in `out_col`. The output annotation column
#' is converted to a factor using `level_order`.
#'
#' This helper is intended for generating cluster-level annotations that can be
#' used in downstream annotated UMAP plots and exported annotated Seurat objects.
#'
#' @examples
#' \dontrun{
#' repro_label_map <- c(
#'   "Cement.Gland"  = "Cement Gland",
#'   "Female.Antrum" = "Female Antrum",
#'   "Ovary"         = "Ovary",
#'   "Prostate"      = "Prostate",
#'   "Testis"        = "Testis",
#'   "Stylet"        = "Stylet"
#' )
#'
#' repro_level_order <- c(
#'   "Cement Gland",
#'   "Female Antrum",
#'   "Ovary",
#'   "Prostate",
#'   "Testis",
#'   "Stylet",
#'   "Unassigned"
#' )
#'
#' Reproductive_System_Subset <- add_wta_annotation(
#'   obj = Reproductive_System_Subset,
#'   cluster_col = "sct_reproductive_snn_res.0.1",
#'   module_cols = modules,
#'   label_map = repro_label_map,
#'   level_order = repro_level_order,
#'   cell_score_cutoff = 0.25,
#'   pct_cutoff = 0.20,
#'   out_col = "WTA_Reproductive",
#'   out_raw_col = "WTA_Reproductive_Raw"
#' )
#'
#' # The resulting annotation column can then be used for an annotated UMAP:
#' DimPlot_scCustom(
#'   seurat_object = Reproductive_System_Subset,
#'   group.by = "WTA_Reproductive"
#' )
#' }
#'
add_wta_annotation <- function(
    obj,
    cluster_col,
    module_cols,
    label_map,
    level_order,
    cell_score_cutoff = 0.25,
    pct_cutoff = 0.20,
    out_col,
    out_raw_col) {
  
  stopifnot(inherits(obj, "Seurat"))
  stopifnot(cluster_col %in% colnames(obj@meta.data))
  
  missing_ms <- setdiff(module_cols, colnames(obj@meta.data))
  if (length(missing_ms) > 0) {
    stop("Missing module score cols:\n", paste(missing_ms, collapse = ", "))
  }
  
  missing_labels <- setdiff(module_cols, names(label_map))
  if (length(missing_labels) > 0) {
    stop("Missing label_map entries for:\n", paste(missing_labels, collapse = ", "))
  }
  
  meta <- obj@meta.data %>%
    dplyr::mutate(cluster = as.character(.data[[cluster_col]])) %>%
    dplyr::filter(!is.na(cluster))
  
  cluster_n_tbl <- meta %>%
    dplyr::count(cluster, name = "n_cells")
  
  pct_wide <- meta %>%
    dplyr::group_by(cluster) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(module_cols),
        ~ mean(.x >= cell_score_cutoff, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  
  pct_long <- pct_wide %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(module_cols),
      names_to = "module",
      values_to = "pct_expressing"
    ) %>%
    dplyr::mutate(
      enriched = pct_expressing > pct_cutoff
    )
  
  winner_tbl <- pct_long %>%
    dplyr::group_by(cluster) %>%
    dplyr::group_modify(function(.x, .g) {
      x_enriched <- .x %>%
        dplyr::filter(enriched) %>%
        dplyr::arrange(dplyr::desc(pct_expressing),
                       match(module, module_cols))
      
      if (nrow(x_enriched) == 0) {
        return(tibble::tibble(
          winner_raw = NA_character_,
          winner_pct = NA_real_
        ))
      }
      
      x_enriched %>%
        dplyr::slice(1) %>%
        dplyr::transmute(
          winner_raw = module,
          winner_pct = pct_expressing
        )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      winner_label = dplyr::if_else(
        is.na(winner_raw),
        "Unassigned",
        unname(label_map[winner_raw])
      )
    )
  
  # Summary table: one row per cluster, with per-module percentages plus winner
  summary_tbl <- pct_wide %>%
    dplyr::left_join(cluster_n_tbl, by = "cluster") %>%
    dplyr::left_join(winner_tbl, by = "cluster") %>%
    dplyr::arrange(match(cluster, unique(meta$cluster))) %>%
    dplyr::rename_with(~ paste0("pct_", .x), .cols = dplyr::all_of(module_cols))
  
  # Add labels back to each cell based on cluster winner
  cluster_to_raw   <- setNames(summary_tbl$winner_raw, summary_tbl$cluster)
  cluster_to_label <- setNames(summary_tbl$winner_label, summary_tbl$cluster)
  
  cell_ids <- rownames(obj@meta.data)
  cluster_vec <- as.character(obj@meta.data[[cluster_col]])
  
  raw_vec <- unname(cluster_to_raw[cluster_vec])
  label_vec <- unname(cluster_to_label[cluster_vec])
  
  names(raw_vec) <- cell_ids
  names(label_vec) <- cell_ids
  
  raw_vec[is.na(raw_vec)] <- "Unassigned"
  label_vec[is.na(label_vec)] <- "Unassigned"
  
  obj <- Seurat::AddMetaData(obj, metadata = raw_vec, col.name = out_raw_col)
  obj <- Seurat::AddMetaData(obj, metadata = label_vec, col.name = out_col)
  
  level_order <- unique(trimws(as.character(level_order)))
  label_chr <- trimws(as.character(obj[[out_col]][, 1]))
  
  if ("Unassigned" %in% level_order) {
    level_order <- c(setdiff(level_order, "Unassigned"), "Unassigned")
  }
  
  obj[[out_col]] <- factor(label_chr, levels = level_order)
  
  return(list(
    obj = obj,
    summary_tbl = summary_tbl,
    pct_long = pct_long
  ))
}

#' Create sequential cluster IDs for consistent plotting and reporting
#'
#' Convert an existing cluster metadata column into sequential cluster IDs
#' ordered by the numeric content of the original labels.
#'
#' @param obj A Seurat object.
#' @param cluster_col Name of the metadata column containing the original
#'   cluster labels.
#' @param out_col Name of the new metadata column containing sequential
#'   cluster IDs. Defaults to `"cluster_seq"`.
#' @param store_map_misc_name Name of the `obj@misc` entry used to store the
#'   mapping between the original cluster labels and the new sequential IDs.
#'   Defaults to `"cluster_seq_map_split40"`.
#'
#' @return The Seurat object with a new sequential cluster metadata column.
#'   The original-to-sequential cluster mapping is also stored in `obj@misc`.
#'
#' @details
#' This helper is intended to produce stable, easy-to-read cluster ordering
#' for downstream plots, dot plots, tables, and other outputs.
#'
#' Cluster labels are first converted to character values and sorted using
#' their numeric content. This is particularly useful after subclustering,
#' when labels such as `"15-1"` and `"15-2"` may otherwise be treated as
#' non-numeric labels and placed out of order relative to clusters `"14"` and
#' `"16"`.
#'
#' After sorting, the original cluster labels are mapped to sequential IDs
#' starting at `1`. The mapping is retained in `obj@misc` so that the
#' sequential labels can be related back to the original cluster identities.
#'
#' @examples
#' \dontrun{
#' Reproductive_System_Subset <- add_cluster_seq(
#'   obj = Reproductive_System_Subset,
#'   cluster_col = "sct_reproductive_snn_res.0.1",
#'   out_col = "cluster_seq",
#'   store_map_misc_name = "cluster_seq_map"
#' )
#'
#' # Use the sequential IDs for plotting in a consistent order
#' DimPlot_scCustom(
#'   seurat_object = Reproductive_System_Subset,
#'   group.by = "cluster_seq"
#' )
#' }
#'
add_cluster_seq <- function(obj,
                            cluster_col,
                            out_col = "cluster_seq",
                            store_map_misc_name = "cluster_seq_map_split40") {
  old_clusters <- unique(as.character(obj[[cluster_col]][, 1]))
  
  numeric_part <- suppressWarnings(
    as.numeric(stringr::str_extract(old_clusters, "^\\d+")))
  
  old_clusters <- old_clusters[
    order(
      is.na(numeric_part),
      numeric_part,
      old_clusters
    )]
  new_clusters <- as.character(seq_along(old_clusters))
  cluster_map  <- setNames(new_clusters, old_clusters)
  
  cluster_seq_vec <- cluster_map[as.character(obj[[cluster_col]][, 1])]
  names(cluster_seq_vec) <- colnames(obj)
  
  obj <- Seurat::AddMetaData(obj, cluster_seq_vec, col.name = out_col)
  obj[[out_col]] <- factor(obj[[out_col]][, 1], levels = new_clusters)
  
  obj@misc[[store_map_misc_name]] <- cluster_map
  obj
}

# Add halo labels
#' Add halo-style cluster labels to a UMAP plot
#'
#' @param obj A Seurat object with embeddings stored under `reduction`.
#' @param p A ggplot object, typically a UMAP plot.
#' @param reduction Name of the dimensionality reduction to use, such as `"umap"`.
#' @param cluster_col Optional metadata column for grouping labels. If `NULL`, the
#'   current identities from `Idents(obj)` are used.
#' @param fun Summary function used to compute the cluster center; defaults to `median`.
#' @param size Text size for the halo labels.
#' @param label_nudges Optional data frame with columns `cluster`, `nudge_x`,
#'   and `nudge_y` used to manually reposition labels and reduce overlap.
#' @return A ggplot object with halo labels added.
#'
#' @details
#' The function computes one label position per cluster from the embedding coordinates
#' and overlays labels using `shadowtext::geom_shadowtext()`.
#'
#' This version uses a simple black label with a white halo.
#'
#' @examples
#' \dontrun{
#' p <- DimPlot_scCustom(Neural_Subset, label = FALSE)
#' p <- add_halo_labels(Neural_Subset, p, reduction = "neural_ciliated_umap")
#' }
#' 
  ## Input requirements: Seurat object with an available embedding and a matching plot.
  ## Use case: general cluster labeling without color-specific styling.

add_halo_labels <- function(obj, p, reduction, cluster_col = NULL, fun = median, size = 3, label_nudges = NULL) {
  
  umap_mat <- Seurat::Embeddings(obj, reduction)[, 1:2, drop = FALSE]
  
  clust <- if (is.null(cluster_col)) {
    as.character(Seurat::Idents(obj))
  } else {
    as.character(obj@meta.data[[cluster_col]])
  }
  
  umap_df <- data.frame(
    x = umap_mat[, 1],
    y = umap_mat[, 2],
    cluster = clust
  )
  
  centers <- stats::aggregate(cbind(x, y) ~ cluster, data = umap_df, FUN = fun)
  
  if (!is.null(label_nudges)) {
    centers <- dplyr::left_join(centers, label_nudges, by = "cluster")
    centers$nudge_x[is.na(centers$nudge_x)] <- 0
    centers$nudge_y[is.na(centers$nudge_y)] <- 0
  } else {
    centers$nudge_x <- 0
    centers$nudge_y <- 0
  }
  
  centers$x <- centers$x + centers$nudge_x
  centers$y <- centers$y + centers$nudge_y
  
  p +
    shadowtext::geom_shadowtext(
      data = centers,
      aes(x = x, y = y, label = cluster),
      colour = "black",
      bg.colour = "white",
      bg.r = 0.25,
      size = size,
      fontface = "bold"
    )
}
# add colored halo labels
#' Add halo-style labels with per-cluster text colors and optional nudging
#'
#' @param obj A Seurat object with embeddings stored under `reduction`.
#' @param p A ggplot object.
#' @param reduction Name of the dimensionality reduction to use.
#' @param cluster_col Metadata column containing cluster labels.
#' @param color_map Named character vector mapping cluster labels to text colors.
#' @param label_nudges Optional data frame with columns `cluster`, `nudge_x`, and `nudge_y`.
#' @param fun Summary function for label center calculation.
#' @param size Text size.
#' @param bg_r Halo radius.
#'
#' @return A ggplot object with colored halo labels added.
#'
#' @details
#' Use this helper when different clusters need different text colors or when labels
#' need manual offsets to avoid overlap.
#'
#' @examples
#' \dontrun{
#' nudges <- data.frame(cluster = c("0", "1"), nudge_x = c(0.1, -0.2), nudge_y = c(0, 0.1))
#' p <- add_halo_text_colored(
#'   Neural_Subset, p,
#'   reduction = "neural_ciliated_umap",
#'   cluster_col = "neural_ciliated_snn_res.0.2",
#'   color_map = c("0" = "red", "1" = "blue"),
#'   label_nudges = nudges
#' )
#' }
  ## Input requirements: Seurat object, plot, cluster metadata column, and a named color vector.
  ## Use case: cluster labels with custom color styling.

add_halo_text_colored <- function(obj, p, reduction,
                                  cluster_col,
                                  color_map,
                                  label_nudges = NULL,
                                  fun = median,
                                  size = 6,
                                  bg_r = 0.16) {
  
  umap_mat <- Seurat::Embeddings(obj, reduction)[, 1:2, drop = FALSE]
  clust <- as.character(obj@meta.data[[cluster_col]])
  
  df <- data.frame(
    x = umap_mat[, 1],
    y = umap_mat[, 2],
    cluster = clust
  )
  
  centers <- stats::aggregate(cbind(x, y) ~ cluster, data = df, FUN = fun)
  
  if (!is.null(label_nudges)) {
    centers <- dplyr::left_join(centers, label_nudges, by = "cluster")
    centers$nudge_x[is.na(centers$nudge_x)] <- 0
    centers$nudge_y[is.na(centers$nudge_y)] <- 0
  } else {
    centers$nudge_x <- 0
    centers$nudge_y <- 0
  }
  
  centers$x <- centers$x + centers$nudge_x
  centers$y <- centers$y + centers$nudge_y
  
  centers$lab_color <- unname(color_map[as.character(centers$cluster)])
  centers$lab_color[is.na(centers$lab_color)] <- "black"
  
  p +
    shadowtext::geom_shadowtext(
      data = centers,
      aes(x = x, y = y, label = cluster),
      inherit.aes = FALSE,
      color = centers$lab_color,
      bg.colour = "white",
      bg.r = bg_r,
      size = size,
      fontface = "bold"
    )
}


# Legend helper (FeaturePlot full-height)
#' Rebuild a plot so the legend fills the full plot height
#'
#' @param p A ggplot object with a visible legend.
#' @param legend_barwidth_in Legend bar width in inches.
#' @param legend_relwidth Relative width allocated to the legend panel in the final layout.
#' @param right_pad_pt Right padding for the legend panel.
#' @param left_nudge_pt Left margin adjustment for the main plot.
#'
#' @return A `cowplot` composite with the main plot and a separate legend panel.
#'
#' @details
#' This helper is useful for feature plots and other plots where the legend should be
#' visually tall and aligned to the right of a square plot.
#'
#' It extracts the legend grob from a second copy of the plot and combines it with the
#' main panel using `cowplot::plot_grid()`.
#'
#' @examples
#' \dontrun{
#' combined <- make_fullheight_legend_plot(p)
#' }
#' 
  ## Input requirements: a ggplot object that contains a legend.
  ## Use case: taller color bars for expression plots.

make_fullheight_legend_plot <- function(
    p,
    legend_barwidth_in = 0.22,
    legend_relwidth = 0.12,
    right_pad_pt = 12,
    left_nudge_pt = -20
) {
  
  p_main <- p +
    coord_fixed(ratio = 1) +
    theme(
      plot.margin = margin(
        0,
        left_nudge_pt,
        0,
        0
      )
    )
  
  p_leg <- p +
    coord_fixed(ratio = 1) +
    theme(
      legend.position   = "right",
      legend.box.margin = margin(0, 0, 0, 0),
      legend.margin     = margin(0, 0, 0, 0),
      legend.spacing.x  = grid::unit(0, "pt"),
      plot.margin       = margin(
        0,
        right_pad_pt,
        0,
        0
      )
    ) +
    guides(
      colour = guide_colorbar(
        barheight = grid::unit(1.25, "npc"),
        barwidth  = grid::unit(
          legend_barwidth_in,
          "in"
        )
      ),
      fill = guide_colorbar(
        barheight = grid::unit(1.25, "npc"),
        barwidth  = grid::unit(
          legend_barwidth_in,
          "in"
        )
      )
    )
  
  g <- ggplotGrob(p_leg)
  
  idx <- which(
    vapply(
      g$grobs,
      function(x) x$name,
      character(1)
    ) == "guide-box"
  )
  
  # No legend: return the plot unchanged
  if (length(idx) == 0) {
    return(p)
  }
  
  leg <- g$grobs[[idx[1]]]
  
  cowplot::plot_grid(
    p_main,
    leg,
    ncol = 2,
    rel_widths = c(1, legend_relwidth),
    align = "h",
    axis = "tb"
  )
}

# 8) Replicate highlight plot
#' Highlight one replicate or library against all other cells
#'
#' @param obj A Seurat object.
#' @param rep_col Metadata column containing replicate/library labels.
#' @param rep_name The replicate or library to highlight.
#' @param reduction_use Name of the UMAP or other reduction to plot.
#' @param rep_colors Named character vector of colors for replicates.
#' @param pt.size Point size.
#' @param other_col Color used for all non-highlighted cells.
#' @param title_size Plot title size.
#'
#' @return A ggplot object.
#'
#' @details
#' The function adds a temporary `rep_show` metadata column, colors the selected
#' replicate/library distinctly, and renders a UMAP-style highlight plot.
#'
#' @examples
#' \dontrun{
#' p <- make_rep_highlight_plot(
#'   obj = Neural_Subset,
#'   rep_col = "library_id",
#'   rep_name = "lib_01",
#'   reduction_use = "neural_ciliated_umap",
#'   rep_colors = c(lib_01 = "#1b9e77", lib_02 = "#d95f02")
#' )
#' }
#' 
  ##Input requirements: Seurat object with rep_col in metadata and a reduction already computed.
  ## Use case: visualize one library or replicate contribution within a merged object.
make_rep_highlight_plot <- function(obj, rep_col, rep_name, reduction_use, rep_colors,
                                    pt.size = 0.02, other_col = "grey85",
                                    title_size = 16) {
  
  obj$rep_show <- ifelse(as.character(obj@meta.data[[rep_col]]) == rep_name, rep_name, "Other")
  obj$rep_show <- factor(obj$rep_show, levels = c(rep_name, "Other"))
  
  cols_use <- c(rep_colors[rep_name], "Other" = other_col)
  names(cols_use)[1] <- rep_name
  
  p <- scCustomize::DimPlot_scCustom(
    obj,
    reduction    = reduction_use,
    group.by     = "rep_show",
    label        = FALSE,
    repel        = TRUE,
    colors_use   = cols_use,
    pt.size      = pt.size,
    shuffle      = TRUE,
    aspect_ratio = 1
  ) +
    ggtitle(rep_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title_size = title_size) +
    coord_fixed(clip = "off")
  
  add_umap_compass(p, hjust_x = -0.02)
}


#' Highlight one developmental stage against all other cells
#'
#' @param obj A Seurat object.
#' @param stage_col Metadata column containing stage labels.
#' @param stage_name Stage to highlight.
#' @param reduction_use Name of the reduction to plot.
#' @param stage_colors Named character vector of colors for stage labels.
#' @param pt.size Point size.
#' @param other_col Color used for all non-highlighted cells.
#' @param title_size Plot title size.
#' @param compass_anchor_frac Anchor position for the compass arrows.
#' @param compass_hjust_x Horizontal justification for the x-axis compass label.
#' @param compass_hjust_y Vertical justification for the y-axis compass label.
#'
#' @return A ggplot object.
#'
#' @details
#' This version is intended for contexts where stage identity matters and should be
#' emphasized over background cells.
#' The plot includes a compass annotation by default.
#'
#' @examples
#' \dontrun{
#' p <- make_stage_highlight_plot(
#'   obj = Neural_Subset,
#'   stage_col = "stage",
#'   stage_name = "adult",
#'   reduction_use = "neural_ciliated_umap",
#'   stage_colors = c(adult = "#4daf4a", juvenile = "#377eb8")
#' )
#' }
#' 
    ## Input requirements: Seurat object with a stage metadata column.
    ## Use case: stage-specific highlight plots, especially in mixed-stage objects.
make_stage_highlight_plot <- function(obj, stage_col, stage_name, reduction_use, stage_colors,
                                      pt.size = 0.02, other_col = "grey85",
                                      title_size = 16,
                                      compass_anchor_frac = c(0.01, 0.01),
                                      compass_hjust_x = -0.02) {
  
  obj$stage_show <- ifelse(as.character(obj@meta.data[[stage_col]]) == stage_name,
                           stage_name, "Other")
  obj$stage_show <- factor(obj$stage_show, levels = c("Other", stage_name))
  
  cols_use <- c("Other" = other_col, stage_colors[stage_name])
  
  p <- scCustomize::DimPlot_scCustom(
    seurat_object = obj,
    reduction     = reduction_use,
    group.by      = "stage_show",
    label         = FALSE,
    repel         = TRUE,
    colors_use    = cols_use,
    pt.size       = pt.size,
    shuffle       = FALSE,
    order         = stage_name,
    aspect_ratio  = 1
  ) +
    ggtitle(stage_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    coord_fixed(clip = "off") +
    theme(
      plot.title = element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(
    p,
    anchor_frac = compass_anchor_frac,
    hjust_x = compass_hjust_x
  )
}


# ---------------------------------------------------
# Helper: highlight one group in gray
# ---------------------------------------------------
#' Highlight one group in gray while emphasizing the selected group
#'
#' @param obj A Seurat object.
#' @param group_col Metadata column containing the group labels.
#' @param group_name The single group to highlight.
#' @param reduction_use Name of the reduction to plot.
#' @param group_colors Named character vector giving colors for group labels.
#' @param pt.size Point size.
#' @param other_col Color used for all non-highlighted cells.
#' @param title_size Plot title size.
#'
#' @return A ggplot object.
#'
#' @details
#' This is the single-group version of `make_highlight_plot_vector()`.
#' It is useful when one group should be emphasized against a gray background.
#'
#' @examples
#' \dontrun{
#' p <- make_highlight_plot(
#'   obj = Neural_Subset,
#'   group_col = "library_id",
#'   group_name = "lib_01",
#'   reduction_use = "neural_ciliated_umap",
#'   group_colors = c(lib_01 = "#1b9e77", lib_02 = "#d95f02")
#' )
#' }
#' 
## Input requirements: Seurat object with the requested grouping column.
## Use case: highlight one library, sample, or cluster.

make_highlight_plot <- function(
    obj,
    group_col,
    group_name,
    reduction_use,
    group_colors,
    pt.size = 0.02,
    other_col = "grey85",
    title_size = 16
) {
  
  obj$group_show <- ifelse(
    as.character(obj@meta.data[[group_col]]) == group_name,
    group_name,
    "Other"
  )
  obj$group_show <- factor(obj$group_show, levels = c("Other", group_name))
  
  cols_use <- c("Other" = other_col, group_colors[group_name])
  
  p <- scCustomize::DimPlot_scCustom(
    obj,
    reduction    = reduction_use,
    group.by     = "group_show",
    label        = FALSE,
    repel        = TRUE,
    colors_use   = cols_use,
    pt.size      = pt.size,
    shuffle      = FALSE,
    order        = group_name,
    aspect_ratio = 1
  ) +
    ggtitle(group_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    coord_fixed(clip = "off") +
    theme(
      plot.title = element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}
# Highlight plot for a VECTOR not just one level
#' Highlight multiple groups in color while graying out the rest
#'
#' @param obj A Seurat object.
#' @param group_col Metadata column containing the group labels.
#' @param group_names Character vector of groups to highlight.
#' @param reduction_use Name of the reduction to plot.
#' @param group_colors Named character vector of colors for the highlighted groups.
#' @param pt.size Point size.
#' @param other_col Color used for non-highlighted cells.
#' @param title Plot title.
#' @param title_size Plot title size.
#'
#' @return A ggplot object.
#'
#' @details
#' This version is intended for highlighting several groups at once, such as a set of
#' related clusters or libraries.
#'
#' `group_colors` must contain a color for every value in `group_names`.
#'
#' @examples
#' \dontrun{
#' p <- make_highlight_plot_vector(
#'   obj = Neural_Subset,
#'   group_col = "cluster_seq",
#'   group_names = c("1", "3", "7"),
#'   reduction_use = "neural_ciliated_umap",
#'   group_colors = c("1" = "#e41a1c", "3" = "#377eb8", "7" = "#4daf4a")
#' )
#' }
    ## Input requirements: Seurat object, metadata column, group vector, and matching named colors.
    ## Use case: emphasize a subset of clusters or libraries.

make_highlight_plot_vector <- function(
    obj,
    group_col,
    group_names,
    reduction_use,
    group_colors,
    pt.size = 0.02,
    other_col = "grey85",
    title = "Highlighted clusters",
    title_size = 16
) {
  
  group_names <- as.character(group_names)
  
  missing_cols <- setdiff(group_names, names(group_colors))
  if (length(missing_cols) > 0) {
    stop("Missing colors for clusters: ", paste(missing_cols, collapse = ", "))
  }
  
  obj$group_show <- ifelse(
    as.character(obj@meta.data[[group_col]]) %in% group_names,
    as.character(obj@meta.data[[group_col]]),
    "Other"
  )
  
  obj$group_show <- factor(obj$group_show, levels = c("Other", group_names))
  
  cols_use <- c("Other" = other_col, group_colors[group_names])
  
  p <- scCustomize::DimPlot_scCustom(
    seurat_object = obj,
    reduction     = reduction_use,
    group.by      = "group_show",
    label         = FALSE,
    colors_use    = cols_use,
    pt.size       = pt.size,
    shuffle       = FALSE,
    order         = group_names,
    aspect_ratio  = 1
  ) +
    ggtitle(title) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    coord_fixed(clip = "off") +
    theme(
      plot.title = element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}

#' Run SCTransform across a list of Seurat objects
#'
#' @param obj_list A non-empty list of Seurat objects.
#' @param method SCTransform method argument, commonly `"glmGamPoi"`.
#' @param vst.flavor SCTransform vst flavor, commonly `"v2"`.
#' @param variable.features.n Number of variable features to keep.
#' @param vars_to_regress Character vector of metadata columns to regress out.
#' @param return_only_var_genes Logical; whether to keep only variable genes.
#' @param verbose Logical; whether to print progress messages.
#'
#' @return A list of SCTransformed Seurat objects.
#'
#' @details
#' Each object in the list is processed independently.
#' The function does not merge or integrate objects; it only standardizes SCTransform
#' preprocessing across a list.
#'
#' Objects should already contain any regression covariates listed in `vars_to_regress`.
#'
#' @examples
#' \dontrun{
#' obj_list <- list(sample1 = obj1, sample2 = obj2)
#' out_list <- sct_transform_list(obj_list)
#' }
#' 
    ## Input requirements: a named or unnamed list of Seurat objects.
    ## Use case: consistent preprocessing across multiple samples.
sct_transform_list <- function(
    obj_list,
    method = "glmGamPoi",
    vst.flavor = "v2",
    variable.features.n = 10000,
    vars_to_regress = c("percent.mito", "S.Score", "G2M.Score"),
    return_only_var_genes = FALSE,
    verbose = TRUE
) {
  
  if (!is.list(obj_list) || length(obj_list) == 0) {
    stop("obj_list must be a non-empty list of Seurat objects.")
  }
  
  n <- length(obj_list)
  nms <- names(obj_list)
  if (is.null(nms) || any(!nzchar(nms))) {
    nms <- paste0("sample_", seq_len(n))
  }
  
  out <- vector("list", n)
  names(out) <- nms
  
  for (i in seq_len(n)) {
    sid <- nms[i]
    if (isTRUE(verbose)) {
      message(sprintf("[SCTransform] Processing %s (%d/%d)", sid, i, n))
    }
    
    out[[i]] <- Seurat::SCTransform(
      object = obj_list[[i]],
      method = method,
      vst.flavor = vst.flavor,
      variable.features.n = variable.features.n,
      vars.to.regress = vars_to_regress,
      return.only.var.genes = return_only_var_genes,
      verbose = FALSE
    )
  }
  
  out
}

# Highlight plot with halo labels
#' Highlight multiple groups with halo labels on a UMAP plot
#'
#' @param obj A Seurat object.
#' @param group_col Metadata column containing group labels.
#' @param group_names Character vector of groups to highlight.
#' @param reduction_use Name of the reduction to plot.
#' @param group_colors Named character vector of colors for highlighted groups.
#' @param pt.size Point size.
#' @param other_col Color used for non-highlighted cells.
#' @param title Plot title.
#' @param title_size Plot title size.
#' @param halo_fill Background color for the label halo.
#' @param halo_r Radius for the halo background.
#'
#' @return A ggplot object.
#'
#' @details
#' This helper is similar to `make_highlight_plot_vector()` but adds halo labels at the
#' median position of each highlighted group.
#'
#' It is especially useful when the highlighted groups need to be labeled directly
#' on the plot.
#'
#' @examples
#' \dontrun{
#' p <- make_highlight_plot_halo(
#'   obj = Neural_Subset,
#'   group_col = "cluster_seq",
#'   group_names = c("1", "3", "7"),
#'   reduction_use = "neural_ciliated_umap",
#'   group_colors = c("1" = "#e41a1c", "3" = "#377eb8", "7" = "#4daf4a")
#' )
#' }
    ## Input requirements: Seurat object with a reduction and a grouping column.
    ## Use case: highlight a subset of clusters with direct labels.
make_highlight_plot_halo <- function(
    obj,
    group_col,
    group_names,
    reduction_use,
    group_colors,
    pt.size = 0.02,
    other_col = "grey85",
    title = "Highlighted clusters",
    title_size = 16,
    halo_fill = "white",
    halo_r = 0.25
) {
  
  group_names <- as.character(group_names)
  
  missing_cols <- setdiff(group_names, names(group_colors))
  if (length(missing_cols) > 0) {
    stop("Missing colors for clusters: ", paste(missing_cols, collapse = ", "))
  }
  
  obj$group_show <- ifelse(
    as.character(obj@meta.data[[group_col]]) %in% group_names,
    as.character(obj@meta.data[[group_col]]),
    "Other"
  )
  obj$group_show <- factor(obj$group_show, levels = c("Other", group_names))
  
  cols_use <- c("Other" = other_col, group_colors[group_names])
  
  p <- scCustomize::DimPlot_scCustom(
    seurat_object = obj,
    reduction     = reduction_use,
    group.by      = "group_show",
    label         = FALSE,
    repel         = TRUE,
    colors_use    = cols_use,
    pt.size       = pt.size,
    shuffle       = FALSE,
    order         = group_names,
    aspect_ratio  = 1
  )
  
  emb <- Embeddings(obj, reduction = reduction_use)
  emb_df <- as.data.frame(emb)
  emb_df$cluster <- as.character(obj@meta.data[[group_col]])
  emb_df$cell <- rownames(obj@meta.data)
  
  centers <- emb_df[emb_df$cluster %in% group_names, ] |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      x = median(.data[[colnames(emb_df)[1]]], na.rm = TRUE),
      y = median(.data[[colnames(emb_df)[2]]], na.rm = TRUE),
      .groups = "drop"
    )
  
  p <- p +
    shadowtext::geom_shadowtext(
      data = centers,
      aes(x = x, y = y, label = cluster),
      bg.color = halo_fill,
      bg.r = halo_r,
      color = "black",
      fontface = "bold",
      size = 6
    ) +
    ggtitle(title) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    coord_fixed(clip = "off") +
    theme(
      plot.title = element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}

#' Sort cluster labels by numeric component
#'
#' Sort unique cluster labels according to the first numeric component
#' contained in each label.
#'
#' @param x Character vector of cluster labels.
#'
#' @return A character vector of unique cluster labels in numeric order.
#'
#' @details
#' This helper is useful for ordering cluster and subcluster labels for
#' plotting and reporting, including labels such as `"15-1"` and `"15-2"`.
#'
#' @examples
#' sort_cluster_ids_numeric(c("16", "15-2", "14", "15-1"))
#'
sort_cluster_ids_numeric <- function(x) {
  x <- unique(as.character(x))
  x <- x[!is.na(x)]
  n <- suppressWarnings(as.numeric(stringr::str_extract(x, "\\d+")))
  x[order(is.na(n), n, x)]
}

# For plotting the proportion plots

#' Plot group proportions within each cluster
#'
#' @param obj A Seurat object.
#' @param group_col Metadata column containing group labels such as library, stage, or sample.
#' @param cluster_col Metadata column containing cluster labels.
#' @param group_colors Named character vector of fill colors for groups.
#' @param group_order Optional character vector giving the order of groups in the legend.
#' @param title Plot title.
#' @param x_label X-axis label.
#' @param y_label Y-axis label.
#' @param out_file Optional output file path. If provided, the plot is saved with `ggsave()`.
#' @param width Output width in inches.
#' @param height Output height in inches.
#' @param dpi Output resolution.
#'
#' @return A stacked bar plot showing the fraction of each group within each cluster.
#'
#' @details
#' The function counts cells by cluster and group, converts counts to within-cluster
#' proportions, and plots the results as stacked bars.
#'
#' Cluster labels are sorted using `sort_cluster_ids_numeric()`.
#' Group colors must be provided for every group that appears in the plotted data.
#'
#' @examples
#' \dontrun{
#' p <- plot_group_cluster_proportions(
#'   obj = Neural_Subset,
#'   group_col = "library_id",
#'   cluster_col = "neural_ciliated_snn_res.0.2",
#'   group_colors = c(lib_01 = "#1b9e77", lib_02 = "#d95f02")
#' )
#' }
    ## Input requirements: Seurat object plus two metadata columns: one group-like and one cluster-like.
    ## Use case: quantify library or stage contribution per cluster.

plot_group_cluster_proportions <- function(
    obj,
    group_col,
    cluster_col,
    group_colors,
    group_order = NULL,
    title = NULL,
    x_label = "Cluster",
    y_label = "Percent within cluster",
    out_file = NULL,
    width = 12,
    height = 8,
    dpi = 300
) {
  stopifnot(inherits(obj, "Seurat"))
  stopifnot(group_col %in% colnames(obj@meta.data))
  stopifnot(cluster_col %in% colnames(obj@meta.data))
  
  df <- obj@meta.data %>%
    dplyr::select(
      group = dplyr::all_of(group_col),
      cluster = dplyr::all_of(cluster_col)
    ) %>%
    dplyr::filter(!is.na(group), !is.na(cluster)) %>%
    dplyr::mutate(
      group = as.character(group),
      cluster = as.character(cluster)
    ) %>%
    dplyr::count(cluster, group, name = "n") %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
  
  df$cluster <- factor(df$cluster, levels = sort_cluster_ids_numeric(df$cluster))
  
  if (is.null(group_order)) {
    group_order <- unique(df$group)
  } else {
    group_order <- group_order[group_order %in% unique(df$group)]
  }
  
  df$group <- factor(df$group, levels = group_order)
  
  missing_colors <- setdiff(levels(df$group), names(group_colors))
  if (length(missing_colors) > 0) {
    stop("Missing colors for: ", paste(missing_colors, collapse = ", "))
  }
  
  p <- ggplot2::ggplot(df, ggplot2::aes(x = cluster, y = prop, fill = group)) +
    ggplot2::geom_col(width = 0.95, color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      expand = c(0, 0),
      labels = scales::percent_format(accuracy = 1)
    ) +
    ggplot2::scale_x_discrete(
      expand = c(0, 0),
      labels = function(x) stringr::str_replace(x, "^.*_", "")
    ) +
    ggplot2::labs(
      title = title,
      x = x_label,
      y = y_label,
      fill = NULL
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(size = 20, hjust = 0.5),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 13),
      axis.text.y = ggplot2::element_text(size = 13),
      axis.title.x = ggplot2::element_text(size = 16),
      axis.title.y = ggplot2::element_text(size = 16),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 13),
      legend.key.size = grid::unit(1, "lines"),
      legend.box = "vertical"
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(nrow = 1, byrow = TRUE)
    )
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(
      filename = out_file,
      plot = p,
      width = width,
      height = height,
      dpi = dpi,
      bg = "white"
    )
  }
  
  p
}

#' Process a differential expression table for downstream reporting
#'
#' @param deg_df A data frame returned by `Seurat::FindAllMarkers()` or a similar
#'   differential expression table. It must contain at least `gene`, `pct.1`,
#'   `pct.2`, `p_val`, `avg_log2FC`, and `p_val_adj`.
#' @param ann_df A gene annotation data frame with a `gene` column and any extra
#'   annotation fields you want joined onto `deg_df`.
#'
#' @return A data frame with annotation columns joined in, hyphenated genes
#'   normalized to underscores, two derived columns added (`pct_diff` and
#'   `pct_ratio`), and columns reordered for easier inspection.
#'
#' @details
#' `gene` names are normalized by replacing hyphens with underscores before the
#' join. Duplicate `.x` / `.y` columns from the join are cleaned up after the merge.
#' `pct_ratio` is set to `Inf` when `pct.2` is zero.
#'
#' @examples
#' deg_df <- data.frame(
#'   gene = c("gene-1", "gene-2"),
#'   p_val = c(1e-5, 2e-4),
#'   avg_log2FC = c(1.2, -0.8),
#'   pct.1 = c(0.7, 0.4),
#'   pct.2 = c(0.2, 0.0),
#'   p_val_adj = c(1e-4, 2e-3),
#'   cluster = c("0", "1"),
#'   stringsAsFactors = FALSE
#' )
#'
#' ann_df <- data.frame(
#'   gene = c("gene_1", "gene_2"),
#'   Length = c(1000, 850),
#'   Pfam_annotation = c("domain_a", "domain_b"),
#'   stringsAsFactors = FALSE
#' )
#'
#' process_deg_table(deg_df, ann_df)
process_deg_table <- function(deg_df, ann_df) {
  deg_df$gene <- stringr::str_replace_all(deg_df$gene, "-", "_")
  ann_df2 <- ann_df
  ann_df2$gene <- stringr::str_replace_all(ann_df2$gene, "-", "_")
  
  deg_df <- deg_df %>%
    dplyr::left_join(ann_df2, by = "gene") %>%
    dplyr::mutate(
      pct_diff  = pct.1 - pct.2,
      pct_ratio = ifelse(pct.2 == 0, Inf, pct.1 / pct.2)
    ) %>%
    dplyr::select(-dplyr::ends_with(".y")) %>%
    dplyr::rename_with(~ sub("\\.x$", "", .x), dplyr::ends_with(".x"))
  
  desired_order <- c(
    "p_val", "avg_log2FC", "pct.1", "pct.2",
    "pct_diff", "pct_ratio", "p_val_adj",
    "cluster", "gene"
  )
  
  remaining <- setdiff(colnames(deg_df), desired_order)
  deg_df[, c(desired_order, remaining), drop = FALSE]
}

#' Write a DEG table to an Excel workbook grouped by cluster
#'
#' @param df A differential expression table that contains a `cluster` column.
#' @param out_path Output path for the `.xlsx` workbook.
#' @param sheet_prefix Prefix used for sheet names.
#'
#' @return Invisibly returns `NULL` after writing the workbook to disk.
#'
#' @details
#' The function writes one `ALL` sheet containing the full table, then one sheet
#' per cluster. Sheet names are sanitized for Excel compatibility and truncated
#' to 31 characters to satisfy Excel's worksheet name limit.
#'
#' Clusters are ordered with `sort_cluster_ids_numeric()`.
#'
#' @examples
#' \dontrun{
#' write_deg_workbook_by_cluster(
#'   df = deg_out,
#'   out_path = "cathepsin_deg.xlsx",
#'   sheet_prefix = "cathepsin"
#' )
#' }
write_deg_workbook_by_cluster <- function(df, out_path, sheet_prefix = "") {
  wb <- openxlsx::createWorkbook()
  
  # ALL sheet
  openxlsx::addWorksheet(wb, paste0(sheet_prefix, "_ALL"))
  openxlsx::writeData(wb, paste0(sheet_prefix, "_ALL"), df)
  
  clusters <- sort_cluster_ids_numeric(df$cluster)
  
  for (cl in clusters) {
    sub <- df[df$cluster == cl, , drop = FALSE]
    if (nrow(sub) == 0) next
    
    sheet_name <- paste0(sheet_prefix, "_", cl)
    sheet_name <- gsub("[:\\\\/?*\\[\\]]", "_", sheet_name)
    sheet_name <- substr(sheet_name, 1, 31)
    
    openxlsx::addWorksheet(wb, sheet_name)
    openxlsx::writeData(wb, sheet_name, sub)
  }
  
  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  invisible(NULL)
}

#' Run a DE pipeline and standardize the output table
#'
#' @param obj A Seurat object.
#' @param ann_df A gene annotation data frame passed to `process_deg_table()`.
#' @param logfc.threshold Passed to `Seurat::FindAllMarkers()`.
#' @param min.pct Minimum percentage expression threshold passed to
#'   `Seurat::FindAllMarkers()`.
#'
#' @return A processed differential expression table with annotation columns and
#'   derived summary fields.
#'
#' @details
#' This is a convenience wrapper around `Seurat::FindAllMarkers()` followed by
#' `process_deg_table()`. It always uses the RNA assay and requests only positive
#' markers.
#'
#' @examples
#' \dontrun{
#' deg_tbl <- run_deg_pipeline(
#'   obj = Neural_Subset,
#'   ann_df = ann_df,
#'   logfc.threshold = 0.25,
#'   min.pct = 0.1
#' )
#' }
run_deg_pipeline <- function(obj, ann_df, logfc.threshold, min.pct = 0) {
  Seurat::FindAllMarkers(
    object = obj,
    assay = "RNA",
    only.pos = TRUE,
    logfc.threshold = logfc.threshold,
    min.pct = min.pct
  ) %>%
    process_deg_table(ann_df)
}

# Internal helper: select available columns without failing on missing columns
keep_cols_safe <- function(df, desired_order) {
  keep <- intersect(desired_order, colnames(df))
  df[, keep, drop = FALSE]
}

#' Create a ranked wide-format DEG summary
#'
#' Convert differential expression results into a compact wide-format summary
#' with the strongest cluster association listed first for each DEG.
#'
#' @param df A data frame containing DEG results. Required columns include
#'   `DEG_ID`, `gene_export`, `cluster`, `pct.1`, `p_val`, and `avg_log2FC`.
#'
#' @return A data frame with one row per `DEG_ID`. The best-ranked cluster and
#'   associated statistics are stored in summary columns, followed by additional
#'   cluster-specific columns (`cluster_1`, `pct.1_1`, `p_val_1`, etc.).
#'
#' @details
#' Results are ranked within each `DEG_ID` using decreasing `pct.1`, increasing
#' `p_val`, decreasing `avg_log2FC`, and then `cluster`. The resulting table is
#' intended for a compact workbook sheet where multiple cluster results for the
#' same DEG are presented horizontally.
#'
#' @examples
#' \dontrun{
#' ranked <- make_ranked_wide(exclusive_hits)
#' }
#'
make_ranked_wide <- function(df) {
  if (nrow(df) == 0) return(tibble::tibble())
  
  df <- df %>%
    arrange(DEG_ID, desc(pct.1), p_val, desc(avg_log2FC), cluster)
  
  split_df <- split(df, df$DEG_ID)
  
  purrr::map_dfr(split_df, function(x) {
    x <- x %>%
      arrange(desc(pct.1), p_val, desc(avg_log2FC), cluster)

    out <- tibble::tibble(
      DEG_ID = x$DEG_ID[1],
      gene = stringr::str_replace_all(x$gene_export[1], "-", "_"),
      best_cluster = x$cluster[1],
      best_pct.1 = x$pct.1[1],
      best_p_val = x$p_val[1],
      best_avg_log2FC = x$avg_log2FC[1],
      n_clusters = nrow(x),
      clusters_ranked = paste(x$cluster, collapse = ", ")
    )
    
    for (i in seq_len(nrow(x))) {
      out[[paste0("cluster_", i)]] <- x$cluster[i]
      out[[paste0("pct.1_", i)]] <- x$pct.1[i]
      out[[paste0("p_val_", i)]] <- x$p_val[i]
      out[[paste0("avg_log2FC_", i)]] <- x$avg_log2FC[i]
    }
    
    out
  })
}

#' Create a long-format DEG results table
#'
#' Prepare differential expression results as a detailed long-format table
#' for reporting.
#'
#' @param df A data frame containing DEG results, including `DEG_ID`,
#'   `gene_export`, `cluster`, `pct.1`, `p_val`, and `avg_log2FC`.
#' @param col_order Character vector specifying the columns to retain and their
#'   desired order.
#'
#' @return A data frame containing one row per DEG-cluster result, with gene
#'   identifiers normalized from hyphens to underscores.
#'
#' @details
#' Rows are ordered by `DEG_ID`, decreasing `pct.1`, increasing `p_val`,
#' decreasing `avg_log2FC`, and `cluster`. Columns that are not present in the
#' input are silently omitted using `keep_cols_safe()`.
#'
#' This helper is intended for the detailed long-format workbook sheet,
#' complementary to the compact output from `make_ranked_wide()`.
#'
#' @examples
#' \dontrun{
#' long_tbl <- make_long_sheet(
#'   exclusive_hits,
#'   c("p_val", "avg_log2FC", "pct.1", "pct.2", "cluster", "gene")
#' )
#' }
#'

make_long_sheet <- function(df, col_order) {
  if (nrow(df) == 0) return(tibble::tibble())
  
  df %>%
    arrange(DEG_ID, desc(pct.1), p_val, desc(avg_log2FC), cluster) %>%
    mutate(gene = str_replace_all(gene_export, "-", "_")) %>%
    keep_cols_safe(col_order)
}

#' Create an Excel report for selected genes and DEG results
#'
#' Match a selected gene list to exclusive and inclusive differential
#' expression results and write a multi-sheet Excel report.
#'
#' @param selected_df Data frame containing the selected genes. Must contain
#'   `primer pair #` and `gene` columns.
#' @param exclusive_df Differential expression results from the exclusive DEG
#'   analysis. Must contain a `gene` column.
#' @param inclusive_df Differential expression results from the inclusive DEG
#'   analysis. Must contain a `gene` column.
#' @param out_xlsx Output path for the Excel workbook.
#'
#' @return Invisibly returns a list containing the generated best-hit,
#'   ranked-wide, and long-format tables for exclusive and inclusive results.
#'
#' @details
#' Selected genes are matched to DEG results after normalizing gene identifiers
#' by replacing underscores with hyphens for matching.
#'
#' Exclusive DEG matches are preferred. For each selected gene with an exclusive
#' match, the best hit is chosen using decreasing `pct.1`, increasing `p_val`,
#' decreasing `avg_log2FC`, and then `cluster`.
#'
#' Selected genes without an exclusive match are then evaluated against the
#' inclusive DEG results as a fallback.
#'
#' The workbook contains best-hit, ranked-wide, and long-format sheets for the
#' exclusive results, the inclusive fallback results, and the complete set of
#' selected genes with inclusive hits.
#'
#' @examples
#' \dontrun{
#' make_selected_deg_report(
#'   selected_df = Selected_DEGs,
#'   exclusive_df = exclusive_deg,
#'   inclusive_df = inclusive_deg,
#'   out_xlsx = "selected_deg_report.xlsx"
#' )
#' }
#'

make_selected_deg_report <- function(selected_df, exclusive_df, inclusive_df, out_xlsx) {
  selected <- selected_df %>%
    transmute(
      DEG_ID = `primer pair #`,
      gene_export = gene,
      gene_match = str_replace_all(gene, "_", "-")
    )
  
  exclusive <- exclusive_df %>%
    mutate(gene_match = str_replace_all(gene, "_", "-"))
  
  inclusive <- inclusive_df %>%
    mutate(gene_match = str_replace_all(gene, "_", "-"))
  
  exclusive_hits <- selected %>%
    left_join(exclusive, by = "gene_match") %>%
    filter(!is.na(cluster))
  
  exclusive_best <- exclusive_hits %>%
    group_by(DEG_ID) %>%
    arrange(desc(pct.1), p_val, desc(avg_log2FC), cluster, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(gene = str_replace_all(gene_export, "-", "_")) %>%
    keep_cols_safe(c(
      "p_val", "avg_log2FC", "pct.1", "pct.2", "pct_diff", "pct_ratio", "p_val_adj",
      "cluster", "DEG_ID", "gene",
      "Length", "Transspliced", "NoTransDecoderORF",
      "Pfam_annotation", "Hsap_homologs", "Mmus_homologs",
      "Dmel_homologs", "Celegans_homologs", "Smed_homologs", "RNA"
    ))
  
  exclusive_wide <- make_ranked_wide(exclusive_hits)
  exclusive_long <- make_long_sheet(exclusive_hits, c(
    "p_val", "avg_log2FC", "pct.1", "pct.2", "pct_diff", "pct_ratio", "p_val_adj",
    "cluster", "DEG_ID", "gene",
    "Length", "Transspliced", "NoTransDecoderORF",
    "Pfam_annotation", "Hsap_homologs", "Mmus_homologs",
    "Dmel_homologs", "Celegans_homologs", "Smed_homologs", "RNA"
  ))
  
  remaining_selected <- selected %>%
    anti_join(exclusive_hits %>% distinct(DEG_ID), by = "DEG_ID")
  
  inclusive_hits <- remaining_selected %>%
    left_join(inclusive, by = "gene_match") %>%
    filter(!is.na(cluster))
  
  inclusive_best <- inclusive_hits %>%
    group_by(DEG_ID) %>%
    arrange(desc(pct.1), p_val, desc(avg_log2FC), cluster, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(gene = str_replace_all(gene_export, "-", "_")) %>%
    keep_cols_safe(c(
      "p_val", "avg_log2FC", "pct.1", "pct.2", "pct_diff", "pct_ratio", "p_val_adj",
      "cluster", "DEG_ID", "gene",
      "Length", "Transspliced", "NoTransDecoderORF",
      "Pfam_annotation", "Hsap_homologs", "Mmus_homologs",
      "Dmel_homologs", "Celegans_homologs", "Smed_homologs", "RNA"
    ))
  
  inclusive_wide <- make_ranked_wide(inclusive_hits)
  
  all_selected_long <- selected %>%
    left_join(inclusive, by = "gene_match") %>%
    filter(!is.na(cluster)) %>%
    mutate(gene = str_replace_all(gene_export, "-", "_")) %>%
    arrange(DEG_ID, desc(pct.1), p_val, desc(avg_log2FC), cluster) %>%
    keep_cols_safe(c(
      "p_val", "avg_log2FC", "pct.1", "pct.2", "pct_diff", "pct_ratio", "p_val_adj",
      "cluster", "DEG_ID", "gene",
      "Length", "Transspliced", "NoTransDecoderORF",
      "Pfam_annotation", "Hsap_homologs", "Mmus_homologs",
      "Dmel_homologs", "Celegans_homologs", "Smed_homologs", "RNA"
    ))
  
  wb <- createWorkbook()
  
  addWorksheet(wb, "Exclusive_Best")
  writeData(wb, "Exclusive_Best", exclusive_best)
  
  addWorksheet(wb, "Exclusive_All_Ranked")
  writeData(wb, "Exclusive_All_Ranked", exclusive_wide)
  
  addWorksheet(wb, "Exclusive_All_Long")
  writeData(wb, "Exclusive_All_Long", exclusive_long)
  
  addWorksheet(wb, "Inclusive_Fallback_Best")
  writeData(wb, "Inclusive_Fallback_Best", inclusive_best)
  
  addWorksheet(wb, "Inclusive_Fallback_All_Ranked")
  writeData(wb, "Inclusive_Fallback_All_Ranked", inclusive_wide)
  
  addWorksheet(wb, "All_Selected_Long")
  writeData(wb, "All_Selected_Long", all_selected_long)
  
  saveWorkbook(wb, out_xlsx, overwrite = TRUE)
  
  invisible(list(
    exclusive_best = exclusive_best,
    exclusive_wide = exclusive_wide,
    exclusive_long = exclusive_long,
    inclusive_best = inclusive_best,
    inclusive_wide = inclusive_wide,
    all_selected_long = all_selected_long
  ))
}

#' Summarize module scores by cluster for a single-stage Seurat object
#'
#' Calculate cluster-level module score summaries and write them to CSV files.
#'
#' @param obj A Seurat object containing module score columns in its metadata.
#' @param cluster_col Name of the metadata column containing cluster labels.
#' @param module_file Path to a CSV file containing the module names to summarize.
#' @param out_dir Directory where summary CSV files will be written.
#' @param out_prefix Prefix used for the output file names.
#' @param score_cutoff Minimum module score used to calculate the fraction of
#'   cells above the threshold. Defaults to `0`.
#' @param module_col Name of the column in `module_file` containing module names.
#'   Defaults to `"module"`.
#'
#' @return Invisibly returns a list containing the module names found in the
#'   Seurat object, the mean module score by cluster, the fraction of cells above
#'   the score cutoff by cluster, and the long-format module score table.
#'
#' @details
#' The module list is read from `module_file`, and only module columns that are
#' present in the Seurat object's metadata are used.
#'
#' Three CSV files are written: mean module scores by cluster, the fraction of
#' cells above `score_cutoff` by cluster, and a long-format table of module scores.
#'
#' @examples
#' \dontrun{
#' summarize_module_scores_single_stage(
#'   obj = Reproductive_System_Subset,
#'   cluster_col = "sct_reproductive_snn_res.0.1",
#'   module_file = "Repo_Modules_periods.csv",
#'   out_dir = "module_summaries",
#'   out_prefix = "reproductive",
#'   score_cutoff = 0
#' )
#' }
#'
summarize_module_scores_single_stage <- function(
    obj,
    cluster_col,
    module_file,
    out_dir,
    out_prefix,
    score_cutoff = 0,
    module_col = "module"
) {
  stopifnot(cluster_col %in% colnames(obj@meta.data))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  module_tbl <- read_csv(module_file, show_col_types = FALSE)
  
  if (!module_col %in% colnames(module_tbl)) {
    stop(
      "Column '", module_col, "' was not found in module_file. ",
      "Available columns are: ", paste(colnames(module_tbl), collapse = ", ")
    )
  }

  modules_to_use <- module_tbl[[module_col]] |>
    as.character() |>
    trimws()
  
  modules_to_use <- modules_to_use[!is.na(modules_to_use) & modules_to_use != ""]
  
  modules_present <- intersect(modules_to_use, colnames(obj@meta.data))
  
  if (length(modules_present) == 0) {
    stop(
      "No module columns from the spreadsheet were found in [obj@meta.data](mailto:obj@meta.data). ",
      "Check that the module names in the CSV exactly match the module score column names."
    )
  }
  
  meta_df <- (obj@meta.data) %>%
    mutate(cluster = as.character(.data[[cluster_col]]))
  
  mean_module_by_cluster <- meta_df %>%
    group_by(cluster) %>%
    summarise(
      across(all_of(modules_present), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    arrange(cluster)
  
  write_csv(
    mean_module_by_cluster,
    file.path(out_dir, paste0(out_prefix, "_Mean_Module_Score_By_Cluster.csv"))
  )
  
  pct_module_by_cluster <- meta_df %>%
    group_by(cluster) %>%
    summarise(
      across(all_of(modules_present), ~ mean(.x > score_cutoff, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    arrange(cluster)
  
  write_csv(
    pct_module_by_cluster,
    file.path(
      out_dir,
      paste0(
        out_prefix,
        "_Pct_Cells_Above_",
        score_cutoff,
        "_By_Cluster.csv"))
    )
  
  module_scores_long <- meta_df %>%
    select(cluster, all_of(modules_present)) %>%
    tidyr::pivot_longer(
      cols = all_of(modules_present),
      names_to = "module",
      values_to = "module_score"
    )
  
  write_csv(
    module_scores_long,
    file.path(out_dir, paste0(out_prefix, "_Module_Scores_Long.csv"))
  )
  
  invisible(list(
    modules_present = modules_present,
    mean_module_by_cluster = mean_module_by_cluster,
    pct_module_by_cluster = pct_module_by_cluster,
    module_scores_long = module_scores_long
  ))
}

#' Create a formatted single-gene feature plot
#'
#' Generate a standardized scCustomize feature plot for one gene.
#'
#' @param srt A Seurat object.
#' @param gene_dash Gene identifier to plot. It must be present in the default
#'   assay of `srt`.
#' @param gene_title Title to display above the plot.
#' @param reduction Name of the dimensionality reduction to use.
#'
#' @return A `ggplot2` object containing the formatted feature plot. Returns
#'   `NULL` when `gene_dash` is not present in the default assay.
#'
#' @details
#' The helper uses `scCustomize::FeaturePlot_scCustom()` with cells ordered by
#' feature expression, a fixed aspect ratio, no labels, and the standard
#' `theme_no_axes` formatting used elsewhere in the helper file.
#'
#' @examples
#' \dontrun{
#' p <- make_feature_plot(
#'   srt = Neural_Subset,
#'   gene_dash = "myoD",
#'   gene_title = "myoD",
#'   reduction = "umap"
#' )
#' }
#'
make_feature_plot <- function(srt, gene_dash, gene_title, reduction) {
  
  assay <- DefaultAssay(srt)
  
  if (!gene_dash %in% rownames(srt[[assay]])) {
    message(
      "Skipping missing gene: ",
      gene_title,
      " (",
      gene_dash,
      ") in assay ",
      assay
    )
    return(NULL)
  }
  
  p <- FeaturePlot_scCustom(
    seurat_object = srt,
    features = gene_dash,
    reduction = reduction,
    order = TRUE,
    pt.size = 0.02,
    aspect_ratio = 1,
    label = FALSE)[[1]] +
    ggplot2::ggtitle(gene_title) +
    theme_no_axes +
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(0.9, "npc"),
        barwidth  = grid::unit(0.02, "npc"))) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.text = ggplot2::element_text(size = 10)
    )
  
  p
}

#' Create a formatted module score feature plot
#'
#' Generate a standardized feature plot for a module score stored in Seurat metadata.
#'
#' @param srt A Seurat object containing the module score in its metadata.
#' @param module Name of the module score metadata column to plot.
#' @param reduction Name of the dimensionality reduction to use.
#'   Defaults to `"sct_reproductive_umap"`.
#'
#' @return A `ggplot2` object containing the formatted module score plot.
#'   Returns `NULL` when `module` is not present in the Seurat metadata.
#'
#' @details
#' Module names containing periods are displayed with spaces in the plot title.
#' The helper uses `scCustomize::FeaturePlot_scCustom()` with `na_cutoff = 0.25`,
#' expression ordering, a fixed aspect ratio, and the standard feature-plot
#' formatting used elsewhere in the helper file.
#'
#' @examples
#' \dontrun{
#' p <- make_module_plot(
#'   srt = Reproductive_System_Subset,
#'   module = "Cement.Gland",
#'   reduction = "sct_reproductive_umap"
#' )
#' }
#'
make_module_plot <- function(
    srt,
    module,
    reduction,
    na_cutoff = 0.25) {
  
  # Check that module score exists in metadata
  if (!module %in% colnames(srt[[]])) {
    warning(
      paste0(
        "Skipping missing module score: ", module,
        " not found in Seurat metadata."
      )
    )
    return(NULL)
  }
  
  module_title <- gsub("\\.", " ", module)
  
  p <- scCustomize::FeaturePlot_scCustom(
    seurat_object = srt,
    features = module,
    reduction = reduction,
    order = TRUE,
    pt.size = 0.02,
    aspect_ratio = 1,
    label = FALSE,
    na_cutoff = na_cutoff
  ) +
    ggplot2::ggtitle(module_title) +
    theme_no_axes +
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(0.9, "npc"),
        barwidth = grid::unit(0.02, "npc")
      )
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14),
      legend.position = "right",
      plot.background = ggplot2::element_rect(
        fill = "white",
        color = NA
      ),
      legend.text = ggplot2::element_text(size = 10)
    )
  
  return(p)
}

#' Create a ranked wide-format table for selected TF DEG results
#'
#' Prepare selected transcription factor DEG matches as a ranked table while
#' retaining the selected TF identifiers and annotations.
#'
#' @param df A data frame containing selected TF DEG matches. Expected columns
#'   include `gene_match`, `Smed_contig`, `Label`, `Mlig_contig`, `cluster`,
#'   `pct.1`, `p_val`, and `avg_log2FC`, along with any annotation columns
#'   retained by the helper.
#'
#' @return A data frame containing the selected TF identifiers, a within-gene
#'   rank, DEG statistics, and available annotation columns.
#'
#' @details
#' Results are ordered within each `gene_match` by decreasing `pct.1`,
#' increasing `p_val`, decreasing `avg_log2FC`, and then `cluster`.
#' The `Rank` column records the position of each cluster-level result within
#' each selected TF.
#'
#' @examples
#' \dontrun{
#' tf_ranked <- make_tf_ranked_table(exclusive_hits)
#' }
#'
make_tf_ranked_table <- function(df) {
  
  df %>%
    arrange(
      gene_match,
      desc(pct.1),
      p_val,
      desc(avg_log2FC),
      cluster
    ) %>%
    group_by(gene_match) %>%
    mutate(Rank = row_number()) %>%
    ungroup() %>%
    keep_cols_safe(c(
      "Smed_contig",
      "Label",
      "Mlig_contig",
      "Rank",
      "cluster",
      "p_val",
      "avg_log2FC",
      "pct.1",
      "pct.2",
      "pct_diff",
      "pct_ratio",
      "p_val_adj",
      "Length",
      "Transspliced",
      "NoTransDecoderORF",
      "Pfam_annotation",
      "Hsap_homologs",
      "Mmus_homologs",
      "Dmel_homologs",
      "Celegans_homologs",
      "Smed_homologs",
      "RNA"
    ))
}

#' Create a long-format table for selected TF DEG results
#'
#' Prepare selected transcription factor DEG matches as a detailed long-format
#' table while retaining the selected TF identifiers.
#'
#' @param df A data frame containing selected TF DEG matches.
#' @param desired_cols Character vector specifying additional DEG and annotation
#'   columns to retain and their desired order.
#'
#' @return A data frame containing `Smed_contig`, `Label`, `Mlig_contig`, and
#'   the requested additional columns.
#'
#' @details
#' Rows are ordered by `gene_match`, decreasing `pct.1`, increasing `p_val`,
#' decreasing `avg_log2FC`, and then `cluster`. Available columns are selected
#' using `keep_cols_safe()`.
#'
#' This helper provides the detailed long-format counterpart to
#' `make_tf_ranked_wide()`.
#'
#' @examples
#' \dontrun{
#' tf_long <- make_tf_long_sheet(
#'   exclusive_hits,
#'   c("p_val", "avg_log2FC", "pct.1", "pct.2", "cluster")
#' )
#' }
#'
make_tf_long_sheet <- function(df, desired_cols) {
  
  df %>%
    arrange(
      gene_match,
      desc(pct.1),
      p_val,
      desc(avg_log2FC),
      cluster
    ) %>%
    keep_cols_safe(unique(c(
      "Smed_contig",
      "Label",
      "Mlig_contig",
      desired_cols
    )))
}
#' Create an Excel report linking selected TFs to DEG results
#'
#' Match selected transcription factors to exclusive and inclusive DEG results
#' and write a multi-sheet Excel workbook.
#'
#' @param selected_df Data frame containing the selected TF list. Must contain
#'   `Mlig_contig`, `Label`, and the column specified by `smed_col`.
#' @param exclusive_df Differential expression results from the exclusive DEG
#'   analysis. Must contain a `gene` column.
#' @param inclusive_df Differential expression results from the inclusive DEG
#'   analysis. Must contain a `gene` column.
#' @param out_xlsx Output path for the Excel workbook.
#' @param smed_col Name of the column in `selected_df` containing the Smed
#'   identifier. Defaults to `"Smed_contig"`.
#'
#' @return Invisibly returns a list containing the generated exclusive and
#' inclusive best-hit, ranked, and long-format tables.
#'
#' @details
#' `Mlig_contig` is used as the selected TF matching identifier. Gene identifiers
#' are normalized by replacing underscores with hyphens before matching against
#' the DEG tables.
#'
#' Exclusive DEG matches are preferred. For each selected TF with an exclusive
#' match, the strongest cluster-level hit is selected using decreasing `pct.1`,
#' increasing `p_val`, decreasing `avg_log2FC`, and then `cluster`.
#'
#' Selected TFs without an exclusive match are then matched against the inclusive
#' DEG results as a fallback.
#'
#' The resulting workbook contains best-hit, ranked, and long-format sheets for
#' the exclusive results, the inclusive fallback results, and all selected TFs
#' represented in the inclusive DEG results.
#'
#' @examples
#' \dontrun{
#' make_selected_tf_report(
#'   selected_df = Selected_TFs,
#'   exclusive_df = exclusive_deg,
#'   inclusive_df = inclusive_deg,
#'   out_xlsx = "selected_tf_deg_report.xlsx",
#'   smed_col = "Smed_contig"
#' )
#' }
#'
make_selected_tf_report <- function(
    selected_df,
    exclusive_df,
    inclusive_df,
    out_xlsx,
    smed_col = "Smed_contig") {
  
  selected <- selected_df %>%
    transmute(
      Smed_contig = as.character(.data[[smed_col]]),
      Label = as.character(Label),
      Mlig_contig = as.character(Mlig_contig)
    ) %>%
    filter(
      !is.na(Mlig_contig),
      Mlig_contig != ""
    ) %>%
    mutate(
      gene_match = str_replace_all(Mlig_contig, "_", "-")
    )
  
  
  # ----------------------------------------------------------
  # 2. Standardize DEG tables
  # ----------------------------------------------------------
  
  stopifnot("gene" %in% colnames(exclusive_df))
  stopifnot("gene" %in% colnames(inclusive_df))
  
  exclusive <- exclusive_df %>%
    mutate(
      gene_match = str_replace_all(as.character(gene), "_", "-")
    )
  
  inclusive <- inclusive_df %>%
    mutate(
      gene_match = str_replace_all(as.character(gene), "_", "-")
    )
  
  
  # ----------------------------------------------------------
  # 3. Exclusive DEG matches
  # ----------------------------------------------------------
  
  exclusive_hits <- selected %>%
    left_join(
      exclusive,
      by = "gene_match",
      relationship = "many-to-many"
    ) %>%
    filter(!is.na(cluster))
  
  # ----------------------------------------------------------
  # 4. Best exclusive hit per selected Mlig_contig
  # ----------------------------------------------------------
  
  exclusive_best <- exclusive_hits %>%
    group_by(gene_match) %>%
    arrange(
      desc(pct.1),
      p_val,
      desc(avg_log2FC),
      cluster,
      .by_group = TRUE
    ) %>%
    slice(1) %>%
    ungroup() %>%
    keep_cols_safe(c(
      "Smed_contig",
      "Label",
      "Mlig_contig",
      "p_val",
      "avg_log2FC",
      "pct.1",
      "pct.2",
      "pct_diff",
      "pct_ratio",
      "p_val_adj",
      "cluster",
      "Length",
      "Transspliced",
      "NoTransDecoderORF",
      "Pfam_annotation",
      "Hsap_homologs",
      "Mmus_homologs",
      "Dmel_homologs",
      "Celegans_homologs",
      "Smed_homologs",
      "RNA"
    ))
  
  
  # ----------------------------------------------------------
  # 5. All exclusive hits
  # ----------------------------------------------------------
  exclusive_wide <- make_tf_ranked_wide(exclusive_hits)
  
  exclusive_long <- make_tf_long_sheet(
    exclusive_hits,
    c(
      "p_val",
      "avg_log2FC",
      "pct.1",
      "pct.2",
      "pct_diff",
      "pct_ratio",
      "p_val_adj",
      "cluster",
      "Length",
      "Transspliced",
      "NoTransDecoderORF",
      "Pfam_annotation",
      "Hsap_homologs",
      "Mmus_homologs",
      "Dmel_homologs",
      "Celegans_homologs",
      "Smed_homologs",
      "RNA"
    )
  )
  
  
  # ----------------------------------------------------------
  # 6. Selected TFs with no exclusive hit
  # ----------------------------------------------------------
  
  remaining_selected <- selected %>%
    anti_join(
      exclusive_hits %>%
        distinct(gene_match),
      by = "gene_match"
    )
  
  
  # ----------------------------------------------------------
  # 7. Inclusive fallback
  # ----------------------------------------------------------
  
  inclusive_hits <- remaining_selected %>%
    left_join(
      inclusive,
      by = "gene_match",
      relationship = "many-to-many"
    ) %>%
    filter(!is.na(cluster))
  
  
  # ----------------------------------------------------------
  # 8. Best inclusive fallback hit
  # ----------------------------------------------------------
  
  inclusive_best <- inclusive_hits %>%
    group_by(gene_match) %>%
    arrange(
      desc(pct.1),
      p_val,
      desc(avg_log2FC),
      cluster,
      .by_group = TRUE
    ) %>%
    slice(1) %>%
    ungroup() %>%
    keep_cols_safe(c(
      "Smed_contig",
      "Label",
      "Mlig_contig",
      "p_val",
      "avg_log2FC",
      "pct.1",
      "pct.2",
      "pct_diff",
      "pct_ratio",
      "p_val_adj",
      "cluster",
      "Length",
      "Transspliced",
      "NoTransDecoderORF",
      "Pfam_annotation",
      "Hsap_homologs",
      "Mmus_homologs",
      "Dmel_homologs",
      "Celegans_homologs",
      "Smed_homologs",
      "RNA"
    ))
  
  
  # ----------------------------------------------------------
  # 9. All inclusive fallback hits
  # ----------------------------------------------------------
  
  inclusive_wide <- make_tf_ranked_wide(inclusive_hits)
  
  
  # ----------------------------------------------------------
  # 10. All selected TFs with inclusive DEG hits
  # ----------------------------------------------------------
  
  all_selected_long <- selected %>%
    left_join(
      inclusive,
      by = "gene_match",
      relationship = "many-to-many"
    ) %>%
    filter(!is.na(cluster)) %>%
    arrange(
      gene_match,
      desc(pct.1),
      p_val,
      desc(avg_log2FC),
      cluster
    ) %>%
    keep_cols_safe(c(
      "Smed_contig",
      "Label",
      "Mlig_contig",
      "p_val",
      "avg_log2FC",
      "pct.1",
      "pct.2",
      "pct_diff",
      "pct_ratio",
      "p_val_adj",
      "cluster",
      "Length",
      "Transspliced",
      "NoTransDecoderORF",
      "Pfam_annotation",
      "Hsap_homologs",
      "Mmus_homologs",
      "Dmel_homologs",
      "Celegans_homologs",
      "Smed_homologs",
      "RNA"
    ))
  
  
  # ----------------------------------------------------------
  # 11. Write workbook
  # ----------------------------------------------------------
  
  wb <- createWorkbook()
  
  addWorksheet(wb, "Exclusive_Best")
  writeData(wb, "Exclusive_Best", exclusive_best)
  
  addWorksheet(wb, "Exclusive_All_Ranked")
  writeData(wb, "Exclusive_All_Ranked", exclusive_wide)
  
  addWorksheet(wb, "Exclusive_All_Long")
  writeData(wb, "Exclusive_All_Long", exclusive_long)
  
  addWorksheet(wb, "Inclusive_Fallback_Best")
  writeData(wb, "Inclusive_Fallback_Best", inclusive_best)
  
  addWorksheet(wb, "Inclusive_Fallback_All_Ranked")
  writeData(wb, "Inclusive_Fallback_All_Ranked", inclusive_wide)
  
  addWorksheet(wb, "All_Selected_Long")
  writeData(wb, "All_Selected_Long", all_selected_long)
  
  saveWorkbook(
    wb,
    out_xlsx,
    overwrite = TRUE
  )
  
  message(
    "Report written to: ",
    normalizePath(out_xlsx, mustWork = FALSE)
  )
  
  invisible(list(
    exclusive_best = exclusive_best,
    exclusive_wide = exclusive_wide,
    exclusive_long = exclusive_long,
    inclusive_best = inclusive_best,
    inclusive_wide = inclusive_wide,
    all_selected_long = all_selected_long
  ))
}

# For plotting module scores split by stage

#' Plot a module score across split groups on a Seurat embedding
#'
#' @param srt A Seurat object containing the module score in metadata.
#' @param module Character string giving the metadata column containing the
#'   module score to plot.
#' @param split_by Metadata column used to split the embedding into separate
#'   panels. Defaults to `"CleanStageID"`.
#' @param reduction Optional dimensional reduction to use for plotting. If
#'   `NULL`, `scCustomize::FeaturePlot_scCustom()` uses the default reduction
#'   available in the Seurat object.
#' @param assay Assay to use for plotting. Defaults to `"RNA"`.
#' @param na_cutoff Numeric cutoff passed to
#'   `scCustomize::FeaturePlot_scCustom()` for displaying low or missing
#'   feature values. Defaults to `0.25`.
#' @param pt_size Point size used for cells in the embedding. Defaults to `0.02`.
#' @param raster Logical indicating whether points should be rasterized.
#'   Defaults to `FALSE`.
#'
#' @return A patchwork plot containing one feature plot per level of
#'   `split_by`, with a shared color scale and module name as the overall title.
#'   Returns `NULL` with a warning if the requested module score is not present
#'   in the Seurat metadata.
#'
#' @details
#' This function is intended for combined Seurat objects containing cells from
#' multiple stages, libraries, or other groups that should be visualized as
#' separate panels on the same embedding.
#'
#' The module score must be stored in the Seurat object's metadata. The
#' `split_by` variable must also be present in metadata. Axes and panel borders
#' are removed to emphasize differences in module-score distributions between
#' groups, and the color legend is collected into a single shared guide.
#'
#' Periods in module-score names are replaced with spaces in the plot title.
#'
#' @examples
#' \dontrun{
#' p <- make_module_plot_split(
#'   srt = srt_list_2,
#'   module = "Ovary",
#'   split_by = "CleanStageID"
#' )
#'
#' p
#' }
#'
## Input requirements: Seurat object with a module-score metadata column and a split metadata column.
## Use case: compare module-score distributions across stages or other groups in a combined object.

make_module_plot_split <- function(
    srt,
    module,
    split_by = "CleanStageID",
    reduction = NULL,
    assay = "RNA",
    na_cutoff = 0.25,
    pt_size = 0.02,
    raster = FALSE
) {
  
  stopifnot(inherits(srt, "Seurat"))
  
  # Check that module score exists in metadata
  if (!module %in% colnames(srt[[]])) {
    warning(
      paste0(
        "Skipping missing module score: ", module,
        " not found in Seurat metadata."
      )
    )
    return(NULL)
  }
  
  # Check that split variable exists in metadata
  if (!split_by %in% colnames(srt[[]])) {
    stop(
      paste0(
        "Split variable '", split_by,
        "' not found in Seurat metadata."
      )
    )
  }
  
  module_title <- gsub("\\.", " ", module)
  
  p <- scCustomize::FeaturePlot_scCustom(
    seurat_object = srt,
    features = module,
    assay = assay,
    reduction = reduction,
    split.by = split_by,
    na_cutoff = na_cutoff,
    aspect_ratio = 1,
    pt.size = pt_size,
    order = TRUE,
    raster = raster
  )
  
  p <- p &
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(1, 1, 1, 1)
    ) &
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(70, "mm"),
        barwidth = grid::unit(4, "mm")
      ),
      fill = ggplot2::guide_colorbar(
        barheight = grid::unit(70, "mm"),
        barwidth = grid::unit(4, "mm")
      )
    )
  
  p <- patchwork::wrap_plots(
    p,
    patchwork::guide_area(),
    ncol = 2,
    widths = c(1, 0.12),
    guides = "collect"
  ) +
    patchwork::plot_annotation(
      title = module_title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = 18,
          face = "bold",
          hjust = 0.5,
          margin = ggplot2::margin(b = 2)
        ),
        plot.margin = ggplot2::margin(
          t = 0,
          r = 0,
          b = 0,
          l = 0
        )
      )
    )
  
  return(p)
}

#' Build label positions for replicate names inside a dimensionality reduction
#'
#' Create a data frame containing x/y coordinates, labels, and colors for
#' displaying replicate or sample names directly inside a UMAP or other
#' two-dimensional embedding.
#'
#' @param obj A Seurat object containing the requested dimensionality reduction.
#' @param labels Character vector containing the replicate, sample, or group
#'   labels to display.
#' @param colors Named character vector mapping each value in `labels` to a
#'   display color.
#' @param corner Character string specifying where the label block should be
#'   positioned. Must be either `"top_left"` or `"bottom_right"`.
#'   Defaults to `"top_left"`.
#' @param reduction Name of the dimensionality reduction used to determine the
#'   plotting coordinate range. Defaults to `"umap"`.
#'
#' @return A tibble containing `label`, `x`, `y`, and `color` columns.
#'   The horizontal text justification is stored in the `"hjust"` attribute.
#'
#' @details
#' Label positions are calculated relative to the observed coordinate range of
#' the requested reduction so that positioning adapts automatically to different
#' Seurat objects.
#'
#' For `"top_left"`, labels are left-aligned and arranged downward from the
#' upper-left portion of the embedding. For `"bottom_right"`, labels are
#' right-aligned and positioned near the lower-right portion of the embedding.
#'
#' Colors are obtained by matching `labels` to the names of the supplied
#' `colors` vector.
#'
#' @examples
#' \dontrun{
#' rep_colors <- c(
#'   "Replicate 1" = "#E41A1C",
#'   "Replicate 2" = "#377EB8"
#' )
#'
#' label_df <- make_replicate_label_df(
#'   obj = day3,
#'   labels = c("Replicate 1", "Replicate 2"),
#'   colors = rep_colors,
#'   corner = "top_left",
#'   reduction = "umap"
#' )
#'
#' attr(label_df, "hjust")
#' }
#'
## Input requirements: Seurat object with a two-dimensional reduction and a
## named color vector matching the supplied labels.
## Use case: place replicate or sample labels directly inside UMAP plots.

make_replicate_label_df <- function(
    obj,
    labels,
    colors,
    corner = c("top_left", "bottom_right"),
    reduction = "umap"
) {
  
  stopifnot(inherits(obj, "Seurat"))
  
  corner <- match.arg(corner)
  
  if (!reduction %in% names(obj@reductions)) {
    stop("Reduction not found in Seurat object: ", reduction)
  }
  
  missing_colors <- setdiff(labels, names(colors))
  
  if (length(missing_colors) > 0) {
    stop(
      "Missing colors for label(s): ",
      paste(missing_colors, collapse = ", ")
    )
  }
  
  emb <- Seurat::Embeddings(obj, reduction = reduction)
  
  if (ncol(emb) < 2) {
    stop("Reduction must contain at least two dimensions: ", reduction)
  }
  
  xr <- range(emb[, 1], na.rm = TRUE)
  yr <- range(emb[, 2], na.rm = TRUE)
  
  if (corner == "top_left") {
    
    x_anchor <- xr[1] + 0.03 * diff(xr)
    y_anchor <- yr[2] - 0.02 * diff(yr)
    
    y_step <- -0.06 * diff(yr)
    hjust <- 0
    
  } else {
    
    x_anchor <- xr[2] - 0.03 * diff(xr)
    y_anchor <- yr[1] + 0.30 * diff(yr)
    
    y_step <- -0.06 * diff(yr)
    hjust <- 1
  }
  
  label_df <- tibble::tibble(
    label = labels,
    x = x_anchor,
    y = y_anchor + (seq_along(labels) - 1) * y_step,
    color = unname(colors[labels])
  )
  
  attr(label_df, "hjust") <- hjust
  
  label_df
}

#' Generate standard stage-specific cluster and replicate plots
#'
#' Produce standardized cluster, replicate, and replicate-composition plots for
#' an individual developmental-stage Seurat object.
#'
#' @param obj A stage-specific Seurat object.
#' @param stage_label Character string used in error messages and reporting.
#' @param file_stub Character prefix used when naming saved plot files.
#' @param out_dir Directory where stage-specific figures will be written.
#' @param sample_color_table Data frame containing at least `CleanSampleID`
#'   and `HexCode`.
#' @param cluster_col Metadata column containing cluster assignments.
#'   Defaults to `"integrated_snn_res.1.2"`.
#' @param replicate_label_corner Position of the optional in-UMAP replicate
#'   labels. Must be `"top_left"` or `"bottom_right"`.
#' @param save_cluster_labeled Logical indicating whether to save an additional
#'   cluster UMAP with halo labels. Defaults to `TRUE`.
#' @param save_replicate_labeled Logical indicating whether to save an additional
#'   replicate UMAP containing text labels. Defaults to `TRUE`.
#' @param cluster_plot_size Width and height, in inches, for cluster UMAPs.
#' @param replicate_plot_size Width and height, in inches, for replicate UMAPs.
#' @param composition_width Width, in inches, of the replicate-composition plot.
#' @param composition_height Height, in inches, of the replicate-composition plot.
#' @param figure_dpi Resolution used when saving PNG figures.
#' @param reduction Name of the dimensionality reduction used for plotting.
#'
#' @return Invisibly returns a list containing unlabeled and optional labeled
#'   cluster and replicate UMAPs, the replicate-composition plot, and the
#'   replicate color vector.
#'
#' @details
#' The function always saves unlabeled cluster and replicate UMAPs so that clean
#' figure panels are available for downstream figure assembly or manual
#' annotation.
#'
#' If requested, labeled copies are generated separately without modifying the
#' unlabeled plots.
#'
#' The cluster UMAP uses `cluster_col` directly. Thus, when
#' `cluster_col = "integrated_snn_res.1.2"`, the resulting plot represents the
#' resolution-1.2 clustering.
#'
#' Replicate composition is calculated using
#' `plot_group_cluster_proportions()`.
#'
#' @examples
#' \dontrun{
#' plots_day3 <- plot_stage_subset(
#'   obj = day3,
#'   stage_label = "3-day juveniles",
#'   file_stub = "3D",
#'   out_dir = "Integrated_Analysis/3D_Subset",
#'   sample_color_table = sample_color_table,
#'   cluster_col = "integrated_snn_res.1.2",
#'   save_cluster_labeled = TRUE,
#'   save_replicate_labeled = TRUE
#' )
#' }
#'
## Input requirements: stage-specific Seurat object containing CleanSampleID,
## the requested cluster column, and the requested reduction.
## Use case: standardized labeled and unlabeled stage-specific UMAPs plus
## replicate composition plots.

plot_stage_subset <- function(
    obj,
    stage_label,
    file_stub,
    out_dir,
    sample_color_table,
    cluster_col = "integrated_snn_res.1.2",
    replicate_label_corner = c("top_left", "bottom_right"),
    save_cluster_labeled = TRUE,
    save_replicate_labeled = TRUE,
    cluster_plot_size = 7,
    replicate_plot_size = 7,
    composition_width = 12,
    composition_height = 6,
    figure_dpi = 300,
    reduction = "umap"
) {
  
  stopifnot(inherits(obj, "Seurat"))
  
  replicate_label_corner <- match.arg(replicate_label_corner)
  
  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  required_metadata <- c(
    cluster_col,
    "CleanSampleID"
  )
  
  missing_metadata <- setdiff(
    required_metadata,
    colnames(obj@meta.data)
  )
  
  if (length(missing_metadata) > 0) {
    stop(
      stage_label,
      " is missing metadata column(s): ",
      paste(missing_metadata, collapse = ", ")
    )
  }
  
  if (!reduction %in% names(obj@reductions)) {
    stop(
      stage_label,
      " is missing reduction: ",
      reduction
    )
  }
  
  required_color_columns <- c(
    "CleanSampleID",
    "HexCode"
  )
  
  missing_color_columns <- setdiff(
    required_color_columns,
    colnames(sample_color_table)
  )
  
  if (length(missing_color_columns) > 0) {
    stop(
      "sample_color_table is missing column(s): ",
      paste(missing_color_columns, collapse = ", ")
    )
  }
  
  # -------------------------------------------------------------------------
  # Replicate colors
  # -------------------------------------------------------------------------
  
  sample_ids <- unique(as.character(obj$CleanSampleID))
  
  sample_ids <- sample_ids[
    order(
      as.integer(
        stringr::str_extract(sample_ids, "\\d+$")
      )
    )
  ]
  
  stage_meta <- sample_color_table %>%
    dplyr::filter(CleanSampleID %in% sample_ids) %>%
    dplyr::distinct(
      CleanSampleID,
      HexCode,
      .keep_all = TRUE
    ) %>%
    dplyr::mutate(
      CleanSampleID = as.character(CleanSampleID)
    )
  
  missing_colors <- setdiff(
    sample_ids,
    stage_meta$CleanSampleID
  )
  
  if (length(missing_colors) > 0) {
    stop(
      stage_label,
      " has sample(s) without colors in sample_color_table: ",
      paste(missing_colors, collapse = ", ")
    )
  }
  
  stage_meta <- stage_meta %>%
    dplyr::mutate(
      CleanSampleID = factor(
        CleanSampleID,
        levels = sample_ids
      )
    ) %>%
    dplyr::arrange(CleanSampleID) %>%
    dplyr::mutate(
      CleanSampleID = as.character(CleanSampleID)
    )
  
  rep_colors <- stats::setNames(
    stage_meta$HexCode,
    stage_meta$CleanSampleID
  )
  
  # -------------------------------------------------------------------------
  # 1. Cluster UMAP - unlabeled
  # -------------------------------------------------------------------------
  
  Seurat::Idents(obj) <- cluster_col
  
  p_clusters_unlabeled <- scCustomize::DimPlot_scCustom(
    seurat_object = obj,
    reduction = reduction,
    label = FALSE,
    aspect_ratio = 1
  ) +
    theme_no_axes +
    Seurat::NoLegend() +
    ggplot2::theme(
      plot.title = ggplot2::element_blank()
    )
  
  p_clusters_unlabeled <- add_umap_compass(
    p_clusters_unlabeled
  )
  
  print(p_clusters_unlabeled)
  
  ggplot2::ggsave(
    filename = file.path(
      out_dir,
      paste0(file_stub, "_Cluster_UMAP_res1.2_Unlabeled.png")
    ),
    plot = p_clusters_unlabeled,
    width = cluster_plot_size,
    height = cluster_plot_size,
    dpi = figure_dpi,
    bg = "white"
  )
  
  # -------------------------------------------------------------------------
  # 1b. Cluster UMAP - labeled
  # -------------------------------------------------------------------------
  
  p_clusters_labeled <- NULL
  
  if (isTRUE(save_cluster_labeled)) {
    
    p_clusters_labeled <- add_halo_labels(
      obj = obj,
      p = p_clusters_unlabeled,
      reduction = reduction,
      cluster_col = cluster_col,
      fun = stats::median,
      size = 6
    )
    
    print(p_clusters_labeled)
    
    ggplot2::ggsave(
      filename = file.path(
        out_dir,
        paste0(file_stub, "_Cluster_UMAP_res1.2_Labeled.png")
      ),
      plot = p_clusters_labeled,
      width = cluster_plot_size,
      height = cluster_plot_size,
      dpi = figure_dpi,
      bg = "white"
    )
  }
  
  # -------------------------------------------------------------------------
  # 2. Replicate UMAP - unlabeled
  # -------------------------------------------------------------------------
  
  p_reps_unlabeled <- scCustomize::DimPlot_scCustom(
    seurat_object = obj,
    reduction = reduction,
    group.by = "CleanSampleID",
    colors_use = rep_colors,
    label = FALSE,
    aspect_ratio = 1
  ) +
    theme_no_axes +
    Seurat::NoLegend() +
    ggplot2::theme(
      plot.title = ggplot2::element_blank()
    )
  
  p_reps_unlabeled <- add_umap_compass(
    p_reps_unlabeled
  )
  
  print(p_reps_unlabeled)
  
  ggplot2::ggsave(
    filename = file.path(
      out_dir,
      paste0(file_stub, "_Replicates_UMAP_Unlabeled.png")
    ),
    plot = p_reps_unlabeled,
    width = replicate_plot_size,
    height = replicate_plot_size,
    dpi = figure_dpi,
    bg = "white"
  )
  
  # -------------------------------------------------------------------------
  # 2b. Replicate UMAP - labeled
  # -------------------------------------------------------------------------
  
  p_reps_labeled <- NULL
  
  if (isTRUE(save_replicate_labeled)) {
    
    label_df <- make_replicate_label_df(
      obj = obj,
      labels = sample_ids,
      colors = rep_colors,
      corner = replicate_label_corner,
      reduction = reduction
    )
    
    label_hjust <- attr(
      label_df,
      "hjust"
    )
    
    p_reps_labeled <- p_reps_unlabeled +
      ggplot2::geom_text(
        data = label_df,
        ggplot2::aes(
          x = x,
          y = y,
          label = label
        ),
        color = label_df$color,
        hjust = label_hjust,
        size = 6,
        fontface = "bold"
      )
    
    print(p_reps_labeled)
    
    ggplot2::ggsave(
      filename = file.path(
        out_dir,
        paste0(file_stub, "_Replicates_UMAP_Labeled.png")
      ),
      plot = p_reps_labeled,
      width = replicate_plot_size,
      height = replicate_plot_size,
      dpi = figure_dpi,
      bg = "white"
    )
  }
  
  # -------------------------------------------------------------------------
  # 3. Replicate composition within cluster
  # -------------------------------------------------------------------------
  
  p_prop <- plot_group_cluster_proportions(
    obj = obj,
    group_col = "CleanSampleID",
    cluster_col = cluster_col,
    group_colors = rep_colors,
    group_order = sample_ids,
    out_file = file.path(
      out_dir,
      paste0(
        file_stub,
        "_Replicate_Proportions.png"
      )
    ),
    width = composition_width,
    height = composition_height,
    dpi = figure_dpi
  )
  
  print(p_prop)
  
  invisible(
    list(
      cluster_umap_unlabeled = p_clusters_unlabeled,
      cluster_umap_labeled = p_clusters_labeled,
      replicate_umap_unlabeled = p_reps_unlabeled,
      replicate_umap_labeled = p_reps_labeled,
      replicate_proportions = p_prop,
      replicate_colors = rep_colors
    )
  )
}

# -----------------------------------------------------------------------------
# Module score plotting helper updates for 00_plot_helpers.R
# -----------------------------------------------------------------------------
# Add format_module_title() and make_module_dotplot().
# Replace the existing make_module_plot() with the parameterized version below.
# make_module_plot_split() and sanitize_filename() already exist and can remain.

#' Format a module-score name for figure titles and axis labels
#'
#' Convert period-separated module names to spaces and wrap selected long module
#' names onto multiple lines for consistent figure formatting.
#'
#' @param x Character vector of module-score names.
#'
#' @return Character vector containing display-ready module labels.
#'
#' @details
#' Periods are first replaced with spaces. A small set of long module names is
#' then given explicit line breaks so that feature-plot titles and dot-plot axes
#' remain readable.
#'
#' @examples
#' format_module_title("Secretory.Cell.of.Adhesive.Organ")
#' format_module_title("Paired Ventral Cells")
#'
## Input requirements: character module names.
## Use case: standardized module-score titles and dot-plot labels.
format_module_title <- function(x) {
  x <- gsub("\\.", " ", as.character(x))
  
  title_map <- c(
    "Secretory Cell of Adhesive Organ" = "Secretory Cell of\nAdhesive Organ",
    "Anchor Cell of Adhesive Organ" = "Anchor Cell of\nAdhesive Organ",
    "Paired Ventral Cells" = "Paired Ventral\nCells",
    "Single Cells in Tail" = "Single Cells\nin Tail"
  )
  
  out <- x
  matched <- x %in% names(title_map)
  out[matched] <- unname(title_map[x[matched]])
  out
}


#' Create a module-score dot plot grouped by Seurat metadata
#'
#' Generate a standardized dot plot for module-score metadata columns grouped by
#' a cluster or other categorical metadata variable.
#'
#' @param obj A Seurat object containing module scores in metadata.
#' @param module_cols Character vector of module-score metadata columns to plot.
#' @param group.by Metadata column used to group cells in the dot plot.
#' @param stage_label Optional label used for the y-axis title.
#' @param dot_scale Dot-size scaling passed to `scCustomize::DotPlot_scCustom()`.
#'   Defaults to `6`.
#' @param axis_text_size Font size for module and group labels. Defaults to `14`.
#'
#' @return A `ggplot2` object containing the module-score dot plot.
#'
#' @details
#' Only requested module columns present in the object are plotted. The function
#' stops when none of the requested module columns are available or when the
#' grouping metadata column is missing. Module order follows `module_cols`.
#'
#' @examples
#' \dontrun{
#' p <- make_module_dotplot(
#'   obj = day7,
#'   module_cols = c("Muscle", "Neural", "Gut"),
#'   group.by = "integrated_snn_res.1.2",
#'   stage_label = "7-day"
#' )
#' }
#'
## Input requirements: Seurat object with module-score metadata columns and a
## categorical grouping metadata column.
## Use case: stage-specific module-score dot plots by cluster.
make_module_dotplot <- function(
    obj,
    module_cols,
    group.by,
    stage_label = NULL,
    dot_scale = 6,
    axis_text_size = 14
) {
  
  stopifnot(inherits(obj, "Seurat"))
  
  if (!group.by %in% colnames(obj@meta.data)) {
    stop("Grouping column not found in Seurat metadata: ", group.by)
  }
  
  plot_modules <- intersect(module_cols, colnames(obj@meta.data))
  
  if (length(plot_modules) == 0) {
    stop("None of the requested module-score columns are present in the object.")
  }
  
  module_labels <- stats::setNames(
    format_module_title(plot_modules),
    plot_modules
  )
  
  y_title <- if (is.null(stage_label)) {
    group.by
  } else {
    paste0(stage_label, " cluster")
  }
  
  scCustomize::DotPlot_scCustom(
    seurat_object = obj,
    features = plot_modules,
    group.by = group.by,
    dot.scale = dot_scale
  ) +
    ggplot2::scale_x_discrete(
      limits = plot_modules,
      labels = module_labels,
      expand = ggplot2::expansion(mult = c(0.02, 0.02))
    ) +
    Seurat::RotatedAxis() +
    ggplot2::labs(
      x = NULL,
      y = y_title
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        face = "bold",
        size = axis_text_size,
        angle = 90,
        vjust = 0.5,
        hjust = 1
      ),
      axis.text.y = ggplot2::element_text(
        face = "bold",
        size = axis_text_size
      ),
      axis.title.y = ggplot2::element_text(
        face = "bold",
        size = 16
      ),
      panel.grid.major = ggplot2::element_line(
        color = "grey85",
        linewidth = 0.5
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

#' Add thresholded winner-take-all SAMap annotations to a Seurat object
#'
#' Assign SAMap annotations to clusters using mapping scores, retain only
#' associations above a user-defined mapping-score threshold, and add the
#' resulting annotation to Seurat metadata.
#'
#' @param obj A Seurat object.
#' @param samap_scores Numeric matrix or data frame containing SAMap mapping
#'   scores, with target clusters as rows and reference annotations as columns.
#' @param cluster_col Name of the metadata column containing cluster labels that
#'   correspond to the row names of `samap_scores`.
#' @param score_cutoff Minimum SAMap mapping score required for an association
#'   to be retained. Defaults to `0.15`.
#' @param prefix Prefix used to construct output metadata column names.
#'   For example, `"SMed_SAMap"` or `"SMan_SAMap"`.
#' @param unassigned_label Label used when no SAMap association exceeds the
#'   mapping-score threshold. Defaults to `"Unassigned"`.
#' @param out_xlsx Optional path to an Excel workbook containing the cluster
#'   annotation summary and threshold-passing ranked associations.
#'
#' @return Invisibly returns a list containing:
#'   \itemize{
#'     \item `obj`: Seurat object with SAMap metadata added.
#'     \item `summary`: one row per cluster containing the best qualifying
#'       annotation and score.
#'     \item `ranked`: long table containing only SAMap associations above the
#'       requested mapping-score threshold.
#'     \item `ranked_wide`: one row per cluster with qualifying associations
#'       ranked from highest to lowest.
#'   }
#'
#' @details
#' SAMap associations are first filtered using `score_cutoff`.
#'
#' For each cluster, the highest-scoring association remaining after filtering
#' is selected as the best annotation.
#'
#' If no SAMap association exceeds `score_cutoff`, the cluster is labeled
#' `"Unassigned"`.
#'
#' Only associations exceeding the threshold are retained in the report.
#'
#' @examples
#' \dontrun{
#' sman_result <- add_samap_annotation(
#'   obj = srt,
#'   samap_scores = sman_samap_scores,
#'   cluster_col =
#'     "sub.cluster.33.0.15.sub.cluster.15.0.1.sub.cluster.30.res.0.1",
#'   score_cutoff = 0.15,
#'   prefix = "SMan_SAMap",
#'   out_xlsx =
#'     "/home/hogese/Excel_Spreadsheets/SMan_SAMap_015_report.xlsx"
#' )
#'
#' srt <- sman_result$obj
#' }
#'
add_samap_annotation <- function(
    obj,
    samap_scores,
    cluster_col,
    score_cutoff = 0.15,
    prefix,
    unassigned_label = "Unassigned",
    out_xlsx = NULL) {
  
  # -------------------------------------------------------------------------
  # Input checks
  # -------------------------------------------------------------------------
  
  stopifnot(inherits(obj, "Seurat"))
  
  if (!cluster_col %in% colnames(obj@meta.data)) {
    stop(
      "Cluster column not found in Seurat metadata: ",
      cluster_col
    )
  }
  
  if (length(prefix) != 1 || is.na(prefix) || prefix == "") {
    stop("prefix must be a single non-empty character string.")
  }
  
  if (
    length(score_cutoff) != 1 ||
    is.na(score_cutoff) ||
    !is.numeric(score_cutoff)
  ) {
    stop("score_cutoff must be a single numeric value.")
  }
  
  samap_scores <- as.matrix(samap_scores)
  storage.mode(samap_scores) <- "numeric"
  
  if (is.null(rownames(samap_scores))) {
    stop(
      "samap_scores must have target cluster IDs as row names."
    )
  }
  
  if (is.null(colnames(samap_scores))) {
    stop(
      "samap_scores must have reference annotation names as column names."
    )
  }
  
  if (anyDuplicated(rownames(samap_scores))) {
    stop(
      "Duplicate cluster IDs found in samap_scores row names."
    )
  }
  
  if (anyDuplicated(colnames(samap_scores))) {
    stop(
      "Duplicate annotation names found in samap_scores columns."
    )
  }
  
  # -------------------------------------------------------------------------
  # Construct output metadata names
  # -------------------------------------------------------------------------
  
  cutoff_tag <- sprintf(
    "%03d",
    round(score_cutoff * 100)
  )
  
  out_raw_col <- paste0(
    prefix,
    "_Raw"
  )
  
  out_score_col <- paste0(
    prefix,
    "_Score"
  )
  
  out_col <- paste0(
    prefix,
    "_",
    cutoff_tag
  )
  
  # -------------------------------------------------------------------------
  # Seurat cluster IDs
  # -------------------------------------------------------------------------
  
  cluster_vec <- as.character(
    obj@meta.data[[cluster_col]]
  )
  
  seurat_clusters <- unique(
    cluster_vec[!is.na(cluster_vec)]
  )
  
  samap_clusters <- rownames(
    samap_scores
  )
  
  # -------------------------------------------------------------------------
  # Check cluster matching
  # -------------------------------------------------------------------------
  
  missing_from_samap <- setdiff(
    seurat_clusters,
    samap_clusters
  )
  
  missing_from_seurat <- setdiff(
    samap_clusters,
    seurat_clusters
  )
  
  if (length(missing_from_samap) > 0) {
    warning(
      "Seurat clusters missing from SAMap matrix: ",
      paste(
        missing_from_samap,
        collapse = ", "
      )
    )
  }
  
  if (length(missing_from_seurat) > 0) {
    warning(
      "SAMap clusters absent from Seurat object: ",
      paste(
        missing_from_seurat,
        collapse = ", "
      )
    )
  }
  
  # -------------------------------------------------------------------------
  # Convert complete score matrix to long format
  # -------------------------------------------------------------------------
  
  score_long <- as.data.frame(
    samap_scores,
    check.names = FALSE
  ) %>%
    tibble::rownames_to_column(
      "cluster"
    ) %>%
    tidyr::pivot_longer(
      cols = -cluster,
      names_to = "annotation",
      values_to = "mapping_score"
    )
  
  # -------------------------------------------------------------------------
  # Raw WTA winner
  #
  # This is retained in metadata for reference, regardless of threshold.
  # -------------------------------------------------------------------------
  
  raw_winner_tbl <- score_long %>%
    dplyr::group_by(
      cluster
    ) %>%
    dplyr::arrange(
      dplyr::desc(mapping_score),
      annotation,
      .by_group = TRUE
    ) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      cluster,
      raw_winner = annotation,
      raw_winner_score = mapping_score
    )
  
  # -------------------------------------------------------------------------
  # KEEP ONLY SAMap associations above threshold
  # -------------------------------------------------------------------------
  
  ranked_tbl <- score_long %>%
    dplyr::filter(
      mapping_score > score_cutoff
    ) %>%
    dplyr::group_by(
      cluster
    ) %>%
    dplyr::arrange(
      dplyr::desc(mapping_score),
      annotation,
      .by_group = TRUE
    ) %>%
    dplyr::mutate(
      rank = dplyr::row_number()
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(
      cluster,
      rank,
      annotation,
      mapping_score
    )
  
  # -------------------------------------------------------------------------
  # Best qualifying annotation
  # -------------------------------------------------------------------------
  
  best_tbl <- ranked_tbl %>%
    dplyr::filter(
      rank == 1
    ) %>%
    dplyr::transmute(
      cluster,
      Best_Annotation = annotation,
      Best_Mapping_Score = mapping_score
    )
  
  # -------------------------------------------------------------------------
  # Create one-row-per-cluster summary
  #
  # Clusters without any score above threshold become Unassigned.
  # -------------------------------------------------------------------------
  
  summary_tbl <- tibble::tibble(
    cluster = rownames(samap_scores)
  ) %>%
    dplyr::left_join(
      best_tbl,
      by = "cluster"
    ) %>%
    dplyr::mutate(
      Best_Annotation = dplyr::if_else(
        is.na(Best_Annotation),
        unassigned_label,
        Best_Annotation
      ),
      Mapping_Threshold = score_cutoff
    )
  
  # -------------------------------------------------------------------------
  # Wide ranked table
  #
  # ONLY associations passing the threshold are included.
  # One row per cluster.
  # -------------------------------------------------------------------------
  
  ranked_wide <- ranked_tbl %>%
    tidyr::pivot_wider(
      id_cols = cluster,
      names_from = rank,
      values_from = c(
        annotation,
        mapping_score
      ),
      names_glue = "{.value}_{rank}"
    )
  
  # -------------------------------------------------------------------------
  # Combine best annotation + ranked qualifying associations
  # -------------------------------------------------------------------------
  
  report_tbl <- summary_tbl %>%
    dplyr::left_join(
      ranked_wide,
      by = "cluster"
    )
  
  # -------------------------------------------------------------------------
  # Add annotations to Seurat metadata
  # -------------------------------------------------------------------------
  
  raw_lookup <- stats::setNames(
    raw_winner_tbl$raw_winner,
    raw_winner_tbl$cluster
  )
  
  raw_score_lookup <- stats::setNames(
    raw_winner_tbl$raw_winner_score,
    raw_winner_tbl$cluster
  )
  
  annotation_lookup <- stats::setNames(
    summary_tbl$Best_Annotation,
    summary_tbl$cluster
  )
  
  cell_ids <- rownames(
    obj@meta.data
  )
  
  raw_vec <- unname(
    raw_lookup[cluster_vec]
  )
  
  score_vec <- unname(
    raw_score_lookup[cluster_vec]
  )
  
  annotation_vec <- unname(
    annotation_lookup[cluster_vec]
  )
  
  names(raw_vec) <- cell_ids
  names(score_vec) <- cell_ids
  names(annotation_vec) <- cell_ids
  
  raw_vec[is.na(raw_vec)] <- unassigned_label
  annotation_vec[is.na(annotation_vec)] <- unassigned_label
  
  obj <- Seurat::AddMetaData(
    obj,
    metadata = raw_vec,
    col.name = out_raw_col
  )
  
  obj <- Seurat::AddMetaData(
    obj,
    metadata = score_vec,
    col.name = out_score_col
  )
  
  obj <- Seurat::AddMetaData(
    obj,
    metadata = annotation_vec,
    col.name = out_col
  )
  
  # -------------------------------------------------------------------------
  # Optional Excel export
  # -------------------------------------------------------------------------
  
  if (!is.null(out_xlsx)) {
    
    if (!requireNamespace(
      "openxlsx",
      quietly = TRUE
    )) {
      stop(
        "Package 'openxlsx' is required when out_xlsx is supplied."
      )
    }
    
    dir.create(
      dirname(out_xlsx),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    wb <- openxlsx::createWorkbook()
    
    # -----------------------------------------------------------------------
    # Main report:
    # one row per cluster
    # -----------------------------------------------------------------------
    
    openxlsx::addWorksheet(
      wb,
      "Cluster_Annotations"
    )
    
    openxlsx::writeData(
      wb,
      "Cluster_Annotations",
      report_tbl
    )
    
    # -----------------------------------------------------------------------
    # Threshold-passing associations in long format
    # -----------------------------------------------------------------------
    
    openxlsx::addWorksheet(
      wb,
      "Associations_Above_Threshold"
    )
    
    openxlsx::writeData(
      wb,
      "Associations_Above_Threshold",
      ranked_tbl
    )
    
    # -----------------------------------------------------------------------
    # Save
    # -----------------------------------------------------------------------
    
    openxlsx::saveWorkbook(
      wb,
      out_xlsx,
      overwrite = TRUE
    )
    
    message(
      "SAMap report written to: ",
      normalizePath(
        out_xlsx,
        mustWork = FALSE
      )
    )
  }
  
  # -------------------------------------------------------------------------
  # Report metadata columns created
  # -------------------------------------------------------------------------
  
  message(
    "Added SAMap metadata columns:\n",
    "  ", out_raw_col, "\n",
    "  ", out_score_col, "\n",
    "  ", out_col
  )
  
  # -------------------------------------------------------------------------
  # Return
  # -------------------------------------------------------------------------
  
  invisible(
    list(
      obj = obj,
      summary = report_tbl,
      ranked = ranked_tbl,
      ranked_wide = ranked_wide
    )
  )
}

#' Annotate clusters by the highest eligible mean module score
#'
#' Eligibility requires BOTH mean score > mean_score_cutoff and fraction of
#' cells with score > 0 >= pct_cutoff. Means include every cluster cell,
#' including zero and negative scores. Scores are not recalculated.
#'
#' @param obj Seurat object with existing numeric module-score metadata.
#' @param cluster_col Metadata column containing nonmissing cluster labels.
#' @param module_cols Unique candidate module-score columns, in tie-break order.
#'   Supply cell-type modules only; omit S_phase/G2M_phase and other non-cell-type
#'   scores. The function does not infer candidate status from module names.
#' @param label_map Named character vector mapping module names to display labels.
#' @param level_order Display-label factor order. All mapped labels must occur;
#'   Unassigned is automatically appended as the final level.
#' @param cell_score_cutoff Deprecated argument retained only to detect old calls.
#'   Supplying a non-NULL value stops with migration instructions. Positivity is
#'   fixed at score > 0; this argument must not be used as the mean cutoff.
#' @param pct_cutoff Minimum positive fraction in [0,1], inclusive; default 0.20.
#' @param out_col Output display-label metadata column (factor).
#' @param out_raw_col Output raw-module metadata column (character).
#' @param mean_score_cutoff Strict lower bound on cluster mean; default 0.25.
#'
#' @details
#' A mean exactly 0.25 fails at defaults; a positive fraction exactly 0.20
#' passes. A score exactly zero is not positive. The highest mean among eligible
#' modules wins; exact mean ties follow module_cols order. No eligible module
#' yields Unassigned. Multiple eligible modules set hybrid_candidate for review,
#' without changing the single winner. Missing/nonfinite scores or missing
#' clusters stop rather than changing denominators. Existing output columns are
#' replaced; other metadata, identities, assays and reductions are preserved.
#'
#' @return List with obj (updated Seurat object), summary_tbl (one row per
#'   cluster), pct_long (one row per cluster/module), and settings.
#'   pct_long contains mean_module_score, n_positive, fraction_positive,
#'   percent_positive, pass_mean, pass_positive_fraction, eligible, and aliases
#'   pct_expressing (fraction, NOT percent) and enriched (eligibility, NOT a
#'   statistical enrichment test). summary_tbl contains winner_raw/winner_label,
#'   winner_mean, winner_pct (fraction), winner_pct_positive (0-100),
#'   n_eligible_modules, hybrid_candidate, and pct_<module> fractions for
#'   compatibility. Unassigned winner statistics are NA.
#'
#' @examples
#' \dontrun{
#' result <- add_wta_annotation(
#'   obj = srt, cluster_col = cluster_col, module_cols = module_cols,
#'   label_map = setNames(module_cols, module_cols),
#'   level_order = c(module_cols, "Unassigned"),
#'   mean_score_cutoff = 0.25, pct_cutoff = 0.20,
#'   out_col = "WTA_Module_Mean", out_raw_col = "WTA_Module_Mean_Raw"
#' )
#' srt <- result$obj
#' # Inspect result$pct_long for BOTH eligibility checks for every module.
#' }
add_wta_annotation <- function(
    obj, cluster_col, module_cols, label_map, level_order,
    cell_score_cutoff = NULL, pct_cutoff = 0.20,
    out_col, out_raw_col, mean_score_cutoff = 0.25) {
  if (!is.null(cell_score_cutoff)) stop(
    "Remove cell_score_cutoff from this call. Use mean_score_cutoff = 0.25; ",
    "positive cells are defined strictly as score > 0.")
  if (!inherits(obj, "Seurat")) stop("obj must be a Seurat object.")
  scalar_name <- function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(x)
  if (!all(vapply(list(cluster_col, out_col, out_raw_col), scalar_name, logical(1))))
    stop("Cluster and output column names must be single nonempty strings.")
  if (out_col == out_raw_col || any(c(out_col, out_raw_col) %in% c(cluster_col, module_cols)))
    stop("Output names must be distinct and must not replace input columns.")
  if (!is.character(module_cols) || !length(module_cols) || anyNA(module_cols) ||
      any(!nzchar(module_cols)) || anyDuplicated(module_cols))
    stop("module_cols must contain unique, nonempty names.")
  for (x in list(mean_score_cutoff, pct_cutoff)) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x))
      stop("Cutoffs must be single finite numeric values.")
  }
  if (pct_cutoff < 0 || pct_cutoff > 1) stop("pct_cutoff must be in [0,1].")
  meta <- obj[[]]
  missing_cols <- setdiff(c(cluster_col, module_cols), names(meta))
  if (length(missing_cols)) stop("Missing metadata: ", paste(missing_cols, collapse = ", "))
  clusters <- as.character(meta[[cluster_col]])
  if (!nrow(meta) || anyNA(clusters) || any(!nzchar(trimws(clusters))))
    stop("Every cell must have a nonempty cluster label.")
  if (!all(vapply(meta[, module_cols, drop = FALSE], is.numeric, logical(1))) ||
      !all(is.finite(as.matrix(meta[, module_cols, drop = FALSE]))))
    stop("Module scores must all be numeric and finite.")
  if (!is.character(label_map) || is.null(names(label_map)) ||
      anyNA(names(label_map)) || anyDuplicated(names(label_map)) ||
      !all(module_cols %in% names(label_map))) stop("Invalid or incomplete label_map.")
  mapped <- unname(label_map[module_cols])
  if (anyNA(mapped) || any(!nzchar(trimws(mapped))) || any(mapped == "Unassigned"))
    stop("Mapped labels must be nonempty and cannot be Unassigned.")
  if (!is.character(level_order) || anyNA(level_order) || any(!nzchar(level_order)) ||
      !all(mapped %in% level_order)) stop("level_order must include every mapped label.")
  level_order <- c(setdiff(unique(level_order), "Unassigned"), "Unassigned")
  cluster_order <- unique(clusters)
  rows <- lapply(cluster_order, function(cl) {
    scores <- as.matrix(meta[clusters == cl, module_cols, drop = FALSE])
    data.frame(cluster = cl, module = module_cols, n_cells = nrow(scores),
               mean_module_score = unname(colMeans(scores)),
               n_positive = unname(colSums(scores > 0)),
               fraction_positive = unname(colMeans(scores > 0)), stringsAsFactors = FALSE)
  })
  pct_long <- do.call(rbind, rows)
  rownames(pct_long) <- NULL
  pct_long$percent_positive <- 100 * pct_long$fraction_positive
  pct_long$pass_mean <- pct_long$mean_module_score > mean_score_cutoff
  pct_long$pass_positive_fraction <- pct_long$fraction_positive >= pct_cutoff
  pct_long$eligible <- pct_long$pass_mean & pct_long$pass_positive_fraction
  pct_long$pct_expressing <- pct_long$fraction_positive
  pct_long$enriched <- pct_long$eligible
  summary_tbl <- do.call(rbind, lapply(cluster_order, function(cl) {
    d <- pct_long[pct_long$cluster == cl, , drop = FALSE]
    eligible_rows <- which(d$eligible)
    winner <- if (length(eligible_rows))
      eligible_rows[which.max(d$mean_module_score[eligible_rows])] else NA_integer_
    raw <- if (is.na(winner)) "Unassigned" else d$module[winner]
    out <- data.frame(cluster = cl, n_cells = d$n_cells[1L],
                      winner_raw = raw,
                      winner_label = if (raw == "Unassigned") raw else unname(label_map[raw]),
                      winner_mean = if (is.na(winner)) NA_real_ else d$mean_module_score[winner],
                      winner_pct = if (is.na(winner)) NA_real_ else d$fraction_positive[winner],
                      winner_pct_positive = if (is.na(winner)) NA_real_ else d$percent_positive[winner],
                      n_eligible_modules = length(eligible_rows),
                      hybrid_candidate = length(eligible_rows) >= 2L, stringsAsFactors = FALSE)
    for (i in seq_along(module_cols)) out[[paste0("pct_", module_cols[i])]] <- d$fraction_positive[i]
    out
  }))
  rownames(summary_tbl) <- NULL
  idx <- match(clusters, summary_tbl$cluster)
  obj[[out_raw_col]] <- summary_tbl$winner_raw[idx]
  obj[[out_col]] <- factor(summary_tbl$winner_label[idx], levels = level_order)
  list(obj = obj, summary_tbl = summary_tbl, pct_long = pct_long,
       settings = list(mean_score_cutoff = mean_score_cutoff,
                       pct_cutoff = pct_cutoff, positive_definition = "score > 0",
                       mean_definition = "All cells including zero and negative scores",
                       winner = "Highest eligible mean; ties follow module_cols order",
                       candidate_modules = module_cols))
}
