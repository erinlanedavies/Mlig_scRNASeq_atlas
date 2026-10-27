## Themes / plot modifiers

theme_no_axes <- ggplot2::theme(
  axis.title   = ggplot2::element_blank(),
  axis.text    = ggplot2::element_blank(),
  axis.ticks   = ggplot2::element_blank(),
  axis.line    = ggplot2::element_blank(),
  panel.grid   = ggplot2::element_blank(),
  panel.border = ggplot2::element_blank()
)

clean_umap_theme <- function(legend_pos = "none",
                             title = FALSE,
                             title_size = 16) {
  base <- ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = legend_pos,
      legend.title    = ggplot2::element_blank(),
      plot.margin     = ggplot2::margin(10, 10, 10, 10)
    )
  
  if (isTRUE(title)) {
    base + ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = title_size, face = "bold"),
      plot.title.position = "plot"
    )
  } else {
    # Hard-disable titles (prevents accidental blank title space)
    base + ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      plot.title.position = "plot"
    )
  }
}


add_umap_compass <- function(p,
                             anchor_frac = c(0.05, 0.05),
                             arrow_frac  = 0.096,
                             arrow_lwd   = 0.6,
                             text_size   = 3.0,
                             x_label = "UMAP 1",
                             y_label = "UMAP 2",
                             hjust_x = -0.02) {
  
  b  <- ggplot2::ggplot_build(p)
  pp <- b$layout$panel_params[[1]]
  xr <- pp$x.range
  yr <- pp$y.range
  
  arrow_len <- arrow_frac * min(diff(xr), diff(yr))
  x0 <- xr[1] + anchor_frac[1] * diff(xr)
  y0 <- yr[1] + anchor_frac[2] * diff(yr)
  
  p +
    ggplot2::annotate(
      "segment",
      x = x0, xend = x0 + arrow_len, y = y0, yend = y0,
      linewidth = arrow_lwd,
      arrow = ggplot2::arrow(length = grid::unit(2.0, "mm"), type = "closed")
    ) +
    ggplot2::annotate(
      "segment",
      x = x0, xend = x0, y = y0, yend = y0 + arrow_len,
      linewidth = arrow_lwd,
      arrow = ggplot2::arrow(length = grid::unit(2.0, "mm"), type = "closed")
    ) +
    ggplot2::annotate(
      "text",
      x = x0 + arrow_len, y = y0,
      label = x_label,
      hjust = hjust_x, vjust = 0.5,
      size = text_size
    ) +
    ggplot2::annotate(
      "text",
      x = x0, y = y0 + arrow_len,
      label = y_label,
      hjust = 0.5, vjust = -0.25,
      size = text_size
    )
}



add_halo_labels <- function(obj, p, reduction, cluster_col = NULL, fun = median, size = 3) {
  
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
  
  p +
    shadowtext::geom_shadowtext(
      data = centers,
      ggplot2::aes(x = x, y = y, label = cluster),
      colour = "black",
      bg.colour = "white",
      bg.r = 0.25,
      size = size,
      fontface = "bold"
    )
}

add_halo_text_colored <- function(obj, p, reduction,
                                  cluster_col,
                                  color_map,
                                  label_nudges = NULL,
                                  fun = median,
                                  size = 5,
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
      ggplot2::aes(x = x, y = y, label = cluster),
      inherit.aes = FALSE,
      color = centers$lab_color,
      bg.colour = "white",
      bg.r = bg_r,
      size = size,
      fontface = "bold"
    )
}


add_halo_text_colored_nudged <- function(
  obj,
  p,
  reduction,
  cluster_col,
  color_map,
  label_nudges = NULL,
  fun = median,
  size = 5,
  bg_r = 0.18
) {
  # UMAP coordinates
  um <- Seurat::Embeddings(obj, reduction)[, 1:2, drop = FALSE]
  cl <- as.character(obj@meta.data[[cluster_col]])

  df <- data.frame(
    x = um[, 1],
    y = um[, 2],
    cluster = cl
  )

  centers <- aggregate(cbind(x, y) ~ cluster, data = df, FUN = fun)

  # Join nudges (default 0,0)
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

  centers$lab_color <- unname(color_map[centers$cluster])
  centers$lab_color[is.na(centers$lab_color)] <- "black"

  p +
    shadowtext::geom_shadowtext(
      data = centers,
      aes(x = x, y = y, label = cluster),
      inherit.aes = FALSE,
      colour = centers$lab_color,
      bg.colour = "white",
      bg.r = bg_r,
      size = size,
      fontface = "bold"
    )
}

# Collaborator helper: make_feature_plot
make_feature_plot <- function(seurat_obj, gene_dash, gene_title) {
  if (!gene_dash %in% rownames(seurat_obj)) {
    message("Skipping missing gene: ", gene_title, " (", gene_dash, ")")
    return(NULL)
  }
  
  p <- scCustomize::FeaturePlot_scCustom(
    object = seurat_obj,
    features = gene_dash,
    reduction = "umap",
    order = TRUE,
    pt.size = 0.5,
    combine = FALSE
  )[[1]] +
    ggplot2::ggtitle(gene_title) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "right", title = TRUE, title_size = 14) +
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(80, "mm"),
        barwidth  = grid::unit(4, "mm")
      )
    ) +
    ggplot2::theme(
      plot.background   = ggplot2::element_rect(fill = "white", color = NA),
      panel.background  = ggplot2::element_rect(fill = "white", color = NA),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key        = ggplot2::element_rect(fill = "white", color = NA),
      legend.text       = ggplot2::element_text(size = 10)
    )
  
  p
}

# Collaborator helper: make_fullheight_legend_plot
make_fullheight_legend_plot <- function(p,
                                        legend_barwidth_in = 0.22,
                                        legend_relwidth = 0.12,
                                        right_pad_pt = 12,
                                        left_nudge_pt = -20) {
  
  p_main <- p +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(0, left_nudge_pt, 0, 0)
    )
  
  p_leg <- p +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::theme(
      legend.position   = "right",
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      legend.spacing.x  = grid::unit(0, "pt"),
      plot.margin       = ggplot2::margin(0, right_pad_pt, 0, 0)
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(1.75, "npc"),
        barwidth  = grid::unit(legend_barwidth_in, "in")
      ),
      fill = ggplot2::guide_colorbar(
        barheight = grid::unit(1.75, "npc"),
        barwidth  = grid::unit(legend_barwidth_in, "in")
      )
    )
  
  g <- ggplot2::ggplotGrob(p_leg)
  idx <- which(vapply(g$grobs, function(x) x$name, character(1)) == "guide-box")
  if (length(idx) == 0) stop("No legend found in plot.")
  leg <- g$grobs[[idx[1]]]
  
  cowplot::plot_grid(
    p_main, leg,
    ncol = 2,
    rel_widths = c(1, legend_relwidth),
    align = "h",
    axis = "tb"
  )
}

# Collaborator helper: make_rep_highlight_plot
make_rep_highlight_plot <- function(obj, rep_col, rep_name, reduction_use, rep_colors,
                                    pt.size = 0.6, other_col = "grey85",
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
    ggplot2::ggtitle(rep_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE, title_size = title_size) +
    ggplot2::coord_fixed(clip = "off")
  
  add_umap_compass(p, hjust_x = -0.02)
}

# Collaborator helper: make_stage_highlight_plot
make_stage_highlight_plot <- function(obj, stage_col, stage_name, reduction_use, stage_colors,
                                      pt.size = 0.6, other_col = "grey85",
                                      title_size = 16,
                                      compass_anchor_frac = c(0.01, 0.01),
                                      compass_hjust_x = -0.02,
                                      compass_hjust_y = -0.02) {
  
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
    ggplot2::ggtitle(stage_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(
    p,
    anchor_frac = compass_anchor_frac,
    hjust_x = compass_hjust_x
  )
}

# Collaborator helper: make_fullheight_legend_plot_compact
make_fullheight_legend_plot_compact <- function(
    p,
    legend_barwidth_in = 0.22,
    legend_relwidth = 0.12,
    right_pad_pt = 10,
    left_nudge_pt = -15,
    legend_height_npc = 0.75   # 👈 reduced from 1.75 → ~2/3
) {
  
  # Main plot (no legend)
  p_main <- p +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(0, left_nudge_pt, 0, 0)
    )
  
  # Legend plot (compact)
  p_leg <- p +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::theme(
      legend.position   = "right",
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      legend.spacing.x  = grid::unit(0, "pt"),
      plot.margin       = ggplot2::margin(0, right_pad_pt, 0, 0)
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_colorbar(
        barheight = grid::unit(legend_height_npc, "npc"),
        barwidth  = grid::unit(legend_barwidth_in, "in")
      ),
      fill = ggplot2::guide_colorbar(
        barheight = grid::unit(legend_height_npc, "npc"),
        barwidth  = grid::unit(legend_barwidth_in, "in")
      )
    )
  
  g <- ggplot2::ggplotGrob(p_leg)
  idx <- which(vapply(g$grobs, function(x) x$name, character(1)) == "guide-box")
  if (length(idx) == 0) stop("No legend found in plot.")
  leg <- g$grobs[[idx[1]]]
  
  cowplot::plot_grid(
    p_main, leg,
    ncol = 2,
    rel_widths = c(1, legend_relwidth),
    align = "h",
    axis = "tb"
  )
}

# Collaborator helper: make_highlight_plot
make_highlight_plot <- function(
    obj,
    group_col,
    group_name,
    reduction_use,
    group_colors,
    pt.size = 0.6,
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
    ggplot2::ggtitle(group_name) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}

# Collaborator helper: make_highlight_plot_vector
make_highlight_plot_vector <- function(
    obj,
    group_col,
    group_names,
    reduction_use,
    group_colors,
    pt.size = 0.6,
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
    ggplot2::ggtitle(title) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}

# Collaborator helper: make_highlight_plot_halo
make_highlight_plot_halo <- function(
    obj,
    group_col,
    group_names,
    reduction_use,
    group_colors,
    pt.size = 0.6,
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
      ggplot2::aes(x = x, y = y, label = cluster),
      bg.color = halo_fill,
      bg.r = halo_r,
      color = "black",
      fontface = "bold",
      size = 6
    ) +
    ggplot2::ggtitle(title) +
    theme_no_axes +
    clean_umap_theme(legend_pos = "none", title = TRUE) +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = title_size, face = "bold")
    )
  
  add_umap_compass(p, hjust_x = -0.02)
}

# Collaborator helper: add_halo_labels_2
add_halo_labels_2 <- function(obj, p, reduction, cluster_col = NULL,
                            fun = median, size = 3, label_nudges = NULL) {
  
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
      inherit.aes = FALSE,
      ggplot2::aes(x = x, y = y, label = cluster),
      colour = "black",
      bg.colour = "white",
      bg.r = 0.25,
      size = size,
      fontface = "bold"
    )
}

# Collaborator helper: make_stage_highlight_grid
make_stage_highlight_grid <- function(
    obj,
    stage_col,
    stage_levels = NULL,
    reduction_use,
    stage_colors,
    ncol = 2,
    pt.size = 0.6,
    other_col = "grey85",
    title_size = 16,
    out_file = NULL,
    width = 8,
    height = 9,
    dpi = 300
) {
  stopifnot(inherits(obj, "Seurat"))
  stopifnot(stage_col %in% colnames(obj@meta.data))
  
  if (is.null(stage_levels)) {
    stage_levels <- unique(as.character(obj@meta.data[[stage_col]]))
  }
  stage_levels <- as.character(stage_levels)
  
  missing_colors <- setdiff(stage_levels, names(stage_colors))
  if (length(missing_colors) > 0) {
    stop("Missing colors for stages: ", paste(missing_colors, collapse = ", "))
  }
  
  stage_plots <- lapply(stage_levels, function(stg) {
    make_stage_highlight_plot(
      obj = obj,
      stage_col = stage_col,
      stage_name = stg,
      reduction_use = reduction_use,
      stage_colors = stage_colors,
      pt.size = pt.size,
      other_col = other_col,
      title_size = title_size
    )
  })
  
  grid <- patchwork::wrap_plots(stage_plots, ncol = ncol)
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(
      filename = out_file,
      plot = grid,
      width = width,
      height = height,
      dpi = dpi,
      bg = "white"
    )
  }
  
  grid
}

style_atlas_umap <- function(
    p,
    title = NULL,
    legend_pos = "right",
    title_size = 14,
    anchor_frac = c(0.05, 0.05)
) {

  p <- p +
    ggtitle(title) +
    theme_no_axes +
    clean_umap_theme(
      legend_pos = legend_pos,
      title = !is.null(title),
      title_size = title_size
    ) +
    coord_equal(clip = "off")

  add_umap_compass(
    p,
    anchor_frac = anchor_frac,
    arrow_frac = 0.096,
    hjust_x = -0.02
  )
}
