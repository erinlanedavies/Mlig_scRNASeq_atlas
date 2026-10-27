library(diptest)
library(mousetrap)
library(mixtools)

# input data (subset to visualize by stage)
subset_srt_0_1_days <- subset(srt, subset = Stage == "0-1_days")
subset_srt_3_days <- subset(srt, subset = Stage == "3_days")
subset_srt_7_days <- subset(srt, subset = Stage == "7_days")
subset_srt_Adult <- subset(srt, subset = Stage == "Adult")

data_mito_0_1_days <- subset_srt_0_1_days$percent.mito
data_mito_3_days <- subset_srt_3_days$percent.mito
data_mito_7_days <- subset_srt_7_days$percent.mito
data_mito_Adult <- subset_srt_Adult$percent.mito

data_nFeatures_0_1_days <- subset_srt_0_1_days$nFeature_RNA
data_nFeatures_3_days <- subset_srt_3_days$nFeature_RNA
data_nFeatures_7_days <- subset_srt_7_days$nFeature_RNA
data_nFeatures_Adult <- subset_srt_Adult$nFeature_RNA

data_nCount_0_1_days <- subset_srt_0_1_days$nCount_RNA
data_nCount_3_days <- subset_srt_3_days$nCount_RNA
data_nCount_7_days <- subset_srt_7_days$nCount_RNA
data_nCount_Adult <- subset_srt_Adult$nCount_RNA

plot_bimodality <- function(
    x,
    bins = 30,
    title = NULL,
    xlab = "Value",
    x_min = NULL,
    x_max = NULL,
    y_max = NULL,
    ncol = 3,
    common_y_scale = TRUE,
    colors = c("#D55E00", "#0072B2"),
    histogram_fill = "grey80",
    histogram_alpha = 0.6,
    overlap_fill = "#9467BD",
    overlap_alpha = 0.35,
    density_adjust = 1,
    base_size = 12,
    show_statistics = TRUE,
    show_component_labels = TRUE,
    show_overlap = TRUE,
    show_mean_lines = TRUE,
    seed = 123
) {
  
  # -------------------------------------------------------
  # 1. Dependencies
  # -------------------------------------------------------
  
  required_packages <- c(
    "ggplot2", "diptest", "mousetrap",
    "mixtools", "patchwork"
  )
  
  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]
  
  if (length(missing_packages) > 0) {
    stop(
      "Missing packages: ",
      paste(missing_packages, collapse = ", ")
    )
  }
  
  # -------------------------------------------------------
  # 2. Validate and organize input
  # -------------------------------------------------------
  
  if (is.numeric(x) && is.atomic(x)) {
    x <- list(Dataset_1 = x)
  }
  
  if (!is.list(x) || length(x) == 0) {
    stop("'x' must be a numeric vector or a list of numeric vectors.")
  }
  
  if (is.null(names(x))) {
    names(x) <- rep("", length(x))
  }
  
  missing_names <- is.na(names(x)) | names(x) == ""
  
  names(x)[missing_names] <- paste0(
    "Dataset_", which(missing_names)
  )
  
  names(x) <- make.unique(names(x))
  
  if (length(colors) != 2) {
    stop("'colors' must contain exactly two colors.")
  }
  
  if (
    length(bins) != 1 ||
    !is.numeric(bins) ||
    !is.finite(bins) ||
    bins < 1 ||
    bins != as.integer(bins)
  ) {
    stop("'bins' must be a positive integer.")
  }
  
  if (
    length(ncol) != 1 ||
    !is.numeric(ncol) ||
    !is.finite(ncol) ||
    ncol < 1 ||
    ncol != as.integer(ncol)
  ) {
    stop("'ncol' must be a positive integer.")
  }
  
  for (nm in names(x)) {
    
    if (!is.numeric(x[[nm]])) {
      stop("Dataset '", nm, "' is not numeric.")
    }
    
    x[[nm]] <- x[[nm]][is.finite(x[[nm]])]
    
    if (
      length(x[[nm]]) < 10 ||
      length(unique(x[[nm]])) < 3
    ) {
      stop(
        "Dataset '", nm,
        "' must have at least 10 finite values ",
        "and 3 unique values."
      )
    }
  }
  
  # -------------------------------------------------------
  # 3. Preserve random-number generator state
  # -------------------------------------------------------
  
  had_seed <- exists(
    ".Random.seed",
    envir = .GlobalEnv,
    inherits = FALSE
  )
  
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  
  set.seed(seed)
  
  # -------------------------------------------------------
  # 4. Fit Gaussian mixture to each dataset
  # -------------------------------------------------------
  
  fits <- list()
  
  for (nm in names(x)) {
    
    values <- x[[nm]]
    
    dip_result <- diptest::dip.test(values)
    
    bc <- mousetrap::bimodality_coefficient(values)
    
    mix_model <- mixtools::normalmixEM(
      values,
      k = 2,
      maxit = 1000,
      epsilon = 1e-08,
      verb = FALSE
    )
    
    if (
      any(!is.finite(mix_model$mu)) ||
      any(!is.finite(mix_model$sigma)) ||
      any(mix_model$sigma <= 0) ||
      any(!is.finite(mix_model$lambda)) ||
      any(mix_model$lambda <= 0)
    ) {
      stop(
        "Gaussian mixture fitting failed for dataset: ",
        nm
      )
    }
    
    ord <- order(mix_model$mu)
    
    mu <- mix_model$mu[ord]
    sigma <- mix_model$sigma[ord]
    lambda <- mix_model$lambda[ord]
    
    # Normalized Gaussian overlap
    overlap <- stats::integrate(
      function(z) {
        pmin(
          stats::dnorm(z, mu[1], sigma[1]),
          stats::dnorm(z, mu[2], sigma[2])
        )
      },
      lower = -Inf,
      upper = Inf,
      subdivisions = 1000L,
      rel.tol = 1e-8
    )$value
    
    # Weighted overlap = minimum classification error
    weighted_overlap <- stats::integrate(
      function(z) {
        pmin(
          lambda[1] * stats::dnorm(z, mu[1], sigma[1]),
          lambda[2] * stats::dnorm(z, mu[2], sigma[2])
        )
      },
      lower = -Inf,
      upper = Inf,
      subdivisions = 1000L,
      rel.tol = 1e-8
    )$value
    
    fits[[nm]] <- list(
      values = values,
      model = mix_model,
      mu = mu,
      sigma = sigma,
      lambda = lambda,
      dip_test = dip_result,
      bimodality_coefficient = bc,
      overlap_coefficient = overlap,
      weighted_overlap = weighted_overlap,
      classification_error = weighted_overlap
    )
  }
  
  # -------------------------------------------------------
  # 5. Determine common x-axis limits
  # -------------------------------------------------------
  
  auto_x_min <- min(vapply(
    fits,
    function(z) {
      min(
        min(z$values),
        min(z$mu - 4 * z$sigma)
      )
    },
    numeric(1)
  ))
  
  auto_x_max <- max(vapply(
    fits,
    function(z) {
      max(
        max(z$values),
        max(z$mu + 4 * z$sigma)
      )
    },
    numeric(1)
  ))
  
  plot_x_min <- if (is.null(x_min)) {
    auto_x_min
  } else {
    x_min
  }
  
  plot_x_max <- if (is.null(x_max)) {
    auto_x_max
  } else {
    x_max
  }
  
  if (
    length(plot_x_min) != 1 ||
    length(plot_x_max) != 1 ||
    !is.numeric(plot_x_min) ||
    !is.numeric(plot_x_max) ||
    !is.finite(plot_x_min) ||
    !is.finite(plot_x_max) ||
    plot_x_min >= plot_x_max
  ) {
    stop("Invalid x-axis limits.")
  }
  
  if (!is.null(y_max) &&
      (length(y_max) != 1 ||
       !is.numeric(y_max) ||
       !is.finite(y_max) ||
       y_max <= 0)) {
    stop("'y_max' must be NULL or a positive finite number.")
  }
  
  # Common histogram bin width and alignment
  bin_width <- (plot_x_max - plot_x_min) / bins
  
  # -------------------------------------------------------
  # 6. Common plot settings
  # -------------------------------------------------------
  
  component_colors <- c(
    "Component 1" = colors[1],
    "Component 2" = colors[2],
    "Mixture" = "black"
  )
  
  common_theme <- ggplot2::theme_classic(
    base_size = base_size
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        color = "grey35"
      ),
      legend.position = "top",
      plot.caption = ggplot2::element_text(
        size = base_size * 0.75,
        color = "grey30",
        hjust = 0.5,
        lineheight = 1.3,
        margin = ggplot2::margin(t = 10)
      )
    )
  
  # -------------------------------------------------------
  # 7. Create individual plots
  # -------------------------------------------------------
  
  density_plots <- list()
  mixture_plots <- list()
  statistics_list <- list()
  components_list <- list()
  density_data <- list()
  
  for (nm in names(fits)) {
    
    fit <- fits[[nm]]
    
    values <- fit$values
    mu <- fit$mu
    sigma <- fit$sigma
    lambda <- fit$lambda
    
    plot_df <- data.frame(x = values)
    
    # -------------------------------------------
    # 7.1 Calculate component density curves
    # -------------------------------------------
    
    x_grid <- seq(
      plot_x_min,
      plot_x_max,
      length.out = 2000
    )
    
    component_1 <- lambda[1] * stats::dnorm(
      x_grid, mu[1], sigma[1]
    )
    
    component_2 <- lambda[2] * stats::dnorm(
      x_grid, mu[2], sigma[2]
    )
    
    mixture <- component_1 + component_2
    
    overlap_density <- pmin(
      component_1, component_2
    )
    
    density_df <- data.frame(
      x = x_grid,
      Component_1 = component_1,
      Component_2 = component_2,
      Mixture = mixture,
      Overlap = overlap_density
    )
    
    density_data[[nm]] <- density_df
    
    # -------------------------------------------
    # 7.2 Component annotations
    # -------------------------------------------
    
    component_labels <- data.frame(
      mean = mu,
      sd = sigma,
      proportion = lambda,
      component = c("Component 1", "Component 2"),
      peak_density = lambda / (sigma * sqrt(2 * pi))
    )
    
    component_labels$label <- sprintf(
      "Mean = %.2f\nProportion = %.1f%%",
      mu,
      100 * lambda
    )
    
    component_labels$y <- (
      component_labels$peak_density +
        max(mixture) * 0.08
    )
    
    # -------------------------------------------
    # 7.3 Statistical annotations
    # -------------------------------------------
    
    dip_result <- fit$dip_test
    
    stats_label <- sprintf(
      paste0(
        "Dip test: D = %.4f, p = %s\n",
        "Bimodality coefficient = %.3f\n",
        "Gaussian overlap = %.1f%%  |  ",
        "Weighted overlap / Bayes error = %.1f%%"
      ),
      unname(dip_result$statistic),
      format.pval(
        dip_result$p.value,
        digits = 3,
        eps = 0.001
      ),
      fit$bimodality_coefficient,
      100 * fit$overlap_coefficient,
      100 * fit$weighted_overlap
    )
    
    # -------------------------------------------
    # 7.4 Histogram + kernel density
    # -------------------------------------------
    
    p1 <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = x)
    ) +
      
      ggplot2::geom_histogram(
        ggplot2::aes(
          y = ggplot2::after_stat(density)
        ),
        binwidth = bin_width,
        boundary = plot_x_min,
        fill = histogram_fill,
        color = "white",
        alpha = histogram_alpha
      ) +
      
      ggplot2::geom_density(
        color = "#333333",
        linewidth = 1.2,
        adjust = density_adjust
      ) +
      
      ggplot2::labs(
        title = nm,
        x = xlab,
        y = "Density"
      ) +
      
      common_theme
    
    density_plots[[nm]] <- p1
    
    # -------------------------------------------
    # 7.5 Histogram + Gaussian mixture
    # -------------------------------------------
    
    p2 <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = x)
    ) +
      
      ggplot2::geom_histogram(
        ggplot2::aes(
          y = ggplot2::after_stat(density)
        ),
        binwidth = bin_width,
        boundary = plot_x_min,
        fill = histogram_fill,
        color = "white",
        alpha = histogram_alpha
      )
    
    # Shaded overlap
    if (show_overlap) {
      
      p2 <- p2 +
        ggplot2::geom_area(
          data = density_df,
          ggplot2::aes(
            x = x,
            y = Overlap
          ),
          fill = overlap_fill,
          alpha = overlap_alpha,
          inherit.aes = FALSE
        )
    }
    
    # Component curves and combined mixture
    p2 <- p2 +
      
      ggplot2::geom_line(
        data = density_df,
        ggplot2::aes(
          x = x,
          y = Component_1,
          color = "Component 1"
        ),
        linewidth = 1.1,
        inherit.aes = FALSE
      ) +
      
      ggplot2::geom_line(
        data = density_df,
        ggplot2::aes(
          x = x,
          y = Component_2,
          color = "Component 2"
        ),
        linewidth = 1.1,
        inherit.aes = FALSE
      ) +
      
      ggplot2::geom_line(
        data = density_df,
        ggplot2::aes(
          x = x,
          y = Mixture,
          color = "Mixture"
        ),
        linewidth = 1.3,
        linetype = "dashed",
        inherit.aes = FALSE
      )
    
    # Mean lines ending at each Gaussian peak
    if (show_mean_lines) {
      
      p2 <- p2 +
        ggplot2::geom_segment(
          data = component_labels,
          ggplot2::aes(
            x = mean,
            xend = mean,
            y = 0,
            yend = peak_density,
            color = component
          ),
          linetype = "dotted",
          linewidth = 0.9,
          inherit.aes = FALSE
        )
    }
    
    # Mean and proportion annotations
    if (show_component_labels) {
      
      p2 <- p2 +
        ggplot2::geom_text(
          data = component_labels,
          ggplot2::aes(
            x = mean,
            y = y,
            label = label,
            color = component
          ),
          size = 3.4,
          fontface = "bold",
          lineheight = 1.2,
          show.legend = FALSE,
          inherit.aes = FALSE
        )
    }
    
    p2 <- p2 +
      
      ggplot2::scale_color_manual(
        values = component_colors,
        breaks = c(
          "Component 1",
          "Component 2",
          "Mixture"
        )
      ) +
      
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(
          mult = c(0, 0.20)
        )
      ) +
      
      ggplot2::labs(
        title = nm,
        x = xlab,
        y = "Density",
        color = NULL
      ) +
      
      common_theme
    
    if (show_statistics) {
      p2 <- p2 +
        ggplot2::labs(
          caption = stats_label
        )
    }
    
    mixture_plots[[nm]] <- p2
    
    # -------------------------------------------
    # 7.6 Store statistics
    # -------------------------------------------
    
    statistics_list[[nm]] <- data.frame(
      dataset = nm,
      n = length(values),
      dip_statistic = unname(
        dip_result$statistic
      ),
      dip_p_value = dip_result$p.value,
      bimodality_coefficient =
        fit$bimodality_coefficient,
      gaussian_overlap =
        fit$overlap_coefficient,
      weighted_overlap =
        fit$weighted_overlap,
      classification_error =
        fit$classification_error,
      mixture_loglik = tail(
        fit$model$loglik, 1
      )
    )
    
    components_list[[nm]] <- data.frame(
      dataset = nm,
      component = c(
        "Component 1",
        "Component 2"
      ),
      mean = mu,
      sd = sigma,
      proportion = lambda,
      peak_density =
        component_labels$peak_density
    )
  }
  
  # -------------------------------------------------------
  # 8. Apply shared axis limits
  # -------------------------------------------------------
  
  # Obtain the largest visible layer height across plots.
  # This includes histogram bars and component annotations.
  get_plot_max <- function(p) {
    
    built <- ggplot2::ggplot_build(p)
    
    ymax <- vapply(
      built$data,
      function(layer) {
        
        candidates <- numeric(0)
        
        for (field in c("y", "yend", "ymax")) {
          if (field %in% names(layer)) {
            candidates <- c(
              candidates,
              layer[[field]]
            )
          }
        }
        
        candidates <- candidates[
          is.finite(candidates)
        ]
        
        if (length(candidates) == 0) {
          return(0)
        }
        
        max(candidates)
        
      },
      numeric(1)
    )
    
    max(ymax, 0)
  }
  
  density_y_max <- NULL
  mixture_y_max <- NULL
  
  if (common_y_scale) {
    
    density_y_max <- max(
      vapply(
        density_plots,
        get_plot_max,
        numeric(1)
      )
    ) * 1.12
    
    mixture_y_max <- max(
      vapply(
        mixture_plots,
        get_plot_max,
        numeric(1)
      )
    ) * 1.12
  }
  
  # Explicit y_max overrides automatically calculated limits
  if (!is.null(y_max)) {
    density_y_max <- y_max
    mixture_y_max <- y_max
  }
  
  for (nm in names(fits)) {
    
    density_plots[[nm]] <- density_plots[[nm]] +
      ggplot2::coord_cartesian(
        xlim = c(plot_x_min, plot_x_max),
        ylim = if (is.null(density_y_max)) {
          NULL
        } else {
          c(0, density_y_max)
        },
        expand = FALSE
      )
    
    mixture_plots[[nm]] <- mixture_plots[[nm]] +
      ggplot2::coord_cartesian(
        xlim = c(plot_x_min, plot_x_max),
        ylim = if (is.null(mixture_y_max)) {
          NULL
        } else {
          c(0, mixture_y_max)
        },
        expand = FALSE
      )
  }
  
  # -------------------------------------------------------
  # 9. Combine plots
  # -------------------------------------------------------
  
  density_title <- if (is.null(title)) {
    "Histogram and kernel density"
  } else {
    paste0(title, " — Kernel density")
  }
  
  mixture_title <- if (is.null(title)) {
    "Two-component Gaussian mixture models"
  } else {
    paste0(title, " — Gaussian mixtures")
  }
  
  combined_density <- patchwork::wrap_plots(
    density_plots,
    ncol = ncol
  ) +
    patchwork::plot_annotation(
      title = density_title
    )
  
  combined_mixture <- patchwork::wrap_plots(
    mixture_plots,
    ncol = ncol
  ) +
    patchwork::plot_annotation(
      title = mixture_title
    )
  
  # -------------------------------------------------------
  # 10. Return results
  # -------------------------------------------------------
  
  statistics <- do.call(
    rbind,
    statistics_list
  )
  
  components <- do.call(
    rbind,
    components_list
  )
  
  rownames(statistics) <- NULL
  rownames(components) <- NULL
  
  return(
    list(
      plot_density = combined_density,
      plot_mixture = combined_mixture,
      density_plots = density_plots,
      mixture_plots = mixture_plots,
      statistics = statistics,
      components = components,
      fits = fits,
      density_data = density_data,
      x_limits = c(plot_x_min, plot_x_max),
      density_y_max = density_y_max,
      mixture_y_max = mixture_y_max
    )
  )
}

mito_list <- list("0/1 day" = data_mito_0_1_days,
                  "3 days" = data_mito_3_days,
                  "7 days" = data_mito_7_days,
                  "Adult" = data_mito_Adult
)

nFeature_list <- list("0/1 day" = data_nFeatures_0_1_days,
                      "3 days" = data_nFeatures_3_days,
                      "7 days" = data_nFeatures_7_days,
                      "Adult" = data_nFeatures_Adult
)

nCount_list <- list("0/1 day" = data_nCount_0_1_days,
                    "3 days" = data_nCount_3_days,
                    "7 days" = data_nCount_7_days,
                    "Adult" = data_nCount_Adult
)

plot_mito <- plot_bimodality(mito_list, ncol = 2)

pdf("~/Histogram_stage.pdf", width = 15, height = 15)
plot_mito$plot_mixture
dev.off()

srt_list <- SplitObject(srt, split.by = "sample_id")

mito_list_sample_id <- lapply(srt_list, function(obj) obj[["percent.mito"]][, 1])

plot_mito_sample_ID <- plot_bimodality(mito_list_sample_id, ncol = 3)

pdf("~/Histogram_library.pdf", width = 25, height = 30)
plot_mito_sample_ID$plot_mixture
dev.off()

plot_nFeature <- plot_bimodality(nFeature_list, ncol = 2)

plot_nCount <- plot_bimodality(nCount_list, ncol = 2)

plot_0_1_days <- plot_bimodality(data_0_1_days, title = "0/1 days")
plot_3_days <- plot_bimodality(data_3_days, title = "3 days")
plot_7_days <- plot_bimodality(data_7_days, title = "7 days")
plot_Adult <- plot_bimodality(data_Adult, title = "Adult")

p1 <- (plot_0_1_days$plot_density + plot_3_days$plot_density) / (plot_7_days$plot_density + plot_Adult$plot_density)

p2 <- (plot_0_1_days$plot_mixture + plot_3_days$plot_mixture) / (plot_7_days$plot_mixture + plot_Adult$plot_mixture)

pdf("~/histogram.pdf", width = 40, height = 40)
p1
dev.off()


pdf("~/histogram2.pdf", width = 15, height = 15)
p2
dev.off()


plot_0_1_days <- plot_bimodality(data_nFeatures_0_1_days, title = "0/1 days")
plot_3_days <- plot_bimodality(data_nFeatures_3_days, title = "3 days")
plot_7_days <- plot_bimodality(data_nFeatures_7_days, title = "7 days")
plot_Adult <- plot_bimodality(data_nFeatures_Adult, title = "Adult")

p1 <- (plot_0_1_days$plot_density + plot_3_days$plot_density) / (plot_7_days$plot_density + plot_Adult$plot_density)

p2 <- (plot_0_1_days$plot_mixture + plot_3_days$plot_mixture) / (plot_7_days$plot_mixture + plot_Adult$plot_mixture)




plot_0_1_days <- plot_bimodality(data_nCount_0_1_days, title = "0/1 days")
plot_3_days <- plot_bimodality(data_nCount_3_days, title = "3 days")
plot_7_days <- plot_bimodality(data_nCount_7_days, title = "7 days")
plot_Adult <- plot_bimodality(data_nCount_Adult, title = "Adult")

p1 <- (plot_0_1_days$plot_density + plot_3_days$plot_density) / (plot_7_days$plot_density + plot_Adult$plot_density)

p2 <- (plot_0_1_days$plot_mixture + plot_3_days$plot_mixture) / (plot_7_days$plot_mixture + plot_Adult$plot_mixture)



## Density plots
plot_pairwise_density <- function(
    df,
    columns = NULL,
    density_type = c("both", "filled", "contour", "raster"),
    show_points = FALSE,
    point_alpha = 0.15,
    point_size = 0.5,
    bins = 10,
    adjust = 1,
    palette = "viridis",
    show_correlation = TRUE,
    cor_method = c("pearson", "spearman"),
    triangle = c("lower", "upper", "all"),
    common_scales = TRUE,
    axis_limits = NULL,
    base_size = 12,
    ncol = 3,
    title = "Pairwise 2D density plots"
) {
  
  # -------------------------------------------------------
  # 1. Dependencies
  # -------------------------------------------------------
  
  required_packages <- c("ggplot2", "patchwork")
  
  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]
  
  if (length(missing_packages) > 0) {
    stop(
      "Missing packages: ",
      paste(missing_packages, collapse = ", ")
    )
  }
  
  density_type <- match.arg(density_type)
  cor_method <- match.arg(cor_method)
  triangle <- match.arg(triangle)
  
  # -------------------------------------------------------
  # 2. Organize input
  # -------------------------------------------------------
  
  # Backward compatibility: accept one data frame
  if (is.data.frame(df)) {
    df <- list(Dataset_1 = df)
  }
  
  if (!is.list(df) || length(df) == 0) {
    stop(
      "'df' must be a data frame or ",
      "a list of data frames."
    )
  }
  
  if (!all(vapply(df, is.data.frame, logical(1)))) {
    stop("Every list element must be a data frame.")
  }
  
  # Assign names to unnamed datasets
  if (is.null(names(df))) {
    names(df) <- rep("", length(df))
  }
  
  missing_names <- is.na(names(df)) | names(df) == ""
  
  names(df)[missing_names] <- paste0(
    "Dataset_", which(missing_names)
  )
  
  names(df) <- make.unique(names(df))
  
  # -------------------------------------------------------
  # 3. Select variables
  # -------------------------------------------------------
  
  if (is.null(columns)) {
    
    # Select numeric columns shared by all datasets
    common_columns <- Reduce(
      intersect,
      lapply(df, names)
    )
    
    columns <- common_columns[
      vapply(
        common_columns,
        function(nm) {
          all(vapply(
            df,
            function(d) is.numeric(d[[nm]]),
            logical(1)
          ))
        },
        logical(1)
      )
    ]
  }
  
  if (length(columns) < 2) {
    stop("At least two common numeric columns are required.")
  }
  
  if (anyDuplicated(columns)) {
    stop("'columns' contains duplicated variable names.")
  }
  
  for (nm in names(df)) {
    
    if (!all(columns %in% names(df[[nm]]))) {
      stop(
        "Dataset '", nm,
        "' does not contain all selected columns."
      )
    }
    
    if (!all(vapply(
      df[[nm]][columns],
      is.numeric,
      logical(1)
    ))) {
      stop(
        "All selected columns must be numeric in dataset: ",
        nm
      )
    }
  }
  
  # -------------------------------------------------------
  # 4. Validate arguments
  # -------------------------------------------------------
  
  if (
    length(bins) != 1 ||
    !is.numeric(bins) ||
    !is.finite(bins) ||
    bins < 2 ||
    bins != as.integer(bins)
  ) {
    stop("'bins' must be an integer >= 2.")
  }
  
  if (
    length(adjust) != 1 ||
    !is.numeric(adjust) ||
    !is.finite(adjust) ||
    adjust <= 0
  ) {
    stop("'adjust' must be positive.")
  }
  
  if (
    length(ncol) != 1 ||
    !is.numeric(ncol) ||
    !is.finite(ncol) ||
    ncol < 1 ||
    ncol != as.integer(ncol)
  ) {
    stop("'ncol' must be a positive integer.")
  }
  
  # -------------------------------------------------------
  # 5. Determine axis limits
  # -------------------------------------------------------
  
  # Each variable gets the same limits across datasets,
  # but different variables have independent limits.
  
  variable_limits <- list()
  
  for (variable in columns) {
    
    values <- unlist(
      lapply(df, function(d) d[[variable]]),
      use.names = FALSE
    )
    
    values <- values[is.finite(values)]
    
    if (length(values) == 0) {
      stop(
        "No finite values found for variable: ",
        variable
      )
    }
    
    variable_limits[[variable]] <- range(values)
  }
  
  # Optional manual axis limits.
  # Example:
  # axis_limits = list(
  #   data_mito_Adult = c(0, 100),
  #   data_nCount_Adult = c(0, 50000)
  # )
  
  if (!is.null(axis_limits)) {
    
    if (!is.list(axis_limits) ||
        is.null(names(axis_limits))) {
      stop("'axis_limits' must be a named list.")
    }
    
    unknown <- setdiff(
      names(axis_limits),
      columns
    )
    
    if (length(unknown) > 0) {
      stop(
        "Unknown variables in axis_limits: ",
        paste(unknown, collapse = ", ")
      )
    }
    
    for (variable in names(axis_limits)) {
      
      lim <- axis_limits[[variable]]
      
      if (
        !is.numeric(lim) ||
        length(lim) != 2 ||
        any(!is.finite(lim)) ||
        lim[1] >= lim[2]
      ) {
        stop(
          "Invalid axis limits for: ",
          variable
        )
      }
      
      variable_limits[[variable]] <- lim
    }
  }
  
  # -------------------------------------------------------
  # 6. Generate pairwise combinations
  # -------------------------------------------------------
  
  pairs <- expand.grid(
    x = columns,
    y = columns,
    stringsAsFactors = FALSE
  )
  
  pairs$x_index <- match(pairs$x, columns)
  pairs$y_index <- match(pairs$y, columns)
  
  if (triangle == "lower") {
    
    pairs <- pairs[
      pairs$y_index > pairs$x_index,
      ,
      drop = FALSE
    ]
    
  } else if (triangle == "upper") {
    
    pairs <- pairs[
      pairs$y_index < pairs$x_index,
      ,
      drop = FALSE
    ]
    
  } else {
    
    pairs <- pairs[
      pairs$x_index != pairs$y_index,
      ,
      drop = FALSE
    ]
  }
  
  rownames(pairs) <- NULL
  
  # Unique identifiers for each variable pair
  pairs$pair_id <- paste(
    pairs$x,
    pairs$y,
    sep = "_vs_"
  )
  
  # -------------------------------------------------------
  # 7. Initialize output containers
  # -------------------------------------------------------
  
  individual_plots <- list()
  statistics_list <- list()
  
  plots_by_dataset <- setNames(
    vector("list", length(df)),
    names(df)
  )
  
  plots_by_pair <- setNames(
    vector("list", nrow(pairs)),
    pairs$pair_id
  )
  
  for (nm in names(df)) {
    individual_plots[[nm]] <- list()
  }
  
  # -------------------------------------------------------
  # 8. Generate individual plots
  # -------------------------------------------------------
  
  for (dataset_name in names(df)) {
    
    dataset <- df[[dataset_name]]
    
    for (i in seq_len(nrow(pairs))) {
      
      xvar <- pairs$x[i]
      yvar <- pairs$y[i]
      pair_id <- pairs$pair_id[i]
      
      # -------------------------------------------
      # 8.1 Prepare observations
      # -------------------------------------------
      
      plot_df <- data.frame(
        x = dataset[[xvar]],
        y = dataset[[yvar]]
      )
      
      plot_df <- plot_df[
        is.finite(plot_df$x) &
          is.finite(plot_df$y),
        ,
        drop = FALSE
      ]
      
      if (
        nrow(plot_df) < 3 ||
        length(unique(plot_df$x)) < 2 ||
        length(unique(plot_df$y)) < 2 ||
        !is.finite(stats::sd(plot_df$x)) ||
        !is.finite(stats::sd(plot_df$y)) ||
        stats::sd(plot_df$x) == 0 ||
        stats::sd(plot_df$y) == 0
      ) {
        
        warning(
          sprintf(
            "Skipping %s: %s vs %s (insufficient variation).",
            dataset_name,
            yvar,
            xvar
          )
        )
        
        next
      }
      
      # -------------------------------------------
      # 8.2 Calculate correlation
      # -------------------------------------------
      
      correlation <- suppressWarnings(
        stats::cor(
          plot_df$x,
          plot_df$y,
          method = cor_method
        )
      )
      
      # -------------------------------------------
      # 8.3 Initialize plot
      # -------------------------------------------
      
      p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = x, y = y)
      )
      
      # -------------------------------------------
      # 8.4 Filled density contours
      # -------------------------------------------
      
      if (density_type %in% c("filled", "both")) {
        
        p <- p +
          
          ggplot2::stat_density_2d_filled(
            ggplot2::aes(
              fill = ggplot2::after_stat(level)
            ),
            bins = bins,
            adjust = adjust,
            contour_var = "density",
            alpha = 0.8,
            show.legend = FALSE
          ) +
          
          ggplot2::scale_fill_viridis_d(
            option = palette,
            guide = "none"
          )
      }
      
      # -------------------------------------------
      # 8.5 Continuous density raster
      # -------------------------------------------
      
      if (density_type == "raster") {
        
        p <- p +
          
          ggplot2::stat_density_2d(
            ggplot2::aes(
              fill = ggplot2::after_stat(density)
            ),
            geom = "raster",
            contour = FALSE,
            n = 200,
            adjust = adjust,
            show.legend = FALSE
          ) +
          
          ggplot2::scale_fill_viridis_c(
            option = palette,
            guide = "none"
          )
      }
      
      # -------------------------------------------
      # 8.6 Contour lines
      # -------------------------------------------
      
      if (density_type %in% c("contour", "both")) {
        
        p <- p +
          
          ggplot2::geom_density_2d(
            bins = bins,
            adjust = adjust,
            color = "black",
            linewidth = 0.35,
            alpha = 0.7
          )
      }
      
      # -------------------------------------------
      # 8.7 Optional scatterplot overlay
      # -------------------------------------------
      
      if (show_points) {
        
        p <- p +
          
          ggplot2::geom_point(
            size = point_size,
            alpha = point_alpha,
            color = "black"
          )
      }
      
      # -------------------------------------------
      # 8.8 Correlation annotation
      # -------------------------------------------
      
      if (
        show_correlation &&
        is.finite(correlation)
      ) {
        
        cor_label <- sprintf(
          "%s r = %.2f",
          ifelse(
            cor_method == "pearson",
            "Pearson",
            "Spearman"
          ),
          correlation
        )
        
        p <- p +
          
          ggplot2::annotate(
            "label",
            x = Inf,
            y = Inf,
            label = cor_label,
            hjust = 1.05,
            vjust = 1.2,
            size = 3,
            fill = "white",
            alpha = 0.85
          )
      }
      
      # -------------------------------------------
      # 8.9 Common axis scales
      # -------------------------------------------
      
      if (common_scales) {
        
        p <- p +
          
          ggplot2::coord_cartesian(
            xlim = variable_limits[[xvar]],
            ylim = variable_limits[[yvar]],
            expand = FALSE
          )
      }
      
      # -------------------------------------------
      # 8.10 Appearance
      # -------------------------------------------
      
      p <- p +
        
        ggplot2::labs(
          title = dataset_name,
          subtitle = paste(yvar, "vs", xvar),
          x = xvar,
          y = yvar
        ) +
        
        ggplot2::theme_classic(
          base_size = base_size
        ) +
        
        ggplot2::theme(
          plot.title = ggplot2::element_text(
            face = "bold",
            size = base_size
          ),
          plot.subtitle = ggplot2::element_text(
            size = base_size * 0.85,
            color = "grey35"
          ),
          plot.margin = ggplot2::margin(
            5, 5, 5, 5
          )
        )
      
      # -------------------------------------------
      # 8.11 Store individual plot
      # -------------------------------------------
      
      individual_plots[[dataset_name]][[pair_id]] <- p
      
      # -------------------------------------------
      # 8.12 Store statistics
      # -------------------------------------------
      
      statistics_list[[length(statistics_list) + 1]] <-
        data.frame(
          dataset = dataset_name,
          variable_x = xvar,
          variable_y = yvar,
          pair_id = pair_id,
          n = nrow(plot_df),
          correlation = correlation,
          method = cor_method
        )
    }
  }
  
  # -------------------------------------------------------
  # 9. Check generated plots
  # -------------------------------------------------------
  
  total_plots <- sum(
    vapply(
      individual_plots,
      length,
      integer(1)
    )
  )
  
  if (total_plots == 0) {
    stop("No valid pairwise comparisons could be plotted.")
  }
  
  # -------------------------------------------------------
  # 10. Combine plots by dataset
  # -------------------------------------------------------
  
  for (dataset_name in names(df)) {
    
    dataset_plots <- individual_plots[[dataset_name]]
    
    if (length(dataset_plots) == 0) {
      next
    }
    
    plots_by_dataset[[dataset_name]] <-
      patchwork::wrap_plots(
        dataset_plots,
        ncol = ncol
      ) +
      
      patchwork::plot_annotation(
        title = paste(
          title,
          "—",
          dataset_name
        )
      )
  }
  
  # -------------------------------------------------------
  # 11. Combine plots by variable pair
  # -------------------------------------------------------
  
  for (pair_id in pairs$pair_id) {
    
    pair_plots <- lapply(
      individual_plots,
      function(dataset_plots) {
        dataset_plots[[pair_id]]
      }
    )
    
    # Remove missing comparisons
    pair_plots <- Filter(
      Negate(is.null),
      pair_plots
    )
    
    if (length(pair_plots) == 0) {
      next
    }
    
    plots_by_pair[[pair_id]] <-
      patchwork::wrap_plots(
        pair_plots,
        ncol = ncol
      ) +
      
      patchwork::plot_annotation(
        title = pair_id
      )
  }
  
  # -------------------------------------------------------
  # 12. Create one combined figure
  # -------------------------------------------------------
  
  # Organize by variable pair, with datasets in columns.
  # This facilitates direct comparisons of the same
  # variable pair between datasets.
  
  all_plots <- list()
  
  for (pair_id in pairs$pair_id) {
    
    for (dataset_name in names(df)) {
      
      p <- individual_plots[[dataset_name]][[pair_id]]
      
      if (!is.null(p)) {
        all_plots[[length(all_plots) + 1]] <- p
      }
    }
  }
  
  combined_plot <- patchwork::wrap_plots(
    all_plots,
    ncol = length(df)
  ) +
    
    patchwork::plot_annotation(
      title = title
    )
  
  # -------------------------------------------------------
  # 13. Consolidate statistics
  # -------------------------------------------------------
  
  statistics <- do.call(
    rbind,
    statistics_list
  )
  
  rownames(statistics) <- NULL
  
  # -------------------------------------------------------
  # 14. Return results
  # -------------------------------------------------------
  
  return(
    list(
      plot = combined_plot,
      plots = individual_plots,
      plots_by_dataset = plots_by_dataset,
      plots_by_pair = plots_by_pair,
      statistics = statistics,
      pairs = pairs,
      variable_limits = variable_limits,
      datasets = names(df),
      columns = columns
    )
  )
}

df_0_1_days <- cbind(data_mito_0_1_days, log10(data_nCount_0_1_days), log10(data_nFeatures_0_1_days))
df_0_1_days <- as.data.frame(df_0_1_days)
colnames(df_0_1_days) <- c("% mito", "log10(nCount)", "log10(nFeature)")

df_3_days <- cbind(data_mito_3_days, log10(data_nCount_3_days), log10(data_nFeatures_3_days))
df_3_days <- as.data.frame(df_3_days)
colnames(df_3_days) <- c("% mito", "log10(nCount)", "log10(nFeature)")

df_7_days <- cbind(data_mito_7_days, log10(data_nCount_7_days), log10(data_nFeatures_7_days))
df_7_days <- as.data.frame(df_7_days)
colnames(df_7_days) <- c("% mito", "log10(nCount)", "log10(nFeature)")

df_Adult <- cbind(data_mito_Adult, log10(data_nCount_Adult), log10(data_nFeatures_Adult))
df_Adult <- as.data.frame(df_Adult)
colnames(df_Adult) <- c("% mito", "log10(nCount)", "log10(nFeature)")

list_density <- list("0/1 days" = df_0_1_days,
                     "3 days" = df_3_days,
                     "7 days" = df_7_days,
                     "Adult" = df_Adult)

p_density <- plot_pairwise_density(list_density, show_points = FALSE, common_scales = TRUE)

