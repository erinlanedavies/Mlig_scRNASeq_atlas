Neural_Subset <- readRDS("/data/Mlig_scRNA_Seq/Subset_SEH_No_Mito/Neural_Subset/Neural_integrated_merged.rds")
neural_subset <- Neural_Subset
# Folder containing the five CSVs
module_dir <- "/home/hogese/Excel_Spreadsheets/Matt_Markers_List/"

module_names <- c(
  "PCCs",
  "IFTA",
  "IFTB",
  "BBSome",
  "Rootletin",
  "Radial_head_spoke_proteins",
  "Axonemal_dyneins",
  "PAM",
  "NPY"
)

score_columns <- paste0(module_names, "_Score")

# Read each CSV and convert gene IDs to Seurat's naming format
cilia_modules <- setNames(
  lapply(module_names, function(module) {
    genes <- read.csv(
      file.path(module_dir, paste0(module, ".csv")),
      stringsAsFactors = FALSE
    )$gene
    
    genes <- trimws(genes)
    genes <- genes[!is.na(genes) & nzchar(genes)]
    genes <- gsub("_", "-", genes, fixed = TRUE)
    
    unique(genes)
  }),
  module_names
)
# Check which genes are present in the RNA assay
available_genes <- rownames(neural_subset[["RNA"]])

missing_genes <- lapply(
  cilia_modules,
  setdiff,
  y = available_genes
)

cilia_modules_used <- lapply(
  cilia_modules,
  intersect,
  y = available_genes
)

print(data.frame(
  Module = module_names,
  Genes_used = lengths(cilia_modules_used),
  Genes_missing = lengths(missing_genes)
))

# Inspect any missing gene IDs
print(missing_genes)

if (any(lengths(cilia_modules_used) == 0L)) {
  stop("At least one module has no matching genes in the RNA assay.")
}

# Add each module independently
for (module in module_names) {
  score_name <- paste0(module, "_Score")
  
  # Seurat appends "1" when scoring a single gene set
  if (paste0(score_name, "1") %in% colnames(neural_subset[[]])) {
    stop("Existing column would be overwritten: ", score_name, "1")
  }
  
  neural_subset <- AddModuleScore(
    object = neural_subset,
    features = list(cilia_modules_used[[module]]),
    assay = "RNA",
    slot = "data",
    name = score_name,
    search = FALSE,
    seed = 42
  )
  
  neural_subset[[score_name]] <- neural_subset[[paste0(score_name, "1")]][, 1]
  neural_subset[[paste0(score_name, "1")]] <- NULL
}

# View the five resulting score columns
head(neural_subset[[]][, score_columns, drop = FALSE])

library(Seurat)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(openxlsx)

set.seed(42)

# ------------------------------------------------------------
# 1. Settings — edit these paths and metadata/reduction names
# ------------------------------------------------------------

# Use the column containing your NEURAL subclusters
cluster_col <- "seurat_clusters"

# Use the existing neural-subset UMAP
reduction_use <- "sct_neural_umap"

output_dir <- file.path(
  "/home/hogese/NewAnalysisSEH",
  "res1.6_sub35_0.2_sub27_0.1",
  "Neural_Subset",
  "Cilia_Modules"
)

score_columns <- paste0(module_names, "_Score")

# TRUE recalculates/replaces these five scores within neural_subset.
# FALSE retains existing scores and calculates only missing scores.
recalculate_scores <- FALSE

plot_dir <- file.path(output_dir, "FeaturePlots")
excel_dir <- file.path(output_dir, "Excel")
csv_dir <- file.path(output_dir, "CSVs")

for (folder in c(plot_dir, excel_dir, csv_dir)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(
  "RNA" %in% Assays(neural_subset),
  cluster_col %in% names(neural_subset[[]]),
  !anyNA(neural_subset[[]][[cluster_col]]),
  reduction_use %in% Reductions(neural_subset),
  identical(
    rownames(Embeddings(neural_subset, reduction_use)),
    rownames(neural_subset[[]])
  )
)

# ------------------------------------------------------------
# 2. Prepare existing normalized RNA
#    No normalization, clustering, or UMAP is rerun
# ------------------------------------------------------------

DefaultAssay(neural_subset) <- "RNA"

if (inherits(neural_subset[["RNA"]], "Assay5")) {
  neural_subset <- JoinLayers(neural_subset, assay = "RNA")
}

stopifnot("data" %in% Layers(neural_subset[["RNA"]]))

available_genes <- rownames(neural_subset[["RNA"]])

# ------------------------------------------------------------
# 3. Read cilia modules and convert underscores to dashes
# ------------------------------------------------------------

cilia_modules <- setNames(
  lapply(module_names, function(module) {
    module_file <- file.path(module_dir, paste0(module, ".csv"))
    
    if (!file.exists(module_file)) {
      stop("Missing module file: ", module_file)
    }
    
    gene_table <- readr::read_csv(
      module_file,
      col_types = cols(.default = col_character()),
      show_col_types = FALSE
    )
    
    stopifnot("gene" %in% names(gene_table))
    
    genes <- trimws(gene_table$gene)
    genes <- genes[!is.na(genes) & nzchar(genes)]
    genes <- gsub("_", "-", genes, fixed = TRUE)
    
    unique(genes)
  }),
  module_names
)

missing_cilia_genes <- lapply(
  cilia_modules,
  setdiff,
  y = available_genes
)

cilia_modules_used <- lapply(
  cilia_modules,
  intersect,
  y = available_genes
)

cilia_overlap <- data.frame(
  module = module_names,
  requested = lengths(cilia_modules),
  present = lengths(cilia_modules_used),
  missing = lengths(missing_cilia_genes),
  row.names = NULL
)

cilia_gene_audit <- bind_rows(
  lapply(module_names, function(module) {
    genes <- cilia_modules[[module]]
    
    data.frame(
      module = rep(module, length(genes)),
      gene = genes,
      present_in_RNA = genes %in% available_genes
    )
  })
)

print(cilia_overlap)
print(missing_cilia_genes)

if (any(cilia_overlap$present == 0L)) {
  stop("At least one cilia module has no matching genes in the RNA assay.")
}

# ------------------------------------------------------------
# 4. Calculate each module score within the neural subset
# ------------------------------------------------------------

for (module in module_names) {
  
  score_name <- paste0(module, "_Score")
  
  if (
    !recalculate_scores &&
    score_name %in% names(neural_subset[[]])
  ) {
    message("Retaining existing score: ", score_name)
    next
  }
  
  temporary_prefix <- paste0("TEMP_CILIA_", module, "_")
  
  while (
    paste0(temporary_prefix, "1") %in%
    names(neural_subset[[]])
  ) {
    temporary_prefix <- paste0(temporary_prefix, "_")
  }
  
  neural_subset <- Seurat::AddModuleScore(
    object = neural_subset,
    features = list(cilia_modules_used[[module]]),
    name = temporary_prefix,
    assay = "RNA",
    slot = "data",
    search = FALSE,
    seed = 42
  )
  
  temporary_column <- paste0(temporary_prefix, "1")
  
  neural_subset[[score_name]] <-
    neural_subset[[]][[temporary_column]]
  
  neural_subset[[temporary_column]] <- NULL
}

stopifnot(
  all(score_columns %in% names(neural_subset[[]])),
  all(is.finite(as.matrix(
    neural_subset[[]][, score_columns, drop = FALSE]
  )))
)

# ------------------------------------------------------------
# 5. Plot cilia scores using make_module_plot — no threshold
# ------------------------------------------------------------

# Run if your helpers are not already loaded
source("/home/hogese/00_plot_helpers.R")

stopifnot(
  exists("make_module_plot", mode = "function"),
  all(score_columns %in% names(neural_subset[[]]))
)

cilia_plots <- setNames(
  vector("list", length(module_names)),
  module_names
)

for (module in module_names) {
  
  p <- make_module_plot(
    srt = neural_subset,
    module = paste0(module, "_Score"),
    reduction = reduction_use,
    na_cutoff = 0
  ) +
    ggplot2::labs(
      title = paste0(module, " module score — neural subset"),
      colour = "Module score"
    )
  
  cilia_plots[[module]] <- p
  print(p)
}
# ------------------------------------------------------------
# 6. Cluster summaries
#    Mean: all cells, including zero and negative scores
#    Positive: module score strictly > 0
# ------------------------------------------------------------

cluster_order <- stringr::str_sort(
  unique(as.character(neural_subset[[]][[cluster_col]])),
  numeric = TRUE
)

cilia_summary <- neural_subset[[]] %>%
  transmute(
    cluster = as.character(.data[[cluster_col]]),
    across(all_of(score_columns))
  ) %>%
  pivot_longer(
    cols = all_of(score_columns),
    names_to = "module",
    values_to = "score"
  ) %>%
  mutate(module = sub("_Score$", "", module)) %>%
  group_by(cluster, module) %>%
  summarise(
    n_cells = n(),
    mean_module_score = mean(score),
    median_module_score = median(score),
    sd_module_score = sd(score),
    n_positive = sum(score > 0),
    pct.positive = 100 * mean(score > 0),
    .groups = "drop"
  ) %>%
  arrange(
    match(cluster, cluster_order),
    match(module, module_names)
  )

cilia_means <- cilia_summary %>%
  select(cluster, module, mean_module_score) %>%
  pivot_wider(
    names_from = module,
    values_from = mean_module_score
  )

cilia_percent_positive <- cilia_summary %>%
  select(cluster, module, pct.positive) %>%
  pivot_wider(
    names_from = module,
    values_from = pct.positive
  )

print(cilia_summary)
print(cilia_means)
print(cilia_percent_positive)

# ------------------------------------------------------------
# 7. Save all feature plots as PNG and PDF
# ------------------------------------------------------------

for (module in module_names) {
  for (extension in c("png", "pdf")) {
    
    ggplot2::ggsave(
      filename = file.path(
        plot_dir,
        paste0(module, "_Module_Score.", extension)
      ),
      plot = cilia_plots[[module]],
      width = 11,
      height = 8,
      dpi = 300,
      bg = "white"
    )
  }
}

# ------------------------------------------------------------
# 8. Save Excel summaries in the Module_Analysis format
# ------------------------------------------------------------

definitions <- data.frame(
  metric = c(
    "mean_module_score",
    "median_module_score",
    "sd_module_score",
    "n_cells",
    "n_positive",
    "pct.positive",
    "plot_range"
  ),
  definition = c(
    "Mean module score across all cells within the cluster",
    "Median module score across all cells within the cluster",
    "Sample standard deviation; NA for a cluster with one cell",
    "Total number of cells within the cluster",
    "Number of cluster cells with module score strictly > 0",
    "Percentage of cluster cells with module score strictly > 0",
    "Full observed score range per module; no score threshold or clipping"
  )
)

openxlsx::write.xlsx(
  list(
    Cluster_Means = cilia_means,
    Percent_Positive = cilia_percent_positive,
    Summary = cilia_summary,
    Gene_Overlap = cilia_overlap,
    Gene_Audit = cilia_gene_audit,
    Definitions = definitions
  ),
  file = file.path(
    excel_dir,
    "Neural_Cilia_Module_Analysis.xlsx"
  ),
  overwrite = TRUE
)


cat("\nFeature plots:\n", plot_dir, "\n")
cat("\nCSV summaries:\n", csv_dir, "\n")
cat(
  "\nExcel workbook:\n",
  file.path(excel_dir, "Neural_Cilia_Module_Analysis.xlsx"),
  "\n"
)

saveRDS(neural_subset, "/data/Mlig_scRNA_Seq/Subset_SEH_No_Mito/Neural_Subset/Neural_integrated_merged_cilia_modules.rds")
