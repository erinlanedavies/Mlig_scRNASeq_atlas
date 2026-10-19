# SAMap cluster-level annotation helpers. Base R only.

samap_cutoff_key <- function(x) {
  s <- format(x, scientific = FALSE, trim = TRUE, digits = 15)
  gsub("-", "neg", gsub("\\.", "p", s))
}

samap_validate_config <- function(query_prefix, reference_prefixes, thresholds,
                                  metadata_prefix = "samap") {
  refs <- unlist(reference_prefixes, use.names = TRUE)
  if (!length(refs) || is.null(names(refs)) || anyNA(refs) ||
      any(!nzchar(refs)) || any(!nzchar(names(refs))) ||
      anyDuplicated(refs) || anyDuplicated(names(refs)) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9_]*$", names(refs)))) {
    stop("reference_prefixes must be a named set of unique nonempty prefixes with valid keys")
  }
  if (!is.character(query_prefix) || length(query_prefix) != 1L ||
      is.na(query_prefix) || !nzchar(query_prefix)) stop("Invalid query_prefix")
  if (!is.character(metadata_prefix) || length(metadata_prefix) != 1L ||
      is.na(metadata_prefix) || !grepl("^[A-Za-z][A-Za-z0-9_]*$", metadata_prefix)) {
    stop("Invalid metadata_prefix")
  }
  cuts <- suppressWarnings(as.numeric(unlist(thresholds, use.names = FALSE)))
  if (!length(cuts) || any(!is.finite(cuts)) || anyDuplicated(cuts)) {
    stop("thresholds must be unique finite numeric values")
  }
  keys <- vapply(cuts, samap_cutoff_key, character(1))
  if (anyDuplicated(keys)) stop("Threshold suffixes are not unique")
  columns <- unlist(lapply(names(refs), function(k) paste(metadata_prefix, k, keys, sep = "_")), use.names = FALSE)
  if (anyDuplicated(columns)) stop("Generated metadata columns are not unique")
  list(refs = refs, thresholds = cuts, cutoff_keys = keys, columns = columns)
}

samap_read_scores <- function(path) {
  if (!file.exists(path)) stop("SAMap score file not found: ", path)
  tab <- utils::read.delim(path, row.names = 1, check.names = FALSE,
                           quote = "\"", comment.char = "", stringsAsFactors = FALSE)
  if (!nrow(tab) || !ncol(tab)) stop("SAMap score matrix is empty")
  raw <- as.matrix(tab)
  vals <- suppressWarnings(as.numeric(raw))
  scores <- matrix(vals, nrow = nrow(raw), dimnames = dimnames(raw))
  invalid <- !is.na(raw) & nzchar(trimws(raw)) & is.na(scores)
  if (any(invalid) || any(is.infinite(scores))) stop("SAMap matrix has nonnumeric/infinite scores")
  if (anyDuplicated(rownames(scores)) || anyDuplicated(colnames(scores))) {
    stop("SAMap row/column names must be unique")
  }
  scores
}

samap_reference_matrix <- function(scores, query_prefix, reference_prefix) {
  query_rows <- startsWith(rownames(scores), query_prefix)
  reference_cols <- startsWith(colnames(scores), reference_prefix)
  if (!any(query_rows)) stop("No query rows start with: ", query_prefix)
  if (!any(reference_cols)) stop("No reference columns start with: ", reference_prefix)
  x <- scores[query_rows, reference_cols, drop = FALSE]
  rownames(x) <- substring(rownames(x), nchar(query_prefix) + 1L)
  colnames(x) <- substring(colnames(x), nchar(reference_prefix) + 1L)
  if (any(!nzchar(rownames(x))) || anyDuplicated(rownames(x)) ||
      any(!nzchar(colnames(x))) || anyDuplicated(colnames(x))) {
    stop("Invalid or duplicated identifiers after removing species prefixes")
  }
  x
}

samap_best_hits <- function(x) {
  # Deterministic ties: first reference column in the input matrix wins.
  # The best match is selected before thresholds are applied.
  best_index <- apply(x, 1L, function(z) {
    if (all(is.na(z))) return(NA_integer_)
    which.max(replace(z, is.na(z), -Inf))
  })
  best_label <- rep(NA_character_, nrow(x))
  best_score <- rep(NA_real_, nrow(x))
  ok <- !is.na(best_index)
  best_label[ok] <- colnames(x)[best_index[ok]]
  best_score[ok] <- x[cbind(which(ok), best_index[ok])]
  data.frame(cluster_id = rownames(x), best_label = best_label,
             best_score = best_score, stringsAsFactors = FALSE)
}

samap_annotate_seurat <- function(object, scores, cluster_column, query_prefix,
                                  reference_prefixes, thresholds,
                                  metadata_prefix = "samap", overwrite = FALSE) {
  if (!inherits(object, "Seurat")) stop("object must be a Seurat object")
  meta <- object[[]]
  if (!cluster_column %in% colnames(meta)) stop("Missing cluster column: ", cluster_column)
  cfg <- samap_validate_config(query_prefix, reference_prefixes, thresholds, metadata_prefix)
  existing <- intersect(cfg$columns, colnames(meta))
  if (length(existing) && !isTRUE(overwrite)) {
    stop("Metadata columns already exist (set overwrite=TRUE to replace): ", paste(existing, collapse = ", "))
  }
  cluster_ids <- as.character(meta[colnames(object), cluster_column])
  assignments <- list()
  summaries <- list()
  for (key in names(cfg$refs)) {
    x <- samap_reference_matrix(scores, query_prefix, cfg$refs[[key]])
    best <- samap_best_hits(x)
    missing_clusters <- setdiff(unique(stats::na.omit(cluster_ids)), best$cluster_id)
    if (length(missing_clusters)) {
      warning("Reference ", key, ": ", length(missing_clusters), " object clusters absent from SAMap rows: ",
              paste(utils::head(missing_clusters, 10), collapse = ", "))
    }
    for (j in seq_along(cfg$thresholds)) {
      cutoff <- cfg$thresholds[[j]]
      column <- paste(metadata_prefix, key, cfg$cutoff_keys[[j]], sep = "_")
      label <- best$best_label
      label[is.na(best$best_score) | best$best_score <= cutoff] <- NA_character_
      lookup <- stats::setNames(label, best$cluster_id)
      object[[column]] <- unname(lookup[cluster_ids])
      assignments[[column]] <- data.frame(
        reference = key, threshold = cutoff, metadata_column = column,
        cluster_id = best$cluster_id, best_label = best$best_label,
        best_score = best$best_score, annotation = label,
        stringsAsFactors = FALSE
      )
      assigned <- !is.na(object[[]][[column]])
      summaries[[column]] <- data.frame(
        reference = key, threshold = cutoff, metadata_column = column,
        assigned_cells = sum(assigned), total_cells = ncol(object),
        assigned_clusters = sum(!is.na(label)), total_clusters = length(label),
        missing_object_clusters = length(missing_clusters),
        stringsAsFactors = FALSE
      )
    }
  }
  list(object = object,
       assignments = do.call(rbind, assignments),
       coverage = do.call(rbind, summaries),
       metadata_columns = cfg$columns)
}

samap_save_outputs <- function(result, output_file, output_dir) {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result$object, output_file)
  utils::write.csv(result$assignments, file.path(output_dir, "samap_cluster_assignments.csv"), row.names = FALSE, na = "")
  utils::write.csv(result$coverage, file.path(output_dir, "samap_annotation_coverage.csv"), row.names = FALSE)
  invisible(result)
}

