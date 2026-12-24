.get_seurat_matrix <- function(object, assay_use) {
  assay_obj <- object[[assay_use]]
  layers <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) NULL)
  if (!is.null(layers) && length(layers) > 0L) {
    lyr <- if ("data" %in% layers) "data" else if ("counts" %in% layers) "counts" else layers[1]
    mat <- SeuratObject::LayerData(object, assay = assay_use, layer = lyr)
    if (nrow(mat) > 0L && ncol(mat) > 0L) {
      return(mat)
    }
    if ("counts" %in% layers && !identical(lyr, "counts")) {
      return(SeuratObject::LayerData(object, assay = assay_use, layer = "counts"))
    }
  }
  mat <- tryCatch(
    suppressWarnings(SeuratObject::GetAssayData(object, assay = assay_use, slot = "data")),
    error = function(e) NULL
  )
  if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
    mat <- SeuratObject::GetAssayData(object, assay = assay_use, slot = "counts")
  }
  mat
}

.extract_top_markers_from_matrix <- function(mat, clusters, top_n = 25L) {
  clusters <- as.character(clusters)
  u_clust <- unique(clusters[!is.na(clusters)])
  rn <- rownames(mat)
  out <- list()
  for (cl in u_clust) {
    idx_in <- which(clusters == cl)
    idx_out <- which(clusters != cl)
    if (length(idx_in) == 0L) next
    sub_in <- mat[, idx_in, drop = FALSE]
    mean_in <- Matrix::rowMeans(sub_in)
    mean_out <- if (length(idx_out) > 0L) {
      Matrix::rowMeans(mat[, idx_out, drop = FALSE])
    } else {
      numeric(nrow(mat))
    }
    diff <- mean_in - mean_out
    ord <- order(diff, decreasing = TRUE)
    top_idx <- ord[seq_len(min(length(ord), as.integer(top_n)[1]))]
    out[[cl]] <- as.character(rn[top_idx])
  }
  out
}

#' Native Seurat and SingleCellExperiment Bridges for CSI Annotation
#'
#' Directly integrates Genular's CSI calibrated vector engine into
#' `'Seurat'` (v4/v5) and Bioconductor `'SingleCellExperiment'` objects:
#' * `annotate_seurat_clusters()`: projects per-cluster marker genes onto
#'   CSI Cell Ontology profiles, writing `<prefix>cell_id`,
#'   `<prefix>cell_type`, `<prefix>score`, `<prefix>probability`, and
#'   `<prefix>confidence_class` into `object@meta.data` and immutable release
#'   provenance into `Seurat::Misc(object, "genular")`.
#' * `score_seurat_csi()`: fetches CSI calibrated signatures for target
#'   `cell_ids` and computes score-weighted signature activity per cell in
#'   `object@meta.data`.
#' * `annotate_sce_clusters()`: annotates clusters on a
#'   `SingleCellExperiment` / `SummarizedExperiment`, storing cell labels in
#'   `SummarizedExperiment::colData(sce)` and release provenance in
#'   `S4Vectors::metadata(sce)$genular`.
#'
#' @param object A `Seurat` object.
#' @param sce A `SingleCellExperiment` or `SummarizedExperiment` object.
#' @param markers_df Optional `data.frame` from `Seurat::FindAllMarkers()`
#'   containing `cluster` and `gene` columns (and optional `avg_log2FC`). When
#'   `NULL`, top positive cluster markers are computed directly from the
#'   expression matrix.
#' @param cluster_col Optional metadata column name holding cluster IDs. Defaults
#'   to `Seurat::Idents(object)` for Seurat or `"cluster"` / `"label"` for SCE.
#' @param assay Optional assay name (defaults to `Seurat::DefaultAssay(object)`
#'   or `"logcounts"` / first assay on SCE).
#' @param top_n Integer number of top markers per cluster or cell signature
#'   (default `25L`).
#' @param context Character CSI context (default `"overall"`).
#' @param baseline Character CSI baseline (default `"primary"`).
#' @param gene_set Character `"all"` or `"protein_coding"`.
#' @param prefix Character metadata column prefix (default `"genular_"`).
#' @param cell_ids Character vector of Cell Ontology IDs for
#'   `score_seurat_csi()`.
#' @return The updated `Seurat` or `SingleCellExperiment` object with per-cell
#'   CSI annotations and embedded release provenance.
#' @examples
#' \dontrun{
#' seurat_obj <- annotate_seurat_clusters(seurat_obj, top_n = 25)
#' seurat_obj <- score_seurat_csi(seurat_obj, cell_ids = c("CL0000907", "CL0000236"))
#' }
#' @export
annotate_seurat_clusters <- function(
    object,
    markers_df = NULL,
    cluster_col = NULL,
    assay = NULL,
    top_n = 25L,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    prefix = "genular_") {
  if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("SeuratObject", quietly = TRUE)) {
    rlang::abort("Install `Seurat` to use `annotate_seurat_clusters()`.")
  }
  clusters <- if (!is.null(cluster_col) && cluster_col %in% colnames(object[[]])) {
    as.character(object[[]][[cluster_col]])
  } else {
    as.character(SeuratObject::Idents(object))
  }

  if (!is.null(markers_df) && is.data.frame(markers_df) && all(c("cluster", "gene") %in% names(markers_df))) {
    df_m <- markers_df
    if ("avg_log2FC" %in% names(df_m)) {
      df_m <- df_m[df_m$avg_log2FC > 0, , drop = FALSE]
      df_m <- df_m[order(df_m$cluster, -df_m$avg_log2FC), , drop = FALSE]
    }
    sp <- split(as.character(df_m$gene), as.character(df_m$cluster))
    cluster_markers <- lapply(sp, function(g) utils::head(unique(g), as.integer(top_n)[1]))
  } else {
    assay_use <- assay %||% SeuratObject::DefaultAssay(object)
    mat <- .get_seurat_matrix(object, assay_use)
    cluster_markers <- .extract_top_markers_from_matrix(mat, clusters, top_n = top_n)
  }

  ann <- .predict_cluster_map(cluster_markers, context = context, baseline = baseline, gene_set = gene_set)

  object[[paste0(prefix, "cell_id")]] <- unname(ann$id_map[clusters])
  object[[paste0(prefix, "cell_type")]] <- unname(ann$name_map[clusters])
  object[[paste0(prefix, "score")]] <- as.numeric(unname(ann$score_map[clusters]))
  object[[paste0(prefix, "probability")]] <- as.numeric(unname(ann$prob_map[clusters]))
  object[[paste0(prefix, "confidence_class")]] <- unname(ann$class_map[clusters])

  SeuratObject::Misc(object, slot = "genular") <- list(
    context = context,
    baseline = baseline,
    top_n_markers = as.integer(top_n)[1],
    provenance = ann$provenance,
    cluster_markers = cluster_markers,
    predictions = ann$predictions_tbl
  )
  object
}

#' @rdname annotate_seurat_clusters
#' @export
score_seurat_csi <- function(
    object,
    cell_ids,
    assay = NULL,
    context = "overall",
    baseline = "primary",
    top_n = 30L,
    prefix = "csi_") {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    rlang::abort("Install `Seurat` / `SeuratObject` to use `score_seurat_csi()`.")
  }
  assay_use <- assay %||% SeuratObject::DefaultAssay(object)
  mat <- .get_seurat_matrix(object, assay_use)
  rn_upper <- toupper(rownames(mat))

  for (raw_cid in cell_ids) {
    cid <- resolve_cell_id(raw_cid)
    sig <- export_cell_signature(cid, context = context, baseline = baseline, limit = top_n, format = "tibble")
    col_name <- paste0(prefix, cid)
    if (nrow(sig) == 0L || !"symbol" %in% names(sig)) {
      object[[col_name]] <- rep(NA_real_, ncol(mat))
      next
    }
    syms <- toupper(sig$symbol)
    idx <- match(syms, rn_upper)
    keep <- which(!is.na(idx))
    if (length(keep) == 0L) {
      object[[col_name]] <- rep(0, ncol(mat))
      next
    }
    w <- pmax(0.01, as.numeric(sig$score[keep]) / 100)
    w <- w / sum(w)
    sub_mat <- mat[idx[keep], , drop = FALSE]
    scores <- as.numeric(Matrix::crossprod(sub_mat, w))
    object[[col_name]] <- scores
  }
  object
}

#' @rdname annotate_seurat_clusters
#' @export
annotate_sce_clusters <- function(
    sce,
    cluster_col = "cluster",
    assay = NULL,
    top_n = 25L,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    prefix = "genular_") {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    rlang::abort("Install `SummarizedExperiment` / `SingleCellExperiment` to use `annotate_sce_clusters()`.")
  }
  cd <- SummarizedExperiment::colData(sce)
  if (!cluster_col %in% colnames(cd)) {
    alt <- intersect(c("label", "clusters", "leiden", "seurat_clusters"), colnames(cd))
    if (length(alt) == 0L) {
      rlang::abort(sprintf("Cluster column '%s' not found in `colData(sce)`.", cluster_col))
    }
    cluster_col <- alt[1]
  }
  clusters <- as.character(cd[[cluster_col]])
  anames <- SummarizedExperiment::assayNames(sce)
  assay_use <- if (!is.null(assay) && assay %in% anames) {
    assay
  } else if ("logcounts" %in% anames) {
    "logcounts"
  } else {
    1L
  }
  mat <- SummarizedExperiment::assay(sce, assay_use)
  cluster_markers <- .extract_top_markers_from_matrix(mat, clusters, top_n = top_n)
  ann <- .predict_cluster_map(cluster_markers, context = context, baseline = baseline, gene_set = gene_set)

  cd[[paste0(prefix, "cell_id")]] <- unname(ann$id_map[clusters])
  cd[[paste0(prefix, "cell_type")]] <- unname(ann$name_map[clusters])
  cd[[paste0(prefix, "score")]] <- as.numeric(unname(ann$score_map[clusters]))
  cd[[paste0(prefix, "probability")]] <- as.numeric(unname(ann$prob_map[clusters]))
  cd[[paste0(prefix, "confidence_class")]] <- unname(ann$class_map[clusters])
  SummarizedExperiment::colData(sce) <- cd

  meta <- S4Vectors::metadata(sce)
  meta$genular <- list(
    cluster_col = cluster_col,
    context = context,
    baseline = baseline,
    provenance = ann$provenance,
    cluster_markers = cluster_markers,
    predictions = ann$predictions_tbl
  )
  S4Vectors::metadata(sce) <- meta
  sce
}

.predict_cluster_map <- function(cluster_markers, context, baseline, gene_set) {
  id_map <- character()
  name_map <- character()
  score_map <- numeric()
  prob_map <- numeric()
  class_map <- character()
  all_frames <- list()
  prov <- list()

  for (cl in names(cluster_markers)) {
    genes <- cluster_markers[[cl]]
    if (length(genes) == 0L) next
    preds <- predict_cell_identity(
      genes = genes,
      context = context,
      baseline = baseline,
      gene_set = gene_set,
      limit = 5L,
      as_tibble = TRUE
    )
    prov <- genular_provenance(preds)
    if (nrow(preds) == 0L) next
    id_map[cl] <- as.character(preds$cell_id[1])
    name_map[cl] <- as.character(preds$cell_name[1])
    score_map[cl] <- as.numeric(preds$association_score[1])
    prob_map[cl] <- if ("calibrated_probability" %in% names(preds)) as.numeric(preds$calibrated_probability[1]) else NA_real_
    class_map[cl] <- if ("confidence_class" %in% names(preds)) as.character(preds$confidence_class[1]) else NA_character_
    preds$cluster <- cl
    preds$rank <- seq_len(nrow(preds))
    all_frames[[length(all_frames) + 1L]] <- preds
  }

  list(
    id_map = id_map,
    name_map = name_map,
    score_map = score_map,
    prob_map = prob_map,
    class_map = class_map,
    provenance = prov,
    predictions_tbl = dplyr::bind_rows(all_frames)
  )
}

.extract_donor_pseudobulk_from_matrix <- function(mat, donors, clusters, min_cells = 5L, max_genes = 3000L) {
  donors <- as.character(donors)
  clusters <- as.character(clusters)
  rn <- rownames(mat)
  if (is.null(rn) || length(rn) == 0L) {
    rlang::abort("Expression matrix must have gene symbol rownames.")
  }

  # Normalize columns (cells) to CP10K locally without uploading raw cell profiles
  col_sums <- Matrix::colSums(mat)
  col_sums[col_sums <= 0] <- 1
  if (inherits(mat, "Matrix")) {
    cp10k <- mat %*% Matrix::Diagonal(x = 10000 / col_sums)
  } else {
    cp10k <- sweep(as.matrix(mat), 2L, col_sums, "/") * 10000
  }

  pair_keys <- paste0(donors, "\x1f", clusters)
  u_pairs <- unique(pair_keys)
  keep_pairs <- Filter(function(pk) sum(pair_keys == pk) >= as.integer(min_cells)[1], u_pairs)
  if (length(keep_pairs) == 0L) keep_pairs <- u_pairs

  n_g <- nrow(cp10k)
  n_p <- length(keep_pairs)
  mean_mat <- matrix(0, nrow = n_g, ncol = n_p)
  det_mat <- matrix(0L, nrow = n_g, ncol = n_p)
  ncells_vec <- integer(n_p)

  for (j in seq_along(keep_pairs)) {
    idx <- which(pair_keys == keep_pairs[j])
    ncells_vec[j] <- length(idx)
    sub <- cp10k[, idx, drop = FALSE]
    mean_mat[, j] <- as.numeric(Matrix::rowMeans(sub))
    det_mat[, j] <- as.integer(Matrix::rowSums(sub > 0))
  }

  g_max <- apply(mean_mat, 1L, max)
  keep_g <- which(g_max > 0.01)
  if (length(keep_g) > as.integer(max_genes)[1]) {
    g_var <- apply(mean_mat[keep_g, , drop = FALSE], 1L, stats::var)
    keep_g <- keep_g[order(g_var, decreasing = TRUE)[seq_len(as.integer(max_genes)[1])]]
  }

  out_chunks <- vector("list", n_p)
  for (j in seq_along(keep_pairs)) {
    parts <- strsplit(keep_pairs[j], "\x1f", fixed = TRUE)[[1]]
    mv <- mean_mat[keep_g, j]
    dv <- det_mat[keep_g, j]
    nz <- which(mv > 0 | dv > 0L)
    if (length(nz) == 0L) next
    out_chunks[[j]] <- tibble::tibble(
      donor_id = parts[1],
      cluster = parts[2],
      gene = as.character(rn[keep_g[nz]]),
      mean_cp10k = round(mv[nz], 5),
      n_detected = as.integer(dv[nz]),
      n_cells = as.integer(ncells_vec[j])
    )
  }
  dplyr::bind_rows(out_chunks)
}

#' Extract Local Donor-by-Cluster CP10K Pseudobulk from Seurat or SCE (Zero Raw Cell Upload)
#'
#' @param object A `Seurat` object.
#' @param sce A `SingleCellExperiment` or `SummarizedExperiment` object.
#' @param donor_col Metadata column containing donor / biological replicate IDs.
#' @param cluster_col Optional metadata column containing cluster labels.
#' @param assay Optional assay name.
#' @param min_cells Minimum cells per `(donor, cluster)` biological unit (default `5L`).
#' @param max_genes Maximum expressed genes retained (default `3000L`).
#' @return A tidy `tibble` (`donor_id`, `cluster`, `gene`, `mean_cp10k`, `n_detected`, `n_cells`).
#' @export
extract_seurat_donor_pseudobulk <- function(
    object,
    donor_col,
    cluster_col = NULL,
    assay = NULL,
    min_cells = 5L,
    max_genes = 3000L) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    rlang::abort("Install `SeuratObject` to use `extract_seurat_donor_pseudobulk()`.")
  }
  md <- object[[]]
  if (!donor_col %in% colnames(md)) {
    rlang::abort(sprintf("`donor_col` '%s' not found in Seurat metadata.", donor_col))
  }
  donors <- as.character(md[[donor_col]])
  clusters <- if (!is.null(cluster_col) && cluster_col %in% colnames(md)) {
    as.character(md[[cluster_col]])
  } else {
    as.character(SeuratObject::Idents(object))
  }
  assay_use <- assay %||% SeuratObject::DefaultAssay(object)
  mat <- .get_seurat_matrix(object, assay_use)
  .extract_donor_pseudobulk_from_matrix(mat, donors, clusters, min_cells = min_cells, max_genes = max_genes)
}

#' @rdname extract_seurat_donor_pseudobulk
#' @export
extract_sce_donor_pseudobulk <- function(
    sce,
    donor_col,
    cluster_col = "cluster",
    assay = NULL,
    min_cells = 5L,
    max_genes = 3000L) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    rlang::abort("Install `SummarizedExperiment` to use `extract_sce_donor_pseudobulk()`.")
  }
  cd <- SummarizedExperiment::colData(sce)
  if (!donor_col %in% colnames(cd)) {
    rlang::abort(sprintf("`donor_col` '%s' not found in `colData(sce)`.", donor_col))
  }
  if (!cluster_col %in% colnames(cd)) {
    rlang::abort(sprintf("`cluster_col` '%s' not found in `colData(sce)`.", cluster_col))
  }
  anames <- SummarizedExperiment::assayNames(sce)
  assay_use <- if (!is.null(assay) && assay %in% anames) assay else if ("counts" %in% anames) "counts" else 1L
  mat <- SummarizedExperiment::assay(sce, assay_use)
  .extract_donor_pseudobulk_from_matrix(mat, cd[[donor_col]], cd[[cluster_col]], min_cells = min_cells, max_genes = max_genes)
}

#' @rdname cohort_presets
#' @param object A `Seurat` object.
#' @param markers_df Optional `data.frame` from `Seurat::FindAllMarkers()`.
#' @param assay Optional assay name.
#' @param top_n Integer top markers per cluster when extracting from expression matrix.
#' @param prefix Metadata column prefix for `annotate_seurat_clusters_csi()`.
#' @export
audit_seurat_markers <- function(
    object,
    markers_df = NULL,
    cluster_col = NULL,
    assay = NULL,
    top_n = 60L,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE) {
  if (!is.null(markers_df) && is.data.frame(markers_df)) {
    inp <- markers_df
  } else {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      rlang::abort("Install `SeuratObject` to extract cluster markers from a Seurat object.")
    }
    clusters <- if (!is.null(cluster_col) && cluster_col %in% colnames(object[[]])) {
      as.character(object[[]][[cluster_col]])
    } else {
      as.character(SeuratObject::Idents(object))
    }
    assay_use <- assay %||% SeuratObject::DefaultAssay(object)
    mat <- .get_seurat_matrix(object, assay_use)
    inp <- .extract_top_markers_from_matrix(mat, clusters, top_n = top_n)
  }
  audit_cluster_markers(
    data = inp,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    retention_ttl = retention_ttl,
    passphrase = passphrase,
    shred_after_fetch = shred_after_fetch,
    as_tibble = TRUE
  )
}

#' @rdname cohort_presets
#' @export
annotate_seurat_clusters_csi <- function(
    object,
    markers_df = NULL,
    cluster_col = NULL,
    assay = NULL,
    top_n = 60L,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    prefix = "genular_csi_",
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    rlang::abort("Install `SeuratObject` to use `annotate_seurat_clusters_csi()`.")
  }
  clusters <- if (!is.null(cluster_col) && cluster_col %in% colnames(object[[]])) {
    as.character(object[[]][[cluster_col]])
  } else {
    as.character(SeuratObject::Idents(object))
  }
  inp <- if (!is.null(markers_df) && is.data.frame(markers_df)) {
    markers_df
  } else {
    assay_use <- assay %||% SeuratObject::DefaultAssay(object)
    .extract_top_markers_from_matrix(.get_seurat_matrix(object, assay_use), clusters, top_n = top_n)
  }

  ann <- annotate_clusters_csi(
    data = inp,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    retention_ttl = retention_ttl,
    passphrase = passphrase,
    shred_after_fetch = shred_after_fetch,
    as_tibble = TRUE
  )
  id_map <- stats::setNames(as.character(ann$assigned_cell_id), as.character(ann$cluster))
  name_map <- stats::setNames(as.character(ann$assigned_cell_name), as.character(ann$cluster))
  prob_map <- stats::setNames(as.numeric(ann$calibrated_probability), as.character(ann$cluster))
  res_map <- stats::setNames(as.character(ann$resolution_level), as.character(ann$cluster))
  clade_map <- stats::setNames(as.character(ann$clade_label), as.character(ann$cluster))

  object[[paste0(prefix, "cell_id")]] <- unname(id_map[clusters])
  object[[paste0(prefix, "cell_type")]] <- unname(name_map[clusters])
  object[[paste0(prefix, "probability")]] <- as.numeric(unname(prob_map[clusters]))
  object[[paste0(prefix, "resolution")]] <- unname(res_map[clusters])
  object[[paste0(prefix, "clade")]] <- unname(clade_map[clusters])
  SeuratObject::Misc(object, slot = "genular_cohort") <- list(
    context = context,
    baseline = baseline,
    provenance = genular_provenance(ann),
    annotations = ann
  )
  object
}

#' @rdname cohort_presets
#' @param min_cells Minimum cells per donor-by-cluster biological unit (default `5L`).
#' @export
score_seurat_cohort_csi <- function(
    object,
    donor_col,
    cluster_col = NULL,
    assay = NULL,
    min_cells = 5L,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    cluster_cell_map = NULL,
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE) {
  pb <- extract_seurat_donor_pseudobulk(
    object = object,
    donor_col = donor_col,
    cluster_col = cluster_col,
    assay = assay,
    min_cells = min_cells
  )
  score_cohort_csi(
    data = pb,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    cluster_cell_map = cluster_cell_map,
    retention_ttl = retention_ttl,
    passphrase = passphrase,
    shred_after_fetch = shred_after_fetch,
    as_tibble = TRUE
  )
}

#' Harmonize Feature Names on a Seurat Object to Canonical Human HGNC Symbols
#'
#' Resolves messy assay feature names (versioned Ensembl IDs, obsolete HGNC
#' symbols, CD aliases, or Excel date-mangled symbols) on a `Seurat` (v4/v5)
#' object using `harmonize_gene_ids()`. Collapses duplicate aliases mapping to
#' the same canonical gene by summing sparse count/expression rows cleanly via
#' `Matrix` multiplication, and records the full mapping table in
#' `SeuratObject::Misc(object, "genular_harmonize")`.
#'
#' @param object A `Seurat` object.
#' @param assay Optional assay name (defaults to `SeuratObject::DefaultAssay(object)`).
#' @param fix_excel_dates Logical; rescue Excel date-corrupted gene symbols
#'   (`TRUE` default).
#' @param drop_unmapped Logical; drop features that did not map to a canonical
#'   human gene (`FALSE` default preserves unmapped names).
#' @param chunk_size Integer batch size for `harmonize_gene_ids()` (default `500L`).
#' @param use_cache Logical; use local RDS cache (`TRUE` default).
#' @return A harmonized `Seurat` object with canonical HGNC feature names and
#'   provenance attached under `SeuratObject::Misc(object, "genular_harmonize")`.
#' @examples
#' \dontrun{
#' seurat_clean <- harmonize_seurat_genes(seurat_obj)
#' }
#' @export
harmonize_seurat_genes <- function(
    object,
    assay = NULL,
    fix_excel_dates = TRUE,
    drop_unmapped = FALSE,
    chunk_size = 500L,
    use_cache = TRUE) {
  if (!requireNamespace("SeuratObject", quietly = TRUE) || !requireNamespace("Matrix", quietly = TRUE)) {
    rlang::abort("Install `SeuratObject` and `Matrix` to use `harmonize_seurat_genes()`.")
  }
  assay_use <- assay %||% SeuratObject::DefaultAssay(object)
  mat <- .get_seurat_matrix(object, assay_use)
  raw_feats <- rownames(mat)
  if (length(raw_feats) == 0L) {
    rlang::abort("Assay has zero features to harmonize.", class = c("genular_validation_error", "genular_error"))
  }

  harm <- harmonize_gene_ids(
    raw_feats,
    fix_excel_dates = fix_excel_dates,
    include_mane = FALSE,
    chunk_size = chunk_size,
    as_tibble = TRUE,
    use_cache = use_cache
  )

  # Map each input feature cleanly in order
  sym_by_in <- stats::setNames(as.character(harm$symbol), as.character(harm$input))
  st_by_in <- stats::setNames(as.character(harm$status), as.character(harm$input))

  targets <- character(length(raw_feats))
  keep <- logical(length(raw_feats))
  for (i in seq_along(raw_feats)) {
    rf <- raw_feats[i]
    st <- st_by_in[[rf]] %||% "unmapped"
    sy <- sym_by_in[[rf]] %||% NA_character_
    if (!identical(st, "unmapped") && !is.na(sy) && nzchar(sy)) {
      targets[i] <- sy
      keep[i] <- TRUE
    } else if (!isTRUE(drop_unmapped)) {
      targets[i] <- rf
      keep[i] <- TRUE
    } else {
      keep[i] <- FALSE
    }
  }

  keep_idx <- which(keep)
  kept_targets <- targets[keep_idx]
  uniq_targets <- unique(kept_targets)
  group_idx <- match(kept_targets, uniq_targets)

  # Sparse indicator matrix M (n_new x n_old) collapses duplicate aliases in one matmul
  M <- Matrix::sparseMatrix(
    i = group_idx,
    j = keep_idx,
    x = 1,
    dims = c(length(uniq_targets), nrow(mat))
  )
  new_mat <- M %*% mat
  rownames(new_mat) <- uniq_targets
  colnames(new_mat) <- colnames(mat)

  meta_df <- as.data.frame(object[[]])
  new_obj <- SeuratObject::CreateSeuratObject(counts = new_mat, meta.data = meta_df, assay = assay_use)
  SeuratObject::Idents(new_obj) <- SeuratObject::Idents(object)
  SeuratObject::Misc(new_obj, slot = "genular_harmonize") <- list(
    assay = assay_use,
    n_input_features = length(raw_feats),
    n_output_features = length(uniq_targets),
    n_duplicates_collapsed = length(kept_targets) - length(uniq_targets),
    drop_unmapped = isTRUE(drop_unmapped),
    provenance = genular_provenance(harm),
    mapping_table = harm
  )
  new_obj
}
