#' 3-Line Shareable Cohort Marker Audit Reports (Seurat, SCE & Scanpy Tables)
#'
#' Audits differentially expressed cluster markers from `Seurat::FindAllMarkers()`,
#' Scanpy `rank_genes_groups` exports, or directly from a `Seurat` /
#' `SingleCellExperiment` object against Genular's calibrated
#' Cell Significance Index (CSI) atlas, separating Replicated Canonical Anchors
#' from Cohort-Specific (`+Delta-CSI`) programs and Flagged Technical/Ambient
#' Artifacts, and returns a shareable web report URL on
#' `https://genular.atomic-lab.org/audit/<slug>`.
#'
#' @param data A `data.frame` / `tibble` from `Seurat::FindAllMarkers()` or
#'   Scanpy `rank_genes_groups`, a `Seurat` object, a `SingleCellExperiment`
#'   object, a named list of cluster marker vectors, or a path to a CSV/TSV file.
#' @param title Optional report title displayed on the shareable web report.
#' @param password Optional password (4-128 characters) to password-protect the
#'   shareable report URL. When protected, custom title, clusters, and markers
#'   stay hidden until unlocked.
#' @param expires_in Character link retention window: `"7d"`, `"30d"`, `"90d"`
#'   (default), `"365d"`, or `"never"`.
#' @param context Character reference CSI context (default `"overall"`).
#' @param baseline Character CSI baseline (`"primary"`, `"sibling"`,
#'   `"lineage"`, `"broad"`).
#' @param gene_set Character `"all"` or `"protein_coding"`.
#' @param cluster_col Optional metadata column name holding cluster IDs when
#'   passing a `Seurat` or `SingleCellExperiment` object.
#' @param donor_col Optional donor / biological replicate metadata column when
#'   passing a `Seurat` or `SingleCellExperiment` object to also compute
#'   donor-replicated `Delta-CSI`.
#' @param pseudobulk Optional donor-by-cluster CP10K pseudobulk `data.frame` to
#'   attach donor-replicated `Delta-CSI` alongside the marker audit.
#' @param assay Optional assay name for `Seurat` or `SingleCellExperiment`.
#' @param min_log2fc Numeric minimum positive log2 fold change retained locally
#'   before upload (default `0.25`).
#' @param max_padj Numeric maximum adjusted p-value retained locally (default
#'   `0.05`).
#' @param top_n_per_cluster Integer maximum top markers retained per cluster
#'   (default `100L`).
#' @param cluster_cell_map Optional named list/vector mapping cluster names to
#'   canonical Cell Ontology IDs (`CL...`).
#' @param notes Optional plain-text notes shown in the report header.
#' @param share Logical; publish a shareable report link on
#'   `genular.atomic-lab.org` (`TRUE` default).
#' @param shred_source_job Logical; immediately crypto-shred the transient
#'   compute job after persisting the report snapshot (`TRUE` default).
#' @param open_browser Logical; open the published report URL in the system
#'   browser (`FALSE` default).
#' @return An S3 `genular_audit_report` list containing `$url`, `$slug`,
#'   `$title`, `$password_protected`, `$retention`, `$delta_csi_mode`,
#'   `$markers`, `$clusters`, `$replicated`, `$cohort_specific`, `$artifacts`,
#'   `$clean_markers`, `$donor_shifts`, `$summary`, and `$provenance`.
#' @examples
#' \dontrun{
#' library(genular)
#' markers <- Seurat::FindAllMarkers(seurat_obj, only.pos = TRUE)
#' report <- genular::audit(markers, title = "COVID-19 PBMC Cohort", password = "optional")
#' report$url
#' }
#' @export
genular_audit <- function(
    data,
    title = NULL,
    password = NULL,
    expires_in = "90d",
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    cluster_col = NULL,
    donor_col = NULL,
    pseudobulk = NULL,
    assay = NULL,
    min_log2fc = 0.25,
    max_padj = 0.05,
    top_n_per_cluster = 100L,
    cluster_cell_map = NULL,
    notes = NULL,
    share = TRUE,
    shred_source_job = TRUE,
    open_browser = FALSE) {
  prep <- .prepare_markers_for_audit(
    data = data,
    cluster_col = cluster_col,
    assay = assay,
    min_log2fc = min_log2fc,
    max_padj = max_padj,
    top_n_per_cluster = top_n_per_cluster
  )

  job <- submit_cohort_job(
    workflow = "marker_audit",
    data = prep$markers,
    title = title,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    cluster_cell_map = cluster_cell_map,
    retention_ttl = if (isTRUE(share) && isTRUE(shred_source_job)) "1h" else "24h"
  )
  done <- wait_cohort_job(job$job_id, shred_after_fetch = FALSE)
  res <- done$result %||% list()

  donor_job_id <- NULL
  donor_shifts_tbl <- NULL
  pb_df <- pseudobulk
  if (is.null(pb_df) && !is.null(donor_col) && nzchar(donor_col)) {
    if (inherits(data, "Seurat")) {
      pb_df <- extract_seurat_donor_pseudobulk(data, donor_col = donor_col, cluster_col = cluster_col, assay = assay)
    } else if (inherits(data, "SummarizedExperiment")) {
      pb_df <- extract_sce_donor_pseudobulk(
        data,
        donor_col = donor_col,
        cluster_col = cluster_col %||% "cluster",
        assay = assay
      )
    }
  }

  if (!is.null(pb_df) && is.data.frame(pb_df) && nrow(pb_df) > 0L) {
    donor_job <- submit_cohort_job(
      workflow = "cohort_csi_scorer",
      data = pb_df,
      title = paste0(title %||% "Cohort", " (Donor Delta-CSI)"),
      context = context,
      baseline = baseline,
      gene_set = gene_set,
      cluster_cell_map = cluster_cell_map,
      retention_ttl = if (isTRUE(share) && isTRUE(shred_source_job)) "1h" else "24h"
    )
    donor_done <- wait_cohort_job(donor_job$job_id, shred_after_fetch = FALSE)
    donor_res <- donor_done$result %||% list()
    donor_job_id <- donor_job$job_id
    donor_shifts_tbl <- .rows_to_tibble(donor_res$comparisons %||% list())
  }

  rep_meta <- list()
  if (isTRUE(share)) {
    rep_meta <- create_audit_report(
      job_id = job$job_id,
      title = title,
      password = password,
      expires_in = expires_in,
      notes = notes,
      delta_csi_job_id = donor_job_id,
      source_tool = prep$source_tool,
      input_stats = prep$input_stats,
      shred_source_job = shred_source_job
    )
  } else if (isTRUE(shred_source_job)) {
    tryCatch(shred_cohort_job(job$job_id), error = function(e) NULL)
    if (!is.null(donor_job_id)) {
      tryCatch(shred_cohort_job(donor_job_id), error = function(e) NULL)
    }
  }

  markers_tbl <- .as_genular_tbl(.rows_to_tibble(res$audited_markers %||% list()), res, endpoint = "/api/v1/csi2/reports")
  clusters_tbl <- .rows_to_tibble(res$cluster_summaries %||% list())

  replicated_tbl <- if (nrow(markers_tbl) > 0L && "quadrant" %in% names(markers_tbl)) {
    sub <- markers_tbl[markers_tbl$quadrant == "canonical_replicated", , drop = FALSE]
    if ("atlas_target_csi_score" %in% names(sub) && nrow(sub) > 1L) {
      sub <- sub[order(-as.numeric(sub$atlas_target_csi_score)), , drop = FALSE]
    }
    sub
  } else {
    markers_tbl[0L, , drop = FALSE]
  }

  cohort_specific_tbl <- if (nrow(markers_tbl) > 0L && "quadrant" %in% names(markers_tbl)) {
    sub <- markers_tbl[markers_tbl$quadrant == "context_shifted_or_novel", , drop = FALSE]
    ord_col <- if ("delta_csi_est" %in% names(sub)) "delta_csi_est" else if ("cohort_log2fc" %in% names(sub)) "cohort_log2fc" else NULL
    if (!is.null(ord_col) && nrow(sub) > 1L) {
      sub <- sub[order(-as.numeric(sub[[ord_col]])), , drop = FALSE]
    }
    sub
  } else {
    markers_tbl[0L, , drop = FALSE]
  }

  artifacts_tbl <- if (nrow(markers_tbl) > 0L && "quadrant" %in% names(markers_tbl)) {
    markers_tbl[markers_tbl$quadrant == "technical_or_ambient_artifact", , drop = FALSE]
  } else {
    markers_tbl[0L, , drop = FALSE]
  }

  clean_tbl <- if (nrow(markers_tbl) > 0L && "quadrant" %in% names(markers_tbl)) {
    markers_tbl[markers_tbl$quadrant != "technical_or_ambient_artifact", , drop = FALSE]
  } else {
    markers_tbl
  }

  out <- structure(
    list(
      url = as.character(rep_meta$url %||% rep_meta$share_url %||% ""),
      slug = as.character(rep_meta$slug %||% ""),
      title = as.character(rep_meta$title %||% title %||% "Cohort Marker Audit Report"),
      password_protected = isTRUE(rep_meta$is_password_protected %||% (!is.null(password) && nzchar(trimws(password)))),
      retention = as.character(rep_meta$retention %||% expires_in),
      created_at = rep_meta$created_at %||% NULL,
      expires_at = rep_meta$expires_at %||% NULL,
      delta_csi_mode = as.character(rep_meta$delta_csi_mode %||% if (!is.null(donor_shifts_tbl)) "donor_replicated" else "de_estimated"),
      context = as.character(context)[1],
      markers = markers_tbl,
      clusters = clusters_tbl,
      replicated = replicated_tbl,
      cohort_specific = cohort_specific_tbl,
      artifacts = artifacts_tbl,
      clean_markers = clean_tbl,
      donor_shifts = donor_shifts_tbl,
      summary = rep_meta$summary %||% res$summary %||% list(),
      provenance = rep_meta$provenance %||% res$provenance %||% list(),
      intelligence = res$intelligence %||% list(),
      executive_brief = (res$intelligence %||% list())$executive_brief %||% list(),
      pathway_impact = (res$intelligence %||% list())$pathway_impact %||% list(),
      validation_panels = (res$intelligence %||% list())$validation_panels %||% list(),
      translational_actionability = (res$intelligence %||% list())$translational_actionability %||% list(),
      clinical_genetics = (res$intelligence %||% list())$clinical_genetics %||% list(),
      reproducibility_kit = (res$intelligence %||% list())$reproducibility_kit %||% list(),
      job_id = as.character(job$job_id %||% "")
    ),
    class = "genular_audit_report"
  )

  if (isTRUE(open_browser) && nzchar(out$url)) {
    open_audit_report(out)
  }
  out
}

#' @rdname genular_audit
#' @export
audit <- function(
    data,
    title = NULL,
    password = NULL,
    expires_in = "90d",
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    cluster_col = NULL,
    donor_col = NULL,
    pseudobulk = NULL,
    assay = NULL,
    min_log2fc = 0.25,
    max_padj = 0.05,
    top_n_per_cluster = 100L,
    cluster_cell_map = NULL,
    notes = NULL,
    share = TRUE,
    shred_source_job = TRUE,
    open_browser = FALSE) {
  genular_audit(
    data = data,
    title = title,
    password = password,
    expires_in = expires_in,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    cluster_col = cluster_col,
    donor_col = donor_col,
    pseudobulk = pseudobulk,
    assay = assay,
    min_log2fc = min_log2fc,
    max_padj = max_padj,
    top_n_per_cluster = top_n_per_cluster,
    cluster_cell_map = cluster_cell_map,
    notes = notes,
    share = share,
    shred_source_job = shred_source_job,
    open_browser = open_browser
  )
}

#' @rdname genular_audit
#' @param job_id Character completed Cohort job identifier.
#' @param delta_csi_job_id Optional companion completed `cohort_csi_scorer` job ID.
#' @param source_tool Character source label (`"seurat"`, `"scanpy"`, `"r_sdk"`).
#' @param input_stats Optional list of input filtering stats.
#' @param passphrase Optional zero-knowledge passphrase for encrypted source job.
#' @export
create_audit_report <- function(
    job_id,
    title = NULL,
    password = NULL,
    expires_in = "90d",
    notes = NULL,
    delta_csi_job_id = NULL,
    source_tool = "r_sdk",
    input_stats = NULL,
    shred_source_job = TRUE,
    passphrase = NULL) {
  jid <- trimws(as.character(job_id)[1])
  if (!nzchar(jid)) {
    rlang::abort("`job_id` is required to create an audit report.", class = c("genular_validation_error", "genular_error"))
  }
  body <- list(
    job_id = jid,
    expires_in = tolower(trimws(as.character(expires_in %||% "90d")[1])),
    source_tool = as.character(source_tool %||% "r_sdk")[1],
    shred_source_job = isTRUE(shred_source_job)
  )
  if (!is.null(title) && nzchar(trimws(title))) body$title <- trimws(as.character(title)[1])
  if (!is.null(password) && nzchar(trimws(password))) body$password <- trimws(as.character(password)[1])
  if (!is.null(notes) && nzchar(trimws(notes))) body$notes <- trimws(as.character(notes)[1])
  if (!is.null(delta_csi_job_id) && nzchar(trimws(delta_csi_job_id))) {
    body$delta_csi_job_id <- trimws(as.character(delta_csi_job_id)[1])
  }
  if (!is.null(input_stats) && is.list(input_stats)) body$input_stats <- input_stats

  hdrs <- if (!is.null(passphrase) && nzchar(trimws(passphrase))) {
    list(`X-CSI-Passphrase` = trimws(as.character(passphrase)[1]))
  } else {
    NULL
  }
  .genular_request("POST", "/api/v1/csi2/reports", body = body, headers = hdrs, use_cache = FALSE)
}

#' @rdname genular_audit
#' @param limit Integer maximum reports to list (default `50L`).
#' @export
list_audit_reports <- function(limit = 50L) {
  res <- .genular_request(
    "GET",
    "/api/v1/csi2/reports",
    query = list(limit = max(1L, min(100L, as.integer(limit)[1]))),
    use_cache = FALSE
  )
  .rows_to_tibble(res$reports %||% list())
}

#' @rdname genular_audit
#' @param slug Character report slug (`aud_...`).
#' @export
get_audit_report <- function(slug, password = NULL) {
  s <- trimws(as.character(slug)[1])
  if (!nzchar(s)) {
    rlang::abort("`slug` must be a non-empty string.", class = c("genular_validation_error", "genular_error"))
  }
  hdrs <- if (!is.null(password) && nzchar(trimws(password))) {
    list(`X-Audit-Password` = trimws(as.character(password)[1]))
  } else {
    NULL
  }
  .genular_request("GET", sprintf("/api/v1/csi2/reports/%s", s), headers = hdrs, use_cache = FALSE)
}

#' @rdname genular_audit
#' @param report A `genular_audit_report` object or report slug string (`aud_...`).
#' @export
revoke_audit_report <- function(report) {
  s <- if (inherits(report, "genular_audit_report")) {
    trimws(as.character(report$slug %||% "")[1])
  } else {
    trimws(as.character(report)[1])
  }
  if (!nzchar(s)) {
    rlang::abort("A valid `genular_audit_report` or report slug is required.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request("DELETE", sprintf("/api/v1/csi2/reports/%s", s), use_cache = FALSE)
}

#' @rdname genular_audit
#' @export
open_audit_report <- function(report) {
  u <- if (inherits(report, "genular_audit_report")) {
    trimws(as.character(report$url %||% "")[1])
  } else {
    trimws(as.character(report)[1])
  }
  if (!nzchar(u)) {
    rlang::abort("No shareable URL is attached to this report.", class = c("genular_validation_error", "genular_error"))
  }
  utils::browseURL(u)
  invisible(u)
}

#' @export
print.genular_audit_report <- function(x, ...) {
  lock_txt <- if (isTRUE(x$password_protected)) " [password-protected]" else ""
  n_cl <- x$summary$n_clusters %||% nrow(x$clusters)
  n_mk <- x$summary$n_markers_audited %||% nrow(x$markers)
  n_rep <- x$summary$n_canonical_replicated %||% nrow(x$replicated)
  n_nov <- x$summary$n_context_shifted_or_novel %||% nrow(x$cohort_specific)
  n_art <- x$summary$n_technical_or_ambient_artifact %||% nrow(x$artifacts)
  p_bef <- x$summary$mean_purity_before
  p_aft <- x$summary$mean_purity_after
  purity_txt <- if (!is.null(p_bef) && !is.null(p_aft)) {
    sprintf(" | Purity %.1f%% -> %.1f%%", as.numeric(p_bef), as.numeric(p_aft))
  } else {
    ""
  }

  cat(sprintf("Genular Audit Report: %s%s\n", x$title %||% "Cohort Marker Audit", lock_txt))
  cat(sprintf("  URL:      %s\n", if (nzchar(x$url %||% "")) x$url else "(local only, share = FALSE)"))
  cat(sprintf(
    "  Summary:  %s clusters | %s markers | %s Replicated | %s Cohort-Specific (+Delta-CSI) | %s Artifacts%s\n",
    n_cl, n_mk, n_rep, n_nov, n_art, purity_txt
  ))
  cat(sprintf(
    "  Mode:     %s | Context: %s | Retention: %s\n",
    x$delta_csi_mode %||% "de_estimated", x$context %||% "overall", x$retention %||% "90d"
  ))
  if (!is.null(x$provenance$release_id) && nzchar(as.character(x$provenance$release_id))) {
    cat(sprintf("  Release:  %s\n", x$provenance$release_id))
  }
  invisible(x)
}

#' @export
as.data.frame.genular_audit_report <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame(x$markers, row.names = row.names, optional = optional, ...)
}

.prepare_markers_for_audit <- function(
    data,
    cluster_col = NULL,
    assay = NULL,
    min_log2fc = 0.25,
    max_padj = 0.05,
    top_n_per_cluster = 100L) {
  source_tool <- "r_sdk"

  if (inherits(data, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      rlang::abort("Install `SeuratObject` to pass a Seurat object directly to `genular_audit()`.")
    }
    source_tool <- "seurat"
    clusters <- if (!is.null(cluster_col) && cluster_col %in% colnames(data[[]])) {
      as.character(data[[]][[cluster_col]])
    } else {
      as.character(SeuratObject::Idents(data))
    }
    assay_use <- assay %||% SeuratObject::DefaultAssay(data)
    mat <- .get_seurat_matrix(data, assay_use)
    ml <- .extract_top_markers_from_matrix(mat, clusters, top_n = as.integer(top_n_per_cluster)[1])
    raw_df <- .marker_list_to_df(ml)
  } else if (inherits(data, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      rlang::abort("Install `SummarizedExperiment` to pass a SingleCellExperiment directly to `genular_audit()`.")
    }
    source_tool <- "sce"
    cd <- SummarizedExperiment::colData(data)
    cl_name <- cluster_col %||% "cluster"
    if (!cl_name %in% colnames(cd)) {
      alt <- intersect(c("label", "clusters", "leiden", "seurat_clusters"), colnames(cd))
      if (length(alt) == 0L) rlang::abort(sprintf("Cluster column '%s' not found in colData.", cl_name))
      cl_name <- alt[1]
    }
    anames <- SummarizedExperiment::assayNames(data)
    assay_use <- if (!is.null(assay) && assay %in% anames) assay else if ("logcounts" %in% anames) "logcounts" else 1L
    ml <- .extract_top_markers_from_matrix(SummarizedExperiment::assay(data, assay_use), cd[[cl_name]], top_n = as.integer(top_n_per_cluster)[1])
    raw_df <- .marker_list_to_df(ml)
  } else if (is.character(data) && length(data) == 1L && file.exists(data)) {
    p <- path.expand(data)
    ext <- tolower(tools::file_ext(p))
    sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
    raw_df <- utils::read.table(p, header = TRUE, sep = sep, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "#")
    source_tool <- "r_sdk"
  } else if (is.list(data) && !is.data.frame(data) && !is.null(names(data))) {
    raw_df <- .marker_list_to_df(data)
    source_tool <- "r_sdk"
  } else if (is.data.frame(data)) {
    raw_df <- data
    cols_l <- tolower(trimws(names(raw_df)))
    if (all(c("cluster", "gene") %in% cols_l) || "avg_log2fc" %in% cols_l || "p_val_adj" %in% cols_l || "pct.1" %in% cols_l) {
      source_tool <- "seurat"
    } else if (all(c("group", "names") %in% cols_l) || "logfoldchanges" %in% cols_l || "pvals_adj" %in% cols_l) {
      source_tool <- "scanpy"
    }
  } else {
    rlang::abort(
      "`data` must be a FindAllMarkers/rank_genes_groups data.frame, Seurat object, SingleCellExperiment, named marker list, or CSV/TSV path.",
      class = c("genular_validation_error", "genular_error")
    )
  }

  if (nrow(raw_df) == 0L) {
    rlang::abort("Input marker table is empty.", class = c("genular_validation_error", "genular_error"))
  }

  pick_col <- function(aliases) {
    nms <- names(raw_df)
    low <- tolower(trimws(nms))
    for (a in aliases) {
      hit <- match(a, low)
      if (!is.na(hit)) return(nms[hit])
    }
    NULL
  }

  c_gene <- pick_col(c("gene", "genes", "names", "symbol", "gene_symbol", "feature", "gene_name", "hgnc_symbol", "gene_id"))
  if (is.null(c_gene)) {
    rn <- rownames(raw_df)
    if (!is.null(rn) && !identical(rn, as.character(seq_len(nrow(raw_df))))) {
      raw_df$gene <- as.character(rn)
      c_gene <- "gene"
    } else {
      rlang::abort("Could not locate a gene symbol column ('gene', 'names', 'symbol').", class = c("genular_validation_error", "genular_error"))
    }
  }

  c_cluster <- pick_col(c("cluster", "clusters", "group", "groups", "cell_type", "cell_label", "leiden", "louvain", "ident", "seurat_clusters"))
  c_lfc <- pick_col(c("avg_log2fc", "logfoldchanges", "log2fc", "avg_logfc", "log2_fold_change", "logfc", "lfc", "scores", "score"))
  c_padj <- pick_col(c("p_val_adj", "pvals_adj", "pval_adj", "padj", "fdr", "q", "q_val", "qval", "adj_p_val", "p_val", "pvals"))
  c_pct1 <- pick_col(c("pct.1", "pct_in", "pct_1", "pct_nz_group", "prevalence_target"))
  c_pct2 <- pick_col(c("pct.2", "pct_out", "pct_2", "pct_nz_reference", "prevalence_baseline"))

  n_raw <- nrow(raw_df)
  cl_vec <- if (!is.null(c_cluster)) trimws(as.character(raw_df[[c_cluster]])) else rep("Cluster_0", n_raw)
  gene_vec <- trimws(as.character(raw_df[[c_gene]]))

  lfc_vec <- if (!is.null(c_lfc)) {
    v <- suppressWarnings(as.numeric(raw_df[[c_lfc]]))
    if (tolower(trimws(c_lfc)) %in% c("score", "scores")) v <- pmax(-10, pmin(10, v / 4))
    v[is.na(v)] <- 1.0
    v
  } else {
    rep(1.5, n_raw)
  }

  padj_vec <- if (!is.null(c_padj)) {
    v <- suppressWarnings(as.numeric(raw_df[[c_padj]]))
    v[is.na(v)] <- 0.01
    v
  } else {
    rep(0.001, n_raw)
  }

  norm <- data.frame(
    cluster = cl_vec,
    gene = gene_vec,
    log2fc = lfc_vec,
    pval_adj = padj_vec,
    stringsAsFactors = FALSE
  )
  if (!is.null(c_pct1)) norm$pct_in <- suppressWarnings(as.numeric(raw_df[[c_pct1]]))
  if (!is.null(c_pct2)) norm$pct_out <- suppressWarnings(as.numeric(raw_df[[c_pct2]]))

  norm <- norm[nzchar(norm$gene) & !is.na(norm$gene), , drop = FALSE]
  pos_keep <- norm$log2fc >= as.numeric(min_log2fc)[1]
  if (any(pos_keep)) norm <- norm[pos_keep, , drop = FALSE]
  if (!is.null(c_padj) && !is.null(max_padj)) {
    sig_keep <- norm$pval_adj <= as.numeric(max_padj)[1]
    if (any(sig_keep)) norm <- norm[sig_keep, , drop = FALSE]
  }

  ord <- order(norm$cluster, -norm$log2fc, norm$pval_adj)
  norm <- norm[ord, , drop = FALSE]
  norm <- norm[!duplicated(paste0(norm$cluster, "\x1f", norm$gene)), , drop = FALSE]

  cap <- max(5L, min(250L, as.integer(top_n_per_cluster)[1]))
  chunks <- split(norm, norm$cluster)
  chunks <- lapply(chunks, function(df_c) utils::head(df_c, cap))
  norm <- do.call(rbind, chunks)
  rownames(norm) <- NULL

  if (is.null(norm) || nrow(norm) == 0L) {
    rlang::abort("No positive markers remained after filtering.", class = c("genular_validation_error", "genular_error"))
  }

  list(
    markers = norm,
    source_tool = source_tool,
    input_stats = list(
      n_raw_rows = as.integer(n_raw),
      n_filtered_rows = as.integer(nrow(norm)),
      min_log2fc = as.numeric(min_log2fc)[1],
      max_padj = as.numeric(max_padj)[1],
      top_n_per_cluster = cap,
      sdk_language = "r"
    )
  )
}

.marker_list_to_df <- function(ml) {
  rows <- list()
  for (cl_name in names(ml)) {
    genes <- as.character(ml[[cl_name]])
    genes <- genes[nzchar(trimws(genes))]
    if (length(genes) == 0L) next
    idx <- seq_along(genes)
    rows[[length(rows) + 1L]] <- data.frame(
      cluster = rep(as.character(cl_name), length(genes)),
      gene = genes,
      log2fc = round(pmax(0.5, 3.2 - 0.04 * idx), 4),
      pval_adj = rep(1e-4, length(genes)),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) return(data.frame())
  do.call(rbind, rows)
}
