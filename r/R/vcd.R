#' Virtual Cell Designer (VCD): Identity Projection, Deconvolution & Trajectories
#'
#' Programmatic interface to the Genular Virtual Cell Designer vector engine
#' (`/api/v1/cell-forge/*`):
#' * `validate_gene_symbols()`: normalize and validate HGNC symbols / aliases.
#' * `predict_cell_identity()`: project a differentially expressed gene
#'   signature onto CSI calibrated Cell Ontology profiles.
#' * `compare_gene_signatures()`: Jaccard overlap and HGNC-normalized set diff.
#' * `compare_cell_states()`: direct differential comparison between two
#'   `(cell_id, context)` CSI vectors.
#' * `query_genes_by_annotation()`: retrieve top markers by tissue/disease/cell.
#' * `deconvolve_bulk()`: deconvolve a bulk RNA-seq or pseudobulk expression
#'   `matrix`, `data.frame`, `SummarizedExperiment`, or CSV file.
#' * `analyze_trajectory()` & `analyze_trajectory_heatmap()`: multi-state
#'   ordered transcriptional trajectory dynamics.
#' * `share_vcd_session()` & `get_vcd_session()`.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param tax_id Integer NCBI Taxonomy ID (default `9606L`).
#' @param context Character CSI context (default `"overall"`).
#' @param baseline Character CSI baseline (`"primary"`, `"sibling"`,
#'   `"lineage"`, `"broad"`).
#' @param gene_set Character `"all"` or `"protein_coding"`.
#' @param confidence_classes Optional character vector of confidence classes
#'   (e.g. `c("A", "B")`).
#' @param limit Integer maximum results to return.
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default).
#' @return A `genular_tbl` [tibble::tibble()] or structured analysis list.
#' @examples
#' \dontrun{
#' predict_cell_identity(c("CD8A", "CD8B", "GZMB", "PRF1", "CD3D"))
#' }
#' @export
validate_gene_symbols <- function(genes, tax_id = 9606L) {
  clean <- trimws(as.character(genes))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    rlang::abort("`genes` must be a non-empty character vector.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/cell-forge/validate-genes",
    body = list(genes = as.list(clean), taxId = as.integer(tax_id)[1])
  )
}

#' @rdname validate_gene_symbols
#' @export
predict_cell_identity <- function(
    genes,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    confidence_classes = NULL,
    limit = 25L,
    as_tibble = TRUE) {
  clean <- unique(toupper(trimws(as.character(genes))))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L || length(clean) > 1000L) {
    rlang::abort("`genes` must contain between 1 and 1,000 gene symbols.", class = c("genular_validation_error", "genular_error"))
  }
  policy <- if (!is.null(confidence_classes) && length(confidence_classes) > 0L) {
    list(mode = "include_classes", classes = as.list(toupper(as.character(confidence_classes))))
  } else {
    list(mode = "all")
  }
  body <- list(
    genes = as.list(clean),
    context = as.character(context)[1],
    baselineSelector = as.character(baseline)[1],
    geneSet = as.character(gene_set)[1],
    confidencePolicy = policy,
    limit = max(1L, min(500L, as.integer(limit)[1]))
  )
  data <- .genular_request("POST", "/api/v1/cell-forge/analyze", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  rows <- data$predictions %||% data$results %||% list()
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/cell-forge/analyze")
}

#' @rdname validate_gene_symbols
#' @param signature_a,signature_b Character vectors of HGNC gene symbols.
#' @export
compare_gene_signatures <- function(signature_a, signature_b) {
  .genular_request(
    "POST",
    "/api/v1/cell-forge/compare",
    body = list(
      signatureA = as.list(as.character(signature_a)),
      signatureB = as.list(as.character(signature_b))
    )
  )
}

#' @rdname validate_gene_symbols
#' @param cell_a,cell_b Cell Ontology IDs to contrast.
#' @param context_a,context_b Context identifiers for `cell_a` and `cell_b`.
#' @param max_q Optional numeric FDR `q`-value filter.
#' @export
compare_cell_states <- function(
    cell_a,
    context_a,
    cell_b,
    context_b,
    baseline = "primary",
    gene_set = "all",
    max_q = NULL,
    limit = 100L) {
  body <- list(
    sideA = list(cell_id = normalize_cell_id(cell_a)[1], context = as.character(context_a)[1]),
    sideB = list(cell_id = normalize_cell_id(cell_b)[1], context = as.character(context_b)[1]),
    baselineSelector = as.character(baseline)[1],
    geneSet = as.character(gene_set)[1],
    limit = max(1L, min(1000L, as.integer(limit)[1]))
  )
  if (!is.null(max_q)) body$maxQ <- as.numeric(max_q)[1]
  .genular_request("POST", "/api/v1/cell-forge/compare-cells", body = body)
}

#' @rdname validate_gene_symbols
#' @param tissue_id,disease_id,cell_id Optional ontology filters for
#'   `query_genes_by_annotation()`.
#' @export
query_genes_by_annotation <- function(tissue_id = NULL, disease_id = NULL, cell_id = NULL, limit = 50L) {
  body <- list(limit = max(1L, min(500L, as.integer(limit)[1])))
  if (!is.null(tissue_id)) body$tissue_id <- toupper(gsub(":", "", trimws(tissue_id)))
  if (!is.null(disease_id)) body$disease_id <- toupper(gsub(":", "", trimws(disease_id)))
  if (!is.null(cell_id)) body$cell_id <- normalize_cell_id(cell_id)[1]
  .genular_request("POST", "/api/v1/cell-forge/query-by-annotation", body = body)
}

#' @rdname validate_gene_symbols
#' @param expression A genes-by-samples `matrix`, `data.frame` (with rownames =
#'   HGNC symbols or a `"gene"` column), `SummarizedExperiment`, or CSV file path.
#' @param max_results Integer maximum deconvolved cell components per sample.
#' @export
deconvolve_bulk <- function(
    expression,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    max_results = 50L,
    as_tibble = TRUE) {
  tmp_csv <- NULL
  on.exit(if (!is.null(tmp_csv) && file.exists(tmp_csv)) unlink(tmp_csv, force = TRUE), add = TRUE)

  if (is.character(expression) && length(expression) == 1L && file.exists(expression)) {
    upload_path <- path.expand(expression)
  } else {
    if (inherits(expression, "SummarizedExperiment")) {
      if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        rlang::abort("Install `SummarizedExperiment` to deconvolve SummarizedExperiment objects.")
      }
      mat <- as.matrix(SummarizedExperiment::assay(expression, 1L))
    } else if (is.matrix(expression) || inherits(expression, "Matrix")) {
      mat <- as.matrix(expression)
    } else if (is.data.frame(expression)) {
      if ("gene" %in% names(expression)) {
        rn <- as.character(expression$gene)
        mat <- as.matrix(expression[, setdiff(names(expression), "gene"), drop = FALSE])
        rownames(mat) <- rn
      } else {
        mat <- as.matrix(expression)
      }
    } else {
      rlang::abort("`expression` must be a matrix, data.frame, SummarizedExperiment, or CSV file path.", class = c("genular_validation_error", "genular_error"))
    }
    if (is.null(rownames(mat)) || nrow(mat) == 0L) {
      rlang::abort("`expression` must have non-empty HGNC gene symbol row names.", class = c("genular_validation_error", "genular_error"))
    }
    tmp_csv <- tempfile(pattern = "genular_bulk_", fileext = ".csv")
    out_df <- data.frame(gene = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
    utils::write.csv(out_df, file = tmp_csv, row.names = FALSE)
    upload_path <- tmp_csv
  }

  mp <- list(
    expression_file = curl::form_file(upload_path, type = "text/csv"),
    context = as.character(context)[1],
    baselineSelector = as.character(baseline)[1],
    geneSet = as.character(gene_set)[1],
    maxResults = as.character(max(1L, min(1000L, as.integer(max_results)[1])))
  )
  data <- .genular_request("POST", "/api/v1/cell-forge/deconvolve-bulk", multipart = mp, use_cache = FALSE)
  if (!isTRUE(as_tibble)) {
    return(data)
  }

  rows <- data$results %||% data$cell_types %||% data$estimates %||% data$predictions %||% list()
  if (length(rows) == 0L && is.list(data$samples)) {
    flat <- list()
    for (s_obj in data$samples) {
      if (!is.list(s_obj)) next
      sname <- s_obj$sample %||% s_obj$sample_id %||% s_obj$name %||% NA_character_
      comps <- s_obj$components %||% s_obj$predictions %||% s_obj$results %||% list()
      for (ent in comps) {
        if (is.list(ent)) {
          flat[[length(flat) + 1L]] <- c(list(sample = sname), ent)
        }
      }
    }
    rows <- flat
  }
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/cell-forge/deconvolve-bulk")
}

#' @rdname validate_gene_symbols
#' @param states A list of `list(cell_id = ..., context = ...)` state specs or a
#'   `data.frame` with `cell_id` and `context` columns.
#' @param top_n Integer top trajectory genes for heatmap calculation.
#' @export
analyze_trajectory <- function(states, baseline = "primary", gene_set = "all", limit = 25L) {
  norm_states <- .normalize_state_list(states)
  .genular_request(
    "POST",
    "/api/v1/cell-forge/trajectory",
    body = list(
      states = norm_states,
      baselineSelector = as.character(baseline)[1],
      geneSet = as.character(gene_set)[1],
      limit = max(1L, min(500L, as.integer(limit)[1]))
    )
  )
}

#' @rdname validate_gene_symbols
#' @export
analyze_trajectory_heatmap <- function(states, baseline = "primary", gene_set = "all", top_n = 50L) {
  norm_states <- .normalize_state_list(states)
  if (length(norm_states) < 2L) {
    rlang::abort("`analyze_trajectory_heatmap()` requires at least 2 ordered states.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/cell-forge/trajectory-heatmap",
    body = list(
      states = norm_states,
      baselineSelector = as.character(baseline)[1],
      geneSet = as.character(gene_set)[1],
      top_n = max(5L, min(5000L, as.integer(top_n)[1]))
    )
  )
}

.normalize_state_list <- function(states) {
  if (is.data.frame(states)) {
    return(lapply(seq_len(nrow(states)), function(i) {
      list(
        cell_id = normalize_cell_id(states$cell_id[i])[1],
        context = as.character(states$context[i] %||% "overall")[1]
      )
    }))
  }
  lapply(states, function(s) {
    list(
      cell_id = normalize_cell_id(s$cell_id %||% "")[1],
      context = as.character(s$context %||% "overall")[1]
    )
  })
}

#' @rdname validate_gene_symbols
#' @param session_state Named list representing a Virtual Cell Designer session.
#' @param share_id Character session share identifier.
#' @export
share_vcd_session <- function(session_state) {
  .genular_request("POST", "/api/v1/cell-forge/share", body = session_state, use_cache = FALSE)
}

#' @rdname validate_gene_symbols
#' @export
get_vcd_session <- function(share_id) {
  .genular_request("GET", sprintf("/api/v1/cell-forge/share/%s", trimws(as.character(share_id)[1])), use_cache = FALSE)
}

#' @rdname validate_gene_symbols
#' @param contexts Character vector of at least 2 distinct contexts.
#' @export
analyze_vcd_cell_plasticity <- function(
    cell_id,
    contexts,
    top_n = 100L,
    baseline = "primary",
    gene_set = "protein_coding") {
  if (length(contexts) < 2L) {
    rlang::abort("`analyze_vcd_cell_plasticity()` requires at least 2 contexts.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/cell-forge/cell-plasticity",
    body = list(
      cell_id = normalize_cell_id(cell_id)[1],
      contexts = as.list(as.character(contexts)),
      top_n = max(1L, min(5000L, as.integer(top_n)[1])),
      baselineSelector = as.character(baseline)[1],
      geneSet = as.character(gene_set)[1]
    )
  )
}

#' @rdname validate_gene_symbols
#' @param group_results Named list of pathway enrichment results to enhance.
#' @export
enhance_vcd_pathway_comparison <- function(group_results) {
  if (is.null(group_results) || length(group_results) == 0L) {
    rlang::abort("`group_results` is required.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/cell-forge/enhance-pathway-comparison",
    body = list(group_results = group_results)
  )
}
