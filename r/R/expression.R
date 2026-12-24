#' Hybrid Atlas and Single-Study Expression Explorer
#'
#' Query exact cell-weighted multi-gene single-cell expression dotplot/heatmap
#' matrices across the human atlas, tissue/disease slices, paired healthy
#' comparisons, or individual external studies (`/api/v1/expression/*`):
#' * `get_expression_status()`: index summary, curated starter panels, and top scopes.
#' * `search_expression_genes()`, `search_expression_cells()`, and
#'   `search_expression_studies()`: autocomplete indexed genes, cell types, and studies.
#' * `query_expression_dotplot()`: multi-gene expression matrix with `% expressing`,
#'   mean log-expression, CSI score, log2FC, and study replication.
#' * `get_expression_dot_profile()`: organ-by-organ and disease-vs.-healthy
#'   expression breakdown for one `(gene, cell_id)` dot.
#'
#' @param query Character search query string.
#' @param limit Integer result limit.
#' @param source_db Optional external study repository filter (e.g. `"GEO"`, `"CELLxGENE"`).
#' @param tissue_id,tissue Optional UBERON tissue ID filter.
#' @param disease_id,disease Optional Disease Ontology ID filter.
#' @param genes Character vector (or comma-separated string) of HGNC gene symbols.
#' @param mode Character query mode (`"atlas"` or `"study"`).
#' @param study Optional study key when `mode = "study"`.
#' @param lineage Optional lineage filter.
#' @param split_by Character split mode (`"none"`, `"disease"`, `"tissue"`).
#' @param sort_rows Optional row sorting strategy.
#' @param max_cell_types Integer maximum cell-type rows to return (default `35L`).
#' @param min_cells Optional minimum single-cell count threshold.
#' @param compare_healthy Logical; compute paired disease-vs.-healthy expression shifts.
#' @param focus_cells Optional character vector of `CL` cell IDs to highlight or isolate.
#' @param only_focus_cells Logical; return only `focus_cells` rows.
#' @param gene Single HGNC gene symbol for `get_expression_dot_profile()`.
#' @param cell_id Single Cell Ontology ID for `get_expression_dot_profile()`.
#' @param as_tibble Logical; return a tidy long-format `genular_tbl` tibble (`TRUE` default).
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' dot_tbl <- query_expression_dotplot(
#'   c("CD3D", "CD8A", "MS4A1", "NKG7"),
#'   tissue = "UBERON0000178",
#'   max_cell_types = 15
#' )
#' dp <- get_expression_dot_profile("CD8A", "CL0000907")
#' }
#' @export
get_expression_status <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/expression/status", use_cache = use_cache)
}

#' @rdname get_expression_status
#' @export
search_expression_genes <- function(query = "", limit = 20L, as_tibble = TRUE) {
  q <- list(q = trimws(as.character(query)[1]), limit = max(1L, min(100L, as.integer(limit)[1])))
  data <- .genular_request("GET", "/api/v1/expression/genes", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/expression/genes")
}

#' @rdname get_expression_status
#' @export
search_expression_cells <- function(query = "", limit = 25L, as_tibble = TRUE) {
  q <- list(q = trimws(as.character(query)[1]), limit = max(1L, min(100L, as.integer(limit)[1])))
  data <- .genular_request("GET", "/api/v1/expression/cells", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/expression/cells")
}

#' @rdname get_expression_status
#' @export
search_expression_studies <- function(
    query = "",
    source_db = "",
    tissue_id = "",
    disease_id = "",
    limit = 40L,
    as_tibble = TRUE) {
  q <- list(
    q = trimws(as.character(query)[1]),
    limit = max(1L, min(100L, as.integer(limit)[1]))
  )
  if (nzchar(trimws(as.character(source_db)[1]))) q$source_db <- trimws(as.character(source_db)[1])
  if (nzchar(trimws(as.character(tissue_id)[1]))) q$tissue_id <- normalize_tissue_id(tissue_id)[1]
  if (nzchar(trimws(as.character(disease_id)[1]))) q$disease_id <- normalize_disease_id(disease_id)[1]
  data <- .genular_request("GET", "/api/v1/expression/studies", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/expression/studies")
}

#' @rdname get_expression_status
#' @export
query_expression_dotplot <- function(
    genes,
    mode = "atlas",
    study = NULL,
    tissue = NULL,
    disease = NULL,
    lineage = NULL,
    split_by = "none",
    sort_rows = NULL,
    max_cell_types = 35L,
    min_cells = NULL,
    compare_healthy = FALSE,
    focus_cells = NULL,
    only_focus_cells = FALSE,
    as_tibble = TRUE,
    use_cache = TRUE) {
  if (length(genes) == 1L && grepl("[,;]", as.character(genes)[1])) {
    gene_vec <- unlist(strsplit(as.character(genes)[1], "[,;]"))
  } else {
    gene_vec <- as.character(genes)
  }
  gene_vec <- toupper(trimws(gene_vec))
  gene_vec <- gene_vec[nzchar(gene_vec)]
  if (length(gene_vec) == 0L) {
    rlang::abort("At least one HGNC gene symbol is required.", class = c("genular_validation_error", "genular_error"))
  }

  body <- list(
    mode = tolower(trimws(as.character(mode)[1])),
    genes = as.list(gene_vec),
    split_by = tolower(trimws(as.character(split_by)[1])),
    max_cell_types = max(1L, as.integer(max_cell_types)[1]),
    compare_healthy = isTRUE(compare_healthy),
    only_focus_cells = isTRUE(only_focus_cells)
  )
  if (!is.null(study) && nzchar(trimws(as.character(study)[1]))) body$study <- trimws(as.character(study)[1])
  if (!is.null(tissue) && nzchar(trimws(as.character(tissue)[1]))) body$tissue <- normalize_tissue_id(tissue)[1]
  if (!is.null(disease) && nzchar(trimws(as.character(disease)[1]))) body$disease <- normalize_disease_id(disease)[1]
  if (!is.null(lineage) && nzchar(trimws(as.character(lineage)[1]))) body$lineage <- trimws(as.character(lineage)[1])
  if (!is.null(sort_rows) && nzchar(trimws(as.character(sort_rows)[1]))) body$sort_rows <- trimws(as.character(sort_rows)[1])
  if (!is.null(min_cells)) body$min_cells <- max(1L, as.integer(min_cells)[1])
  if (!is.null(focus_cells) && length(focus_cells) > 0L) {
    body$focus_cells <- as.list(normalize_cell_id(as.character(focus_cells)))
  }

  data <- .genular_request("POST", "/api/v1/expression/dotplot", body = body, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }

  gene_meta <- data$genes %||% list()
  raw_rows <- data$rows %||% list()
  flat <- list()
  idx_out <- 1L
  for (row in raw_rows) {
    if (!is.list(row)) next
    base <- list(
      row_id = row$row_id %||% NA_character_,
      cell_id = row$cell_id %||% NA_character_,
      cell_label = row$cell_label %||% NA_character_,
      lineage = row$lineage %||% NA_character_,
      group_id = row$group_id %||% NA_character_,
      group_label = row$group_label %||% NA_character_,
      n_cells = row$n_cells %||% NA_integer_,
      row_n_studies = row$n_studies %||% NA_integer_
    )
    cells_vec <- row$cells %||% list()
    for (j in seq_along(cells_vec)) {
      ginfo <- if (j <= length(gene_meta) && is.list(gene_meta[[j]])) gene_meta[[j]] else list()
      rec <- c(
        base,
        list(
          symbol = ginfo$symbol %||% NA_character_,
          ncbi_gene_id = ginfo$ncbi_gene_id %||% NA_integer_,
          gene_id = ginfo$gene_id %||% NA_character_
        )
      )
      dot <- cells_vec[[j]]
      if (is.list(dot)) {
        for (k in names(dot)) {
          rec[[k]] <- dot[[k]]
        }
      }
      flat[[idx_out]] <- rec
      idx_out <- idx_out + 1L
    }
  }
  .as_genular_tbl(.rows_to_tibble(flat), data, endpoint = "/api/v1/expression/dotplot")
}

#' @rdname get_expression_status
#' @export
get_expression_dot_profile <- function(gene, cell_id, min_cells = 25L, use_cache = TRUE) {
  g <- toupper(trimws(as.character(gene)[1]))
  cid <- normalize_cell_id(cell_id)[1]
  if (!nzchar(g) || !nzchar(cid)) {
    rlang::abort("Both `gene` and `cell_id` are required.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "GET",
    "/api/v1/expression/dot-profile",
    query = list(gene = g, cell = cid, min_cells = max(1L, as.integer(min_cells)[1])),
    use_cache = use_cache
  )
}
