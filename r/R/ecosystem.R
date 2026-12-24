#' Tri-Modal Cross-Platform Ecosystem Verification (Genular x Esther x Leonore)
#'
#' Orthogonally verify HGNC gene symbols and Cell Ontology types across the
#' aTomic Laboratory tri-platform ecosystem (`/api/v1/ecosystem/*`):
#' * **Genular**: multi-cohort Cell Significance Index (CSI) reference atlas.
#' * **Esther**: held-out scRNA-seq and Xenium-377 spatial foundation model.
#' * **Leonore**: 13 live flow and spectral PBMC cytometry reference cohorts.
#'
#' @param symbol Character scalar HGNC gene symbol (e.g. `"CD8A"`).
#' @param symbols Character vector of HGNC gene symbols (auto-chunked by 25).
#' @param cell_id Character Cell Ontology ID (e.g. `"CL0000625"`).
#' @param cell_name Optional human-readable cell name hint for cohort selection.
#' @param markers Optional character vector of up to 12 marker symbols for cell
#'   cytometry verification.
#' @param organ Optional anatomical organ hint (e.g. `"lung"`, `"liver"`).
#' @param chunk_size Integer batch size per HTTP request (1 to 25, default `25L`).
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default) or
#'   structured named list (`FALSE`).
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' get_ecosystem_status()
#' verify_trimodal_genes(c("CD8A", "MS4A1", "ERBB2", "NKG7"))
#' verify_trimodal_cell(
#'   "CL0000625",
#'   cell_name = "CD8-positive, alpha-beta T cell",
#'   markers = c("CD8A", "CD3E")
#' )
#' }
#' @export
get_ecosystem_status <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/ecosystem/status", use_cache = use_cache)
}

#' @rdname get_ecosystem_status
#' @export
verify_trimodal_gene <- function(symbol, organ = "", use_cache = TRUE) {
  sym <- toupper(trimws(as.character(symbol)[1]))
  if (!nzchar(sym)) {
    rlang::abort("`symbol` is required.", class = c("genular_validation_error", "genular_error"))
  }
  q <- list(symbol = sym)
  if (nzchar(trimws(as.character(organ)[1]))) {
    q$organ <- trimws(as.character(organ)[1])
  }
  .genular_request("GET", "/api/v1/ecosystem/tri-modal", query = q, use_cache = use_cache)
}

#' @rdname get_ecosystem_status
#' @export
verify_trimodal_genes <- function(
    symbols,
    organ = "",
    chunk_size = 25L,
    as_tibble = TRUE,
    use_cache = TRUE) {
  clean <- unique(toupper(trimws(as.character(symbols))))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    rlang::abort("Provide at least one HGNC gene symbol.", class = c("genular_validation_error", "genular_error"))
  }

  step <- max(1L, min(25L, as.integer(chunk_size)[1]))
  starts <- seq.int(1L, length(clean), by = step)
  all_rows <- list()
  all_details <- list()
  last_data <- list()

  for (s in starts) {
    batch <- clean[s:min(length(clean), s + step - 1L)]
    body <- list(symbols = as.list(batch))
    if (nzchar(trimws(as.character(organ)[1]))) {
      body$organ <- trimws(as.character(organ)[1])
    }
    data <- .genular_request("POST", "/api/v1/ecosystem/tri-modal/batch", body = body, use_cache = use_cache)
    last_data <- data
    rows <- data$results %||% list()
    if (length(rows) > 0L) {
      all_rows <- c(all_rows, rows)
    }
    if (is.list(data$details)) {
      all_details <- utils::modifyList(all_details, data$details)
    }
  }

  if (!isTRUE(as_tibble)) {
    return(list(available = TRUE, mode = "gene_batch", n_requested = length(clean), results = all_rows, details = all_details))
  }
  .as_genular_tbl(.rows_to_tibble(all_rows), last_data, endpoint = "/api/v1/ecosystem/tri-modal/batch")
}

#' @rdname get_ecosystem_status
#' @export
verify_trimodal_cell <- function(
    cell_id,
    cell_name = "",
    markers = NULL,
    organ = "",
    use_cache = TRUE) {
  cid <- gsub(":", "", toupper(trimws(as.character(cell_id)[1])))
  if (!nzchar(cid)) {
    rlang::abort("`cell_id` (e.g. 'CL0000625') is required.", class = c("genular_validation_error", "genular_error"))
  }
  q <- list(cell_id = cid)
  if (nzchar(trimws(as.character(cell_name)[1]))) {
    q$cell_name <- trimws(as.character(cell_name)[1])
  }
  if (!is.null(markers) && length(markers) > 0L) {
    cm <- utils::head(toupper(trimws(as.character(markers))), 12L)
    cm <- cm[nzchar(cm)]
    if (length(cm) > 0L) {
      q$markers <- paste(cm, collapse = ",")
    }
  }
  if (nzchar(trimws(as.character(organ)[1]))) {
    q$organ <- trimws(as.character(organ)[1])
  }
  .genular_request("GET", "/api/v1/ecosystem/tri-modal", query = q, use_cache = use_cache)
}
