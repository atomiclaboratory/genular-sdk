#' Proteome x CSI Sequence, Topology, Peptide Mapping & Domain Atlas
#'
#' Query Genular's Proteome x CSI endpoints (`/api/v1/proteome/*`):
#' * `get_proteome_status()`: index availability and joint-space metrics.
#' * `get_proteome_gene()`: topology, isoform soluble-sink risks, paralog
#'   cross-reactivity, domain siblings, and unique epitope windows for a gene/protein.
#' * `map_proteome_peptides()`: map 1 to 200 amino-acid peptides to human genes
#'   and predicted single-cell origins.
#' * `search_proteome_sequence()`: search an amino-acid sequence (FASTA or raw)
#'   against CSI-scored human proteins.
#' * `get_proteome_domains()` and `get_proteome_joint_space()`: query domain-to-lineage
#'   CSI enrichment and joint sequence-vs.-CSI embedding coordinates.
#'
#' @param gene_or_protein_id HGNC symbol, NCBI Gene ID, or UniProt accession.
#' @param include_epitope_windows Logical; include unique antibody epitope windows (`TRUE` default).
#' @param peptides Character vector of 1 to 200 amino-acid peptides (min 6 aa) or
#'   delimited string.
#' @param sequence Amino-acid query sequence (FASTA or raw, >= 15 aa).
#' @param top_k Integer maximum sequence search hits (1 to 30, default `15L`).
#' @param source Domain catalog filter (`"all"`, `"pfam"`, `"interpro"`).
#' @param query Optional search filter string for `get_proteome_domains()`.
#' @param lineage Optional lineage filter.
#' @param limit Integer maximum domain rows (1 to 300, default `80L`).
#' @param include_deorphan Logical; include uncharacterized candidate genes (`TRUE` default).
#' @param limit_pairs Integer max convergent/paralog pairs (1 to 120, default `80L`).
#' @param as_tibble Logical; return a `genular_tbl` tibble when `TRUE`.
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' get_proteome_gene("EGFR")
#' map_proteome_peptides(c("MELAALCRWGLLLALLPPGA"), as_tibble = TRUE)
#' get_proteome_domains(query = "kinase", limit = 20)
#' }
#' @export
get_proteome_status <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/proteome/status", use_cache = use_cache)
}

#' @rdname get_proteome_status
#' @export
get_proteome_gene <- function(gene_or_protein_id, include_epitope_windows = TRUE, use_cache = TRUE) {
  raw <- trimws(as.character(gene_or_protein_id)[1])
  if (!nzchar(raw)) {
    rlang::abort("`gene_or_protein_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(raw, reserved = TRUE)
  .genular_request(
    "GET",
    sprintf("/api/v1/proteome/gene/%s", enc),
    query = list(include_epitope_windows = if (isTRUE(include_epitope_windows)) "1" else "0"),
    use_cache = use_cache
  )
}

#' @rdname get_proteome_status
#' @export
map_proteome_peptides <- function(peptides, as_tibble = FALSE, use_cache = TRUE) {
  if (length(peptides) == 1L && grepl("[\r\n,;\t ]", as.character(peptides)[1])) {
    payload <- trimws(as.character(peptides)[1])
    if (!nzchar(payload)) {
      rlang::abort("`peptides` cannot be empty.", class = c("genular_validation_error", "genular_error"))
    }
  } else {
    vec <- trimws(as.character(peptides))
    vec <- vec[nzchar(vec)]
    if (length(vec) == 0L) {
      rlang::abort("Provide at least one amino-acid peptide.", class = c("genular_validation_error", "genular_error"))
    }
    payload <- as.list(utils::head(vec, 200L))
  }
  data <- .genular_request(
    "POST",
    "/api/v1/proteome/map-peptides",
    body = list(peptides = payload),
    use_cache = use_cache
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$cell_type_origin %||% list()), data, endpoint = "/api/v1/proteome/map-peptides")
}

#' @rdname get_proteome_status
#' @export
search_proteome_sequence <- function(sequence, top_k = 15L, as_tibble = TRUE, use_cache = TRUE) {
  seq_str <- trimws(as.character(sequence)[1])
  if (!nzchar(seq_str)) {
    rlang::abort("`sequence` is required.", class = c("genular_validation_error", "genular_error"))
  }
  data <- .genular_request(
    "POST",
    "/api/v1/proteome/search-sequence",
    body = list(sequence = seq_str, top_k = max(1L, min(30L, as.integer(top_k)[1]))),
    use_cache = use_cache
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$hits %||% list()), data, endpoint = "/api/v1/proteome/search-sequence")
}

#' @rdname get_proteome_status
#' @export
get_proteome_domains <- function(
    source = "all",
    query = "",
    lineage = "",
    limit = 80L,
    include_deorphan = TRUE,
    as_tibble = TRUE,
    use_cache = TRUE) {
  q <- list(
    source = as.character(source)[1],
    q = trimws(as.character(query)[1]),
    lineage = trimws(as.character(lineage)[1]),
    limit = max(1L, min(300L, as.integer(limit)[1])),
    include_deorphan = if (isTRUE(include_deorphan)) "1" else "0"
  )
  data <- .genular_request("GET", "/api/v1/proteome/domains", query = q, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$domains %||% list()), data, endpoint = "/api/v1/proteome/domains")
}

#' @rdname get_proteome_status
#' @export
get_proteome_joint_space <- function(lineage = "", limit_pairs = 80L, use_cache = TRUE) {
  q <- list(
    lineage = trimws(as.character(lineage)[1]),
    limit_pairs = max(1L, min(120L, as.integer(limit_pairs)[1]))
  )
  .genular_request("GET", "/api/v1/proteome/joint-space", query = q, use_cache = use_cache)
}
