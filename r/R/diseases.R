#' Normalize Disease Ontology Identifiers
#'
#' Normalizes `"MONDO:0100096"` or `"mondo0100096"` into canonical uppercase
#' `"MONDO0100096"`.
#'
#' @param disease_id Character scalar or vector of disease ontology IDs.
#' @return Normalized uppercase disease ID character vector.
#' @examples
#' normalize_disease_id("MONDO:0100096")
#' @export
normalize_disease_id <- function(disease_id) {
  vapply(as.character(disease_id), function(d) {
    clean <- trimws(d)
    if (grepl("\\|", clean)) clean else toupper(gsub(":", "", clean))
  }, character(1), USE.NAMES = FALSE)
}

#' Explore CSI & ClinGen Diseases, Biomarkers, and Differential Comparisons
#'
#' Functions for querying the Genular Disease Atlas (`/api/v1/disease/*` across
#' curated single-cell CSI and ClinGen diseases):
#' * `search_diseases()`: browse/filter diseases by keyword or gene/cell counts.
#' * `get_disease_details()`: complete profile (`top_genes`, `top_cells`,
#'   `clingen_validity`, `clingen_dosage`, `enriched_pathways`).
#' * `get_disease_associations()`: tidy tibble of top disease genes, altered
#'   cell types, ClinGen records, or pathways.
#' * `compare_diseases()`: contrast two diseases (defaults comparator to
#'   Healthy / Normal `"PATO0000461"`).
#' * `get_disease_contexts()`: find related disease contexts sharing top CSI
#'   markers.
#'
#' @param query Character search keyword (default `""`).
#' @param disease_id,disease_id_1,disease_id_2 Disease Ontology IDs (e.g.
#'   `"MONDO0100096"` for COVID-19, `"PATO0000461"` for Healthy).
#' @param order_by Character sort field (`"gene_count"`, `"cell_count"`, or `"label"`).
#' @param sort_direction Character `"desc"` or `"asc"`.
#' @param baseline Character CSI baseline (`"primary"`, `"sibling"`,
#'   `"lineage"`, `"broad"`).
#' @param page Integer page number.
#' @param limit Integer result limit.
#' @param target Character slice for `get_disease_associations()`: `"genes"`,
#'   `"cells"`, `"clingen"`, or `"pathways"`.
#' @param bucket Character slice for `compare_diseases()`: `"differential"`,
#'   `"unique1"`, `"unique2"`, or `"common"`.
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default).
#' @return A `genular_tbl` [tibble::tibble()] or structured profile list.
#' @examples
#' \dontrun{
#' search_diseases("COVID", limit = 5)
#' get_disease_associations("MONDO0100096", limit = 20)
#' compare_diseases("MONDO0100096", "PATO0000461", limit = 25)
#' }
#' @export
search_diseases <- function(
    query = "",
    order_by = "gene_count",
    sort_direction = "desc",
    baseline = "primary",
    page = 1L,
    limit = 25L,
    as_tibble = TRUE) {
  data <- .genular_request(
    "POST",
    "/api/v1/disease/search",
    body = list(
      query = trimws(as.character(query)[1]),
      orderBy = as.character(order_by)[1],
      sortDirection = as.character(sort_direction)[1],
      baselineSelector = as.character(baseline)[1],
      page = max(1L, as.integer(page)[1]),
      limit = max(1L, min(500L, as.integer(limit)[1]))
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/disease/search")
}

#' @rdname search_diseases
#' @export
get_disease_details <- function(disease_id, limit = 50L, baseline = "primary") {
  did <- normalize_disease_id(disease_id)[1]
  .genular_request(
    "POST",
    "/api/v1/disease/details",
    body = list(
      disease_id = did,
      limit = max(1L, min(500L, as.integer(limit)[1])),
      baselineSelector = as.character(baseline)[1]
    )
  )
}

#' @rdname search_diseases
#' @export
get_disease_associations <- function(
    disease_id,
    baseline = "primary",
    limit = 50L,
    target = c("genes", "cells", "clingen", "pathways")) {
  target <- match.arg(target)
  data <- get_disease_details(disease_id = disease_id, limit = limit, baseline = baseline)
  rows <- switch(target,
    genes = data$top_genes %||% list(),
    cells = data$top_cells %||% list(),
    clingen = data$clingen_validity %||% list(),
    pathways = data$enriched_pathways %||% list()
  )
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/disease/details")
}

#' @rdname search_diseases
#' @export
compare_diseases <- function(
    disease_id_1,
    disease_id_2 = "PATO0000461",
    limit = 50L,
    baseline = "primary",
    bucket = c("differential", "unique1", "unique2", "common"),
    as_tibble = TRUE) {
  bucket <- match.arg(bucket)
  d1 <- normalize_disease_id(disease_id_1)[1]
  d2 <- normalize_disease_id(disease_id_2)[1]
  data <- .genular_request(
    "POST",
    "/api/v1/disease/compare",
    body = list(
      disease_id_1 = d1,
      disease_id_2 = d2,
      limit = max(1L, min(500L, as.integer(limit)[1])),
      baselineSelector = as.character(baseline)[1]
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data[[bucket]] %||% list()), data, endpoint = "/api/v1/disease/compare")
}

#' @rdname search_diseases
#' @export
get_disease_contexts <- function(disease_id, query = NULL, limit = 20L, as_tibble = TRUE) {
  did <- normalize_disease_id(disease_id)[1]
  body <- list(disease_id = did, limit = max(1L, min(100L, as.integer(limit)[1])))
  if (!is.null(query) && nzchar(query)) body$query <- trimws(as.character(query)[1])
  data <- .genular_request("POST", "/api/v1/disease/contexts", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/disease/contexts")
}
