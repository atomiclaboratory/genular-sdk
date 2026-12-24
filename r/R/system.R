#' Retrieve Genular Platform Overview, Active CSI Release, Census & Citation
#'
#' Functions for querying active CSI release provenance
#' (`genular_release()`), platform overview (`genular_overview()`), single-cell
#' atlas census counts (`genular_census()`), academic citation metadata
#' (`genular_citation()`), 3D human cell/gene geometry (`get_csi_insights()`),
#' and unified Omnibox autocomplete (`genular_suggest()`).
#'
#' @param use_cache Logical; use release-bound local RDS cache (default `TRUE`).
#' @return `genular_release()` and `get_csi_insights()` return `genular_tbl`
#'   tibbles; `genular_overview()`, `genular_census()`, and
#'   `genular_citation()` return structured named lists.
#' @examples
#' \dontrun{
#' genular_release()
#' get_csi_insights(space = "cells")
#' genular_suggest("CD8A")
#' }
#' @export
genular_overview <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/system/overview", use_cache = use_cache)
}

#' @rdname genular_overview
#' @export
genular_release <- function(use_cache = TRUE) {
  ov <- genular_overview(use_cache = use_cache)
  rel <- if (is.list(ov$release)) ov$release else ov
  tibble::tibble(
    release_id = as.character(rel$release_id %||% ov$release_id %||% NA_character_),
    version = as.character(rel$version %||% ov$version %||% NA_character_),
    derived_generation_id = as.character(rel$derived_generation_id %||% ov$derived_generation_id %||% NA_character_),
    ontology_snapshot_id = as.character(rel$ontology_snapshot_id %||% ov$ontology_snapshot_id %||% NA_character_)
  )
}

#' @rdname genular_overview
#' @export
genular_census <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/system/census-stats", use_cache = use_cache)
}

#' @rdname genular_overview
#' @export
genular_citation <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/system/citation", use_cache = use_cache)
}

#' @rdname genular_overview
#' @param space Character; `"cells"` (994 3D cell coordinates), `"genes"`
#'   (3D marker-complex coordinates), or `"raw"` (full insights list).
#' @export
get_csi_insights <- function(space = c("cells", "genes", "raw"), use_cache = TRUE) {
  space <- match.arg(space)
  data <- .genular_request("GET", "/api/v1/system/csi-insights", use_cache = use_cache)
  if (space == "raw") {
    return(data)
  }
  geom <- if (is.list(data$geometry)) data$geometry else list()
  block <- if (space == "genes") geom$genes_3d else geom$cells_3d
  pts <- if (is.list(block) && !is.null(block$points)) block$points else block
  .as_genular_tbl(.rows_to_tibble(pts), data, endpoint = "/api/v1/system/csi-insights")
}

#' @rdname genular_overview
#' @param query Character search query for unified Omnibox entity autocomplete.
#' @param category Optional entity category filter (`"gene"`, `"cell"`,
#'   `"disease"`, `"pathway"`).
#' @param limit Integer maximum suggestions to return (default `15L`).
#' @export
genular_suggest <- function(query, category = NULL, limit = 15L) {
  q <- list(q = trimws(as.character(query)[1]), limit = max(1L, min(100L, as.integer(limit)[1])))
  if (!is.null(category) && nzchar(category)) {
    q$category <- as.character(category)[1]
  }
  data <- .genular_request("GET", "/api/v1/search/suggest", query = q)
  rows <- data$results %||% data$suggestions %||% (if (is.null(names(data))) data else list())
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/search/suggest")
}

#' @rdname genular_overview
#' @param entity_type Scope for dataset provenance (`"atlas"`, `"gene"`, `"cell"`, `"disease"`, `"tissue"`).
#' @param entity_id Optional entity identifier (e.g. NCBI Gene ID `"925"` or `"CL0000907"`).
#' @param context Optional context filter.
#' @param source_db Optional repository filter (e.g. `"CELLxGENE"`, `"GEO"`).
#' @param offset Integer pagination offset (default `0L`).
#' @param as_tibble Logical; return `studies` as a `genular_tbl` tibble (`TRUE` default).
#' @export
get_dataset_provenance <- function(
    entity_type = "atlas",
    entity_id = "",
    context = "",
    source_db = "",
    query = "",
    limit = 100L,
    offset = 0L,
    as_tibble = TRUE,
    use_cache = TRUE) {
  q <- list(
    entity_type = tolower(trimws(as.character(entity_type)[1])),
    limit = max(1L, min(500L, as.integer(limit)[1])),
    offset = max(0L, as.integer(offset)[1])
  )
  if (nzchar(trimws(as.character(entity_id)[1]))) q$entity_id <- trimws(as.character(entity_id)[1])
  if (nzchar(trimws(as.character(context)[1]))) q$context <- trimws(as.character(context)[1])
  if (nzchar(trimws(as.character(source_db)[1]))) q$source_db <- trimws(as.character(source_db)[1])
  if (nzchar(trimws(as.character(query)[1]))) q$q <- trimws(as.character(query)[1])
  data <- .genular_request("GET", "/api/v1/provenance/datasets", query = q, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$studies %||% list()), data, endpoint = "/api/v1/provenance/datasets")
}
