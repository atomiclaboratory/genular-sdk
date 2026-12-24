`%||%` <- function(x, y) {
  if (is.null(x) || (length(x) == 1L && is.na(x) && !is.list(x))) y else x
}

.extract_provenance <- function(payload, endpoint = NULL) {
  if (!is.list(payload)) {
    return(list(endpoint = endpoint))
  }
  rel <- payload$release %||%
    payload$release_provenance %||%
    payload$api_provenance %||%
    payload$provenance %||%
    list()
  if (!is.list(rel)) {
    rel <- list()
  }
  cb <- if (is.list(rel$cache_binding)) rel$cache_binding else list()

  prov <- list(
    release_id = rel$csiReleaseId %||% rel$release_id %||% cb$csiReleaseId %||% payload$release_id %||% NULL,
    derived_generation_id = rel$csiDerivedGenerationId %||% rel$derived_generation_id %||% cb$csiDerivedGenerationId %||% payload$derived_generation_id %||% NULL,
    ontology_snapshot_id = rel$csiOntologySnapshotId %||% rel$ontology_snapshot_id %||% cb$csiOntologySnapshotId %||% payload$ontology_snapshot_id %||% NULL,
    version = rel$csiVersion %||% rel$version %||% cb$csiVersion %||% payload$version %||% NULL,
    metric = payload$metric %||% rel$value_field %||% NULL,
    baseline_selector = payload$baselineSelector %||% payload$baseline_mode %||% rel$baseline_selector %||% NULL,
    endpoint = endpoint
  )
  Filter(Negate(is.null), prov)
}

.as_genular_tbl <- function(df, payload = NULL, endpoint = NULL) {
  tbl <- tibble::as_tibble(df)
  prov <- .extract_provenance(payload, endpoint = endpoint)
  attr(tbl, "genular_provenance") <- prov
  class(tbl) <- unique(c("genular_tbl", class(tbl)))
  tbl
}

#' Extract CSI Release Provenance Attached to a Genular Result
#'
#' Retrieves the immutable `release_id`, `version`, `derived_generation_id`,
#' `ontology_snapshot_id`, and endpoint metadata recorded on any tibble or list
#' returned by `genular` functions.
#'
#' @param x A `genular_tbl` tibble or Genular response list.
#' @return A named list of release provenance metadata.
#' @examples
#' \dontrun{
#' markers <- get_cell_markers("CL0000907", limit = 10)
#' genular_provenance(markers)
#' }
#' @export
genular_provenance <- function(x) {
  prov <- attr(x, "genular_provenance", exact = TRUE)
  if (!is.null(prov)) {
    return(prov)
  }
  if (is.list(x)) {
    return(.extract_provenance(x))
  }
  list()
}
