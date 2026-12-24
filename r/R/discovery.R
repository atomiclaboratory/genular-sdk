#' Cross-Axis Discovery Atlases: Organ Plasticity & Pan-Disease Convergence
#'
#' Query Genular's cross-axis discovery atlases (`/api/v1/discovery/*`):
#' * `get_discovery_status()`: atlas readiness and summary statistics.
#' * `get_organ_plasticity_atlas()` and `get_cell_organ_plasticity()`: inspect
#'   multi-organ cell plasticity and organ-restricted surface zip-codes.
#' * `get_pan_disease_atlas()` and `get_disease_convergence()`: inspect shared
#'   cross-organ disease transcriptional programs and target repurposing leads.
#'
#' @param cell_id Optional Cell Ontology ID (e.g. `"CL0000235"` for macrophage).
#' @param pair Optional disease-pair key (`"MONDO...__MONDO..."`) for
#'   `get_pan_disease_atlas()`.
#' @param disease_id Disease Ontology ID (e.g. `"MONDO0100096"`).
#' @param as_tibble Logical; when `TRUE`, return the atlas leaderboard or
#'   top cross-organ pairs as a `genular_tbl` tibble (`FALSE` returns full list).
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' get_discovery_status()
#' get_organ_plasticity_atlas(as_tibble = TRUE)
#' get_cell_organ_plasticity("CL0000235")
#' get_disease_convergence("MONDO0100096")
#' }
#' @export
get_discovery_status <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/discovery/status", use_cache = use_cache)
}

#' @rdname get_discovery_status
#' @export
get_organ_plasticity_atlas <- function(cell_id = NULL, as_tibble = FALSE, use_cache = TRUE) {
  q <- if (!is.null(cell_id) && nzchar(trimws(as.character(cell_id)[1]))) {
    list(cell_id = normalize_cell_id(cell_id)[1])
  } else {
    NULL
  }
  data <- .genular_request("GET", "/api/v1/discovery/organ-plasticity", query = q, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$leaderboard %||% list()), data, endpoint = "/api/v1/discovery/organ-plasticity")
}

#' @rdname get_discovery_status
#' @export
get_cell_organ_plasticity <- function(cell_id, use_cache = TRUE) {
  cid <- normalize_cell_id(cell_id)[1]
  if (!nzchar(cid)) {
    rlang::abort("`cell_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(cid, reserved = TRUE)
  .genular_request("GET", sprintf("/api/v1/discovery/organ-plasticity/%s", enc), use_cache = use_cache)
}

#' @rdname get_discovery_status
#' @export
get_pan_disease_atlas <- function(pair = NULL, as_tibble = FALSE, use_cache = TRUE) {
  q <- if (!is.null(pair) && nzchar(trimws(as.character(pair)[1]))) {
    list(pair = trimws(as.character(pair)[1]))
  } else {
    NULL
  }
  data <- .genular_request("GET", "/api/v1/discovery/pan-disease-convergence", query = q, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$top_cross_organ_pairs %||% list()), data, endpoint = "/api/v1/discovery/pan-disease-convergence")
}

#' @rdname get_discovery_status
#' @export
get_disease_convergence <- function(disease_id, use_cache = TRUE) {
  did <- normalize_disease_id(disease_id)[1]
  if (!nzchar(did)) {
    rlang::abort("`disease_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(did, reserved = TRUE)
  .genular_request("GET", sprintf("/api/v1/discovery/pan-disease-convergence/%s", enc), use_cache = use_cache)
}
