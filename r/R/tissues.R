#' Normalize UBERON Tissue Identifiers
#'
#' Normalizes `"UBERON:0002048"` or `"uberon0002048"` into canonical uppercase
#' `"UBERON0002048"`.
#'
#' @param tissue_id Character scalar or vector of UBERON tissue IDs.
#' @return Normalized uppercase tissue ID character vector.
#' @examples
#' normalize_tissue_id("UBERON:0002048")
#' @export
normalize_tissue_id <- function(tissue_id) {
  vapply(as.character(tissue_id), function(t_id) {
    clean <- trimws(t_id)
    if (grepl("\\|", clean)) clean else toupper(gsub(":", "", clean))
  }, character(1), USE.NAMES = FALSE)
}

#' Human Tissue & Organ Atlas, Intra-Organ Disease Rewiring & Tissue Comparison
#'
#' Programmatic interface to Genular's UBERON tissue endpoints
#' (`/api/v1/tissues`, `/api/v1/tissue/*`):
#' * `list_tissues()`: browse and filter CSI-profiled human tissues and organs.
#' * `get_tissue_details()`: full cellular ecosystem, organ-exclusive markers,
#'   pathways, surfaceome safety, and profiled diseases for one UBERON tissue.
#' * `suggest_tissues()`: fast autocomplete across CSI-profiled UBERON tissues.
#' * `get_tissue_disease_rewiring()`: matched resident-cell disease-vs.-healthy
#'   CSI shifts strictly inside a single organ (requires API key).
#' * `compare_tissues()`: cross-organ resident cell plasticity and differential
#'   marker comparison between two tissues (requires API key).
#'
#' @param search,query Optional search query string.
#' @param system Organ system filter (default `"all"`).
#' @param filter Coverage filter (`"all"`, `"healthy"`, `"disease"`, `"matched"`, `"vital"`).
#' @param sort Sort key (`"recommended"`, `"cells_desc"`, `"ncells_desc"`,
#'   `"diseases_desc"`, `"name_asc"`, `"name_desc"`).
#' @param page Integer page number.
#' @param limit Integer result limit.
#' @param tissue_id,tissue_id_1,tissue_id_2 UBERON tissue IDs (e.g. `"UBERON0002048"`).
#' @param disease_id Disease Ontology ID (e.g. `"MONDO0100096"`).
#' @param exclude_housekeeping Logical; exclude ubiquitous housekeeping genes (default `TRUE`).
#' @param bucket Character comparison slice: `"differential"`, `"unique1"`,
#'   `"unique2"`, or `"common"`.
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' list_tissues(search = "lung", limit = 5)
#' get_tissue_details("UBERON0002048", limit = 50)
#' compare_tissues("UBERON0002048", "UBERON0000178", limit = 25)
#' }
#' @export
list_tissues <- function(
    search = "",
    system = "all",
    filter = "all",
    sort = "recommended",
    page = 1L,
    limit = 24L,
    as_tibble = TRUE) {
  q <- list(
    page = max(1L, as.integer(page)[1]),
    limit = max(1L, min(100L, as.integer(limit)[1])),
    search = trimws(as.character(search)[1]),
    system = as.character(system)[1],
    filter = as.character(filter)[1],
    sort = as.character(sort)[1]
  )
  data <- .genular_request("GET", "/api/v1/tissues", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/tissues")
}

#' @rdname list_tissues
#' @export
get_tissue_details <- function(tissue_id, limit = 250L) {
  tid <- normalize_tissue_id(tissue_id)[1]
  if (!nzchar(tid)) {
    rlang::abort("`tissue_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(tid, reserved = TRUE)
  .genular_request(
    "GET",
    sprintf("/api/v1/tissue/%s", enc),
    query = list(limit = max(20L, min(500L, as.integer(limit)[1])))
  )
}

#' @rdname list_tissues
#' @export
suggest_tissues <- function(query = "", limit = 12L, as_tibble = TRUE) {
  data <- .genular_request(
    "POST",
    "/api/v1/tissues/suggest",
    body = list(query = trimws(as.character(query)[1]), limit = max(1L, min(30L, as.integer(limit)[1])))
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/tissues/suggest")
}

#' @rdname list_tissues
#' @export
get_tissue_disease_rewiring <- function(tissue_id, disease_id) {
  tid <- normalize_tissue_id(tissue_id)[1]
  did <- normalize_disease_id(disease_id)[1]
  if (!nzchar(tid) || !nzchar(did)) {
    rlang::abort("Both `tissue_id` and `disease_id` are required.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/tissue/disease-rewiring",
    body = list(tissueId = tid, diseaseId = did)
  )
}

#' @rdname list_tissues
#' @export
compare_tissues <- function(
    tissue_id_1,
    tissue_id_2,
    limit = 50L,
    exclude_housekeeping = TRUE,
    bucket = c("differential", "unique1", "unique2", "common"),
    as_tibble = TRUE) {
  bucket <- match.arg(bucket)
  t1 <- normalize_tissue_id(tissue_id_1)[1]
  t2 <- normalize_tissue_id(tissue_id_2)[1]
  if (!nzchar(t1) || !nzchar(t2)) {
    rlang::abort("Both `tissue_id_1` and `tissue_id_2` are required.", class = c("genular_validation_error", "genular_error"))
  }
  data <- .genular_request(
    "POST",
    "/api/v1/tissue/compare",
    body = list(
      tissue_id_1 = t1,
      tissue_id_2 = t2,
      limit = max(1L, min(500L, as.integer(limit)[1])),
      excludeHousekeeping = isTRUE(exclude_housekeeping)
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  rows <- data[[bucket]] %||% data$differential %||% list()
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/tissue/compare")
}
