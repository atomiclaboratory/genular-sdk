#' Browse 20,813 Reactome & GO Pathways and Run ORA / Cell-State GSEA
#'
#' Programmatic interface to the Genular Pathway & Gene Ontology Hub:
#' * `list_pathways()`: browse and filter 20,813 Reactome + GO pathways.
#' * `get_pathway_details()` & `get_pathway_associations()`: ranked member
#'   genes, CSI enriched cell compartments, and related diseases.
#' * `suggest_pathways()`, `get_pathway_contexts()`, `find_pathways_from_genes()`.
#' * `run_pathway_ora()`: multi-gene-set Over-Representation Analysis (ORA).
#' * `profile_state_pathways()`, `compare_pathway_profiles()`, `run_state_gsea()`.
#'
#' @param search,query Character search keyword or accession.
#' @param pathway_id Reactome (`"R-HSA-1280218"`) or GO (`"GO:0006955"`) ID.
#' @param source,pathway_source Ontology source filter (`"all"`, `"both"`,
#'   `"reactome"`, or `"go"`).
#' @param aspect GO aspect filter (`"all"`, `"pathway"`, `"process"`,
#'   `"function"`, `"component"`).
#' @param sort Sort key (`"genes_desc"`, `"genes_asc"`, `"name_asc"`, `"curated"`).
#' @param page Integer page index.
#' @param limit,member_limit Integer result limit.
#' @param target Character slice for `get_pathway_associations()`: `"cells"`,
#'   `"members"`, or `"diseases"`.
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default).
#' @return A `genular_tbl` [tibble::tibble()] or structured GSEA/ORA list.
#' @examples
#' \dontrun{
#' list_pathways(search = "Adaptive Immune", source = "reactome", limit = 5)
#' get_pathway_associations("R-HSA-1280218", target = "cells")
#' run_pathway_ora(list(T_Cell = c("CD8A", "CD8B", "CD3D", "LCK")), pathway_source = "reactome")
#' }
#' @export
list_pathways <- function(
    search = "",
    source = "all",
    aspect = "all",
    sort = "genes_desc",
    page = 1L,
    limit = 25L,
    as_tibble = TRUE) {
  data <- .genular_request(
    "GET",
    "/api/v1/pathways",
    query = list(
      page = max(1L, as.integer(page)[1]),
      limit = max(1L, min(100L, as.integer(limit)[1])),
      search = trimws(as.character(search)[1]),
      source = as.character(source)[1],
      aspect = as.character(aspect)[1],
      sort = as.character(sort)[1]
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/pathways")
}

#' @rdname list_pathways
#' @export
get_pathway_details <- function(pathway_id, member_limit = 250L) {
  pid <- trimws(as.character(pathway_id)[1])
  enc <- utils::URLencode(pid, reserved = FALSE)
  .genular_request(
    "GET",
    sprintf("/api/v1/pathway/%s", enc),
    query = list(limit = max(10L, min(500L, as.integer(member_limit)[1])))
  )
}

#' @rdname list_pathways
#' @export
get_pathway_associations <- function(
    pathway_id,
    target = c("cells", "members", "diseases"),
    member_limit = 250L) {
  target <- match.arg(target)
  data <- get_pathway_details(pathway_id, member_limit = member_limit)
  rows <- switch(target,
    cells = data$enrichedCells %||% list(),
    members = data$members %||% list(),
    diseases = data$relatedDiseases %||% list()
  )
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = sprintf("/api/v1/pathway/%s", pathway_id))
}

#' @rdname list_pathways
#' @export
suggest_pathways <- function(query, source = "both", limit = 25L, as_tibble = TRUE) {
  data <- .genular_request(
    "POST",
    "/api/v1/pathways/suggest",
    body = list(query = trimws(as.character(query)[1]), source = as.character(source)[1], limit = max(1L, min(100L, as.integer(limit)[1])))
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/pathways/suggest")
}

#' @rdname list_pathways
#' @export
get_pathway_contexts <- function(pathway_id, limit = 15L, as_tibble = TRUE) {
  data <- .genular_request(
    "POST",
    "/api/v1/pathways/contexts",
    body = list(pathway_id = trimws(as.character(pathway_id)[1]), limit = max(1L, min(50L, as.integer(limit)[1])))
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$contexts %||% list()), data, endpoint = "/api/v1/pathways/contexts")
}

#' @rdname list_pathways
#' @param gene_symbols Character vector of HGNC gene symbols.
#' @export
find_pathways_from_genes <- function(gene_symbols, source = "both", as_tibble = TRUE) {
  clean <- unique(toupper(trimws(as.character(gene_symbols))))
  clean <- clean[nzchar(clean)]
  data <- .genular_request(
    "POST",
    "/api/v1/pathways/from-genes",
    body = list(geneSymbols = as.list(clean), type = as.character(source)[1])
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/pathways/from-genes")
}

#' @rdname list_pathways
#' @param gene_sets Character vector of symbols or named list of gene sets.
#' @param pathway_ids Optional character vector of specific pathway IDs to test.
#' @export
run_pathway_ora <- function(
    gene_sets,
    pathway_source = "both",
    pathway_ids = NULL,
    as_tibble = TRUE) {
  named_sets <- if (is.character(gene_sets)) {
    list(query_set = as.list(toupper(trimws(gene_sets[nzchar(trimws(gene_sets))]))))
  } else {
    lapply(gene_sets, function(v) as.list(toupper(trimws(as.character(v)[nzchar(trimws(as.character(v)))]))))
  }
  body <- list(userGeneSets = named_sets, pathwaySource = as.character(pathway_source)[1])
  if (!is.null(pathway_ids)) body$pathwayIds <- as.list(as.character(pathway_ids))

  data <- .genular_request("POST", "/api/v1/cell-forge/pathway-analysis", body = body)
  if (!isTRUE(as_tibble) || !is.list(data)) {
    return(data)
  }
  rows <- list()
  for (sname in names(data)) {
    items <- data[[sname]]
    if (is.list(items)) {
      for (it in items) {
        if (is.list(it)) {
          rows[[length(rows) + 1L]] <- c(list(gene_set = sname), it)
        }
      }
    }
  }
  .rows_to_tibble(rows)
}

#' @rdname list_pathways
#' @param cell_id Cell Ontology ID for state-based ORA or GSEA.
#' @param context CSI context string (default `"overall"`).
#' @param top_n_genes Integer number of top state markers for ORA.
#' @param baseline Character CSI baseline mode (default `"primary"`).
#' @param gene_set Character `"all"` or `"protein_coding"`.
#' @export
profile_state_pathways <- function(
    cell_id,
    context = "overall",
    top_n_genes = 100L,
    pathway_source = "both",
    baseline = "primary",
    gene_set = "all") {
  .genular_request(
    "POST",
    "/api/v1/cell-forge/pathway-profile-from-state",
    body = list(
      cell_id = normalize_cell_id(cell_id)[1],
      context = as.character(context)[1],
      top_n_genes = max(5L, min(500L, as.integer(top_n_genes)[1])),
      pathwaySource = as.character(pathway_source)[1],
      baselineSelector = as.character(baseline)[1],
      geneSet = as.character(gene_set)[1]
    )
  )
}

#' @rdname list_pathways
#' @param groups Named list of gene sets or list of group descriptors.
#' @export
compare_pathway_profiles <- function(groups, pathway_source = "both") {
  norm_groups <- if (is.list(groups) && !is.null(names(groups))) {
    lapply(groups, function(v) as.list(as.character(v)))
  } else {
    groups
  }
  .genular_request(
    "POST",
    "/api/v1/cell-forge/compare-pathway-profiles",
    body = list(groups = norm_groups, pathwaySource = as.character(pathway_source)[1])
  )
}

#' @rdname list_pathways
#' @export
run_state_gsea <- function(cell_id, pathway_id, context = "overall", baseline = "primary", gene_set = "all") {
  .genular_request(
    "POST",
    "/api/v1/cell-forge/gsea-details",
    body = list(
      cell_id = normalize_cell_id(cell_id)[1],
      context = as.character(context)[1],
      pathway_id = trimws(as.character(pathway_id)[1]),
      baselineSelector = as.character(baseline)[1],
      geneSet = as.character(gene_set)[1]
    )
  )
}

#' @rdname list_pathways
#' @param disease_id Disease Ontology ID (e.g. `"MONDO0100096"`).
#' @export
get_pathway_disease_rewiring <- function(pathway_id, disease_id) {
  pid <- trimws(as.character(pathway_id)[1])
  did <- normalize_disease_id(disease_id)[1]
  if (!nzchar(pid) || !nzchar(did)) {
    rlang::abort("Both `pathway_id` and `disease_id` are required.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request(
    "POST",
    "/api/v1/pathways/disease-rewiring",
    body = list(pathwayId = pid, diseaseId = did)
  )
}
