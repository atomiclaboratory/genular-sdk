#' Contextual PPI Networks, ChEMBL Drug Pharmacology, Pfam Domains & PROSITE Motifs
#'
#' Programmatic interface to Genular's 13.18M+ STRING protein-protein
#' interactions, ChEMBL/DrugBank bioactive pharmacology, Pfam domain
#' architectures, and PROSITE structural motifs:
#' * `get_contextual_network()` + `as_igraph()`: contrast baseline vs. target
#'   cell states across STRING PPI or shared ontology networks.
#' * `get_protein_interactions()`: STRING PPI partners for a gene/protein.
#' * `get_protein_drugs()` & `get_drug_targets()`: ChEMBL drug-target pairs.
#' * `get_protein_pfam()`, `get_pfam_proteins()`, `find_pfam_cooccurrence()`.
#' * `get_protein_motifs()`, `get_motif_proteins()`, `find_motif_cooccurrence()`.
#'
#' @param query_value Seed gene symbol (`"CD8A"`) or Cell Ontology ID (`"CL0000907"`).
#' @param query_type Character `"auto"` (default), `"cell"`, or `"gene"`.
#' @param target_cell,baseline_cell Cell Ontology IDs to contrast.
#' @param target_context,baseline_context Context vectors (default `"overall"`).
#' @param context_genes Optional character vector of context genes when
#'   `query_type = "gene"`.
#' @param interaction_source Character `"STRING"` (default) or `"ONTOLOGY"`.
#' @param pathway_category_ids Optional integer vector when
#'   `interaction_source = "ONTOLOGY"`.
#' @param max_top_genes Integer top CSI marker seed count (default `15L`).
#' @param score_threshold Optional numeric minimum CSI score filter.
#' @param baseline Character CSI baseline (default `"primary"`).
#' @return `get_contextual_network()` returns a `genular_network` list with
#'   `nodes` and `edges` tibbles convertible via `as_igraph()`; other functions
#'   return tibbles.
#' @examples
#' \dontrun{
#' net <- get_contextual_network("CL0000907", target_cell = "CL0000907", baseline_cell = "CL0000236")
#' g <- as_igraph(net)
#' get_protein_drugs("EGFR")
#' }
#' @export
get_contextual_network <- function(
    query_value,
    query_type = c("auto", "cell", "gene"),
    target_cell = "CL0000907",
    baseline_cell = "CL0000236",
    target_context = "overall",
    baseline_context = "overall",
    context_genes = NULL,
    interaction_source = c("STRING", "ONTOLOGY"),
    pathway_category_ids = NULL,
    max_top_genes = 15L,
    score_threshold = NULL,
    baseline = "primary") {
  query_type <- match.arg(query_type)
  interaction_source <- match.arg(interaction_source)
  q_clean <- trimws(as.character(query_value)[1])
  resolved_type <- if (query_type == "auto") {
    if (grepl("^CL:?[0-9]{7}$", q_clean, ignore.case = TRUE)) "cell" else "gene"
  } else {
    query_type
  }

  body <- list(
    queryType = resolved_type,
    queryValue = if (resolved_type == "cell") normalize_cell_id(q_clean)[1] else q_clean,
    baselineCellType = normalize_cell_id(baseline_cell)[1],
    targetCellType = normalize_cell_id(target_cell)[1],
    baselineCellContextType = as.list(as.character(baseline_context)),
    targetCellContextType = as.list(as.character(target_context)),
    interactionSource = interaction_source,
    maxTopGenes = max(1L, min(100L, as.integer(max_top_genes)[1])),
    baselineSelector = as.character(baseline)[1]
  )
  if (!is.null(context_genes) && length(context_genes) > 0L) {
    body$contextGenes <- as.list(toupper(trimws(as.character(context_genes))))
  }
  if (interaction_source == "ONTOLOGY") {
    body$pathwayCategoryIDs <- as.list(as.integer(pathway_category_ids %||% c(0L, 1L, 2L, 10L, 11L)))
  } else if (!is.null(pathway_category_ids)) {
    body$pathwayCategoryIDs <- as.list(as.integer(pathway_category_ids))
  }
  if (!is.null(score_threshold)) {
    body$scoreThreshold <- as.numeric(score_threshold)[1]
  }

  data <- .genular_request("POST", "/api/v1/network/contextual", body = body)
  prov <- .extract_provenance(data, endpoint = "/api/v1/network/contextual")
  res <- list(
    nodes = .as_genular_tbl(.rows_to_tibble(data$nodes %||% list()), data, endpoint = "/api/v1/network/contextual"),
    edges = .as_genular_tbl(.rows_to_tibble(data$edges %||% list()), data, endpoint = "/api/v1/network/contextual"),
    provenance = prov
  )
  attr(res, "genular_provenance") <- prov
  class(res) <- c("genular_network", "list")
  res
}

#' @rdname get_contextual_network
#' @param network A `genular_network` object returned by `get_contextual_network()`.
#' @export
as_igraph <- function(network) {
  if (!inherits(network, "genular_network")) {
    rlang::abort("`network` must be a `genular_network` returned by `get_contextual_network()`.")
  }
  if (!requireNamespace("igraph", quietly = TRUE)) {
    rlang::abort("Install `igraph` (`install.packages('igraph')`) to convert networks to igraph objects.")
  }
  nodes <- network$nodes
  edges <- network$edges
  if (nrow(nodes) == 0L) {
    return(igraph::make_empty_graph(directed = FALSE))
  }
  if (nrow(edges) == 0L) {
    g <- igraph::graph_from_data_frame(
      d = data.frame(source = character(), target = character()),
      directed = FALSE,
      vertices = as.data.frame(nodes)
    )
  } else {
    g <- igraph::graph_from_data_frame(
      d = as.data.frame(edges),
      directed = FALSE,
      vertices = as.data.frame(nodes)
    )
  }
  g$genular_provenance <- network$provenance
  g
}

.extract_list_rows <- function(data, keys = c("results", "proteins", "genes", "interactions", "partners")) {
  if (is.list(data) && is.null(names(data))) {
    return(data)
  }
  if (is.list(data)) {
    for (k in keys) {
      if (!is.null(data[[k]]) && is.list(data[[k]])) {
        return(data[[k]])
      }
    }
  }
  list()
}

#' @rdname get_contextual_network
#' @param protein_or_gene HGNC gene symbol (`"TP53"`, `"EGFR"`), UniProt
#'   accession (`"P04637"`), or STRING `ENSP` identifier.
#' @param tax_id Integer NCBI Taxonomy ID (default `9606L` for human).
#' @param min_score Integer minimum STRING combined score (`0..999`, default `400L`).
#' @param limit,offset Integer pagination parameters.
#' @export
get_protein_interactions <- function(protein_or_gene, tax_id = 9606L, min_score = 400L, limit = 50L, offset = 0L) {
  enc <- utils::URLencode(trimws(as.character(protein_or_gene)[1]), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/interactions/protein/%s", enc),
    query = list(
      tax_id = as.integer(tax_id)[1],
      min_score = max(0L, min(999L, as.integer(min_score)[1])),
      limit = max(1L, min(1000L, as.integer(limit)[1])),
      offset = max(0L, as.integer(offset)[1])
    )
  )
  .rows_to_tibble(.extract_list_rows(data, c("interactions", "partners", "results")))
}

#' @rdname get_contextual_network
#' @export
get_protein_drugs <- function(protein_or_gene, tax_id = 9606L) {
  enc <- utils::URLencode(trimws(as.character(protein_or_gene)[1]), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/proteins/%s/drug-interactions", enc),
    query = list(tax_id = as.integer(tax_id)[1])
  )
  proteins <- if (is.list(data) && is.null(names(data))) data else (data$proteins %||% data$results %||% list(data))
  rows <- list()
  for (p in proteins) {
    if (!is.list(p)) next
    base <- list(
      gene_symbol = p$geneSymbol %||% NA_character_,
      gene_id = p$geneID %||% NA_integer_,
      protein_accession = p$proteinAccession %||% NA_character_
    )
    for (d in (p$drugInteractions %||% list())) {
      if (is.list(d)) {
        rows[[length(rows) + 1L]] <- c(base, d)
      }
    }
  }
  .rows_to_tibble(rows)
}

#' @rdname get_contextual_network
#' @param molecule_chembl_id ChEMBL compound identifier (e.g. `"CHEMBL553"`).
#' @export
get_drug_targets <- function(molecule_chembl_id, tax_id = 9606L) {
  enc <- utils::URLencode(toupper(trimws(as.character(molecule_chembl_id)[1])), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/drugs/%s/targets", enc),
    query = list(tax_id = as.integer(tax_id)[1])
  )
  raw <- .extract_list_rows(data, c("targets", "results"))
  flat <- lapply(raw, function(r) {
    if (!is.list(r)) return(list())
    det <- if (is.list(r$interactionDetails)) r$interactionDetails else list()
    r$interactionDetails <- NULL
    c(r, det)
  })
  .rows_to_tibble(flat)
}

#' @rdname get_contextual_network
#' @export
get_protein_pfam <- function(protein_or_gene, tax_id = 9606L) {
  enc <- utils::URLencode(trimws(as.character(protein_or_gene)[1]), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/proteins/%s/pfam", enc),
    query = list(tax_id = as.integer(tax_id)[1])
  )
  .rows_to_tibble(.extract_list_rows(data, c("pfamFamilies", "families", "domains", "results")))
}

#' @rdname get_contextual_network
#' @param pfam_accession Pfam domain accession (e.g. `"PF07714"`).
#' @export
get_pfam_proteins <- function(pfam_accession, tax_id = 9606L, limit = 50L, offset = 0L) {
  enc <- utils::URLencode(toupper(trimws(as.character(pfam_accession)[1])), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/pfam/%s/proteins", enc),
    query = list(tax_id = as.integer(tax_id)[1], limit = as.integer(limit)[1], offset = as.integer(offset)[1])
  )
  .rows_to_tibble(.extract_list_rows(data, c("proteins", "results")))
}

#' @rdname get_contextual_network
#' @param families Character vector of Pfam accessions.
#' @param match_type Character `"all"` or `"any"`.
#' @export
find_pfam_cooccurrence <- function(families, match_type = "all", tax_id = 9606L, limit = 50L, offset = 0L) {
  data <- .genular_request(
    "POST",
    "/api/v1/pfam/cooccurrence",
    body = list(
      families = as.list(toupper(trimws(as.character(families)))),
      match_type = as.character(match_type)[1],
      tax_id = as.integer(tax_id)[1],
      limit = as.integer(limit)[1],
      offset = as.integer(offset)[1]
    )
  )
  .rows_to_tibble(.extract_list_rows(data, c("genes", "results")))
}

#' @rdname get_contextual_network
#' @export
get_protein_motifs <- function(protein_or_gene, tax_id = 9606L) {
  enc <- utils::URLencode(trimws(as.character(protein_or_gene)[1]), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/proteins/%s/motifs", enc),
    query = list(tax_id = as.integer(tax_id)[1])
  )
  .rows_to_tibble(.extract_list_rows(data, c("motifs", "results")))
}

#' @rdname get_contextual_network
#' @param prosite_accession PROSITE motif accession (e.g. `"PS00348"`).
#' @export
get_motif_proteins <- function(prosite_accession, tax_id = 9606L, limit = 50L, offset = 0L) {
  enc <- utils::URLencode(toupper(trimws(as.character(prosite_accession)[1])), reserved = TRUE)
  data <- .genular_request(
    "GET",
    sprintf("/api/v1/motifs/%s/proteins", enc),
    query = list(tax_id = as.integer(tax_id)[1], limit = as.integer(limit)[1], offset = as.integer(offset)[1])
  )
  .rows_to_tibble(.extract_list_rows(data, c("proteins", "results")))
}

#' @rdname get_contextual_network
#' @param motifs Character vector of PROSITE motif accessions.
#' @export
find_motif_cooccurrence <- function(motifs, match_type = "all", tax_id = 9606L, limit = 50L, offset = 0L) {
  data <- .genular_request(
    "POST",
    "/api/v1/motifs/cooccurrence",
    body = list(
      motifs = as.list(toupper(trimws(as.character(motifs)))),
      match_type = as.character(match_type)[1],
      tax_id = as.integer(tax_id)[1],
      limit = as.integer(limit)[1],
      offset = as.integer(offset)[1]
    )
  )
  .rows_to_tibble(.extract_list_rows(data, c("genes", "results")))
}
