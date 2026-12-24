.is_ensg_id <- function(x) {
  grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", trimws(as.character(x)), ignore.case = TRUE)
}

.is_digits_only <- function(x) {
  grepl("^[0-9]+$", trimws(as.character(x)))
}

#' Resolve a Gene Symbol, NCBI Entrez ID, or Ensembl Gene ID
#'
#' Resolves an HGNC gene symbol (`"TP53"`), numeric NCBI Entrez Gene ID (`7157`),
#' or Ensembl Gene ID (`"ENSG00000141510"`) to a canonical list containing
#' `ncbi_gene_id`, `symbol`, `name`, and `ensembl_id`.
#'
#' @param identifier Character or numeric scalar gene identifier.
#' @return A named list with `ncbi_gene_id`, `symbol`, `name`, and `ensembl_id`.
#' @examples
#' \dontrun{
#' resolve_gene("CD8A")
#' }
#' @export
resolve_gene <- function(identifier) {
  raw <- trimws(as.character(identifier)[1])
  if (!nzchar(raw)) {
    rlang::abort("Gene identifier cannot be empty.", class = c("genular_validation_error", "genular_error"))
  }
  key <- toupper(raw)
  cached <- .genular_env$gene_id_cache[[key]]
  if (!is.null(cached)) {
    return(cached)
  }

  if (.is_digits_only(raw)) {
    q_field <- "identity.ncbiGeneId"
    q_val <- raw
  } else if (.is_ensg_id(raw)) {
    q_field <- "identifiers.ensembl.genes"
    q_val <- sub("\\.[0-9]+$", "", toupper(raw))
  } else {
    q_field <- "symbol"
    q_val <- toupper(raw)
  }

  resp <- search_genes(
    query_values = q_val,
    query_fields = q_field,
    fields_filter = c("identity.ncbiGeneId", "identity.symbol", "identity.name", "identifiers.ensembl.genes"),
    exclude_fields = c("expression", "variants", "publications", "proteins"),
    limit = 5L,
    as_tibble = FALSE
  )
  results <- resp$results %||% list()
  if (length(results) == 0L && q_field == "symbol") {
    resp <- search_genes(
      query_values = toupper(raw),
      query_fields = "nomenclature.hgnc.aliases",
      fields_filter = c("identity.ncbiGeneId", "identity.symbol", "identity.name", "identifiers.ensembl.genes"),
      exclude_fields = c("expression", "variants", "publications", "proteins"),
      limit = 5L,
      as_tibble = FALSE
    )
    results <- resp$results %||% list()
  }
  if (length(results) == 0L) {
    rlang::abort(
      sprintf("Gene '%s' could not be resolved in Genular.", identifier),
      class = c("genular_not_found_error", "genular_error")
    )
  }

  doc <- results[[1]]
  ident <- doc$identity %||% list()
  ens_list <- unlist(((doc$identifiers %||% list())$ensembl %||% list())$genes %||% list())
  resolved <- list(
    ncbi_gene_id = as.integer(ident$ncbiGeneId %||% doc$geneID %||% 0L),
    symbol = as.character(ident$symbol %||% doc$symbol %||% ""),
    name = as.character(ident$name %||% ""),
    ensembl_id = if (length(ens_list) > 0L) as.character(ens_list[1]) else NA_character_
  )
  .genular_env$gene_id_cache[[key]] <- resolved
  if (nzchar(resolved$symbol)) .genular_env$gene_id_cache[[toupper(resolved$symbol)]] <- resolved
  if (resolved$ncbi_gene_id > 0L) .genular_env$gene_id_cache[[as.character(resolved$ncbi_gene_id)]] <- resolved
  if (!is.na(resolved$ensembl_id)) .genular_env$gene_id_cache[[toupper(resolved$ensembl_id)]] <- resolved
  resolved
}

#' Search Human Genes, CSI Cell Associations, Multi-Omic Profiles & Parquet Archives
#'
#' `search_genes()` searches across 193,785 human gene records with field
#' projection and CSI hydration. `fetch_genes_batch()` retrieves large gene
#' vectors with automatic chunking. `get_gene_associations()` returns tidy
#' cell-type CSI association profiles for a gene. `get_gene_contexts()`
#' lists profiled tissue/disease contexts. `get_gene_multiomic()` retrieves the
#' ClinGen/HPO/ClinVar/HPA/MANE Select clinical profile. `lookup_archival_csi()`
#' queries the 2.5 TiB CSI Parquet archive (`1.26B` rows), and
#' `download_gene_bundle()` saves the publication reproducibility ZIP archive.
#'
#' @param query_values Character or numeric vector of query values (e.g.
#'   `c("CD8A", "MS4A1")` or `c(925, 931)`).
#' @param query_fields Character vector of fields to query (default `"symbol"`).
#' @param fields_filter Optional character vector of fields to project.
#' @param exclude_fields Optional character vector of fields to omit.
#' @param context Character vector of CSI contexts (default `"overall"`).
#' @param baseline Character CSI baseline mode (`"primary"`, `"sibling"`,
#'   `"lineage"`, or `"broad"`).
#' @param csi_limit Integer maximum CSI rows hydrated per gene (default `50L`).
#' @param q_max Optional numeric FDR `q`-value threshold.
#' @param search_type Character boolean combiner (`"or"` or `"and"`).
#' @param match_type Character match mode (`"exact"` or `"regex"`).
#' @param organism_tax_ids Integer vector of NCBI Taxonomy IDs (default `9606L`).
#' @param ontology_categories Optional character vector of GO/Reactome IDs.
#' @param order_by Character sort field (default `"identity.ncbiGeneId"`).
#' @param sort_direction Character `"asc"` or `"desc"`.
#' @param page Integer page number (1-indexed).
#' @param limit Integer page size.
#' @param no_cache Logical; bypass server and local cache when `TRUE`.
#' @param as_tibble Logical; return a tidy `genular_tbl` tibble (`TRUE`, default)
#'   or raw API list (`FALSE`).
#' @return A `genular_tbl` [tibble::tibble()] with CSI provenance metadata,
#'   a structured list, or a downloaded file path.
#' @examples
#' \dontrun{
#' get_gene_associations("CD8A", limit = 15)
#' get_gene_multiomic("TP53")
#' lookup_archival_csi("CD8A", cell_id = "CL0000907", limit = 10)
#' }
#' @export
search_genes <- function(
    query_values = NULL,
    query_fields = "symbol",
    fields_filter = NULL,
    exclude_fields = NULL,
    context = "overall",
    baseline = "primary",
    csi_limit = 50L,
    q_max = NULL,
    search_type = "or",
    match_type = "exact",
    organism_tax_ids = 9606L,
    ontology_categories = NULL,
    order_by = "identity.ncbiGeneId",
    sort_direction = "asc",
    page = 1L,
    limit = 25L,
    no_cache = FALSE,
    as_tibble = TRUE) {
  body <- list(
    searchType = as.character(search_type)[1],
    matchType = as.character(match_type)[1],
    organismType = as.list(as.integer(organism_tax_ids)),
    contextType = as.list(as.character(context)),
    baselineSelector = as.character(baseline)[1],
    orderBy = as.character(order_by)[1],
    sortDirection = as.character(sort_direction)[1],
    page = max(1L, as.integer(page)[1]),
    limit = max(1L, as.integer(limit)[1])
  )
  if (!is.null(query_values) && length(query_values) > 0L) {
    q_vals <- as.character(query_values)
    q_fields <- if (is.null(query_fields)) {
      if (all(.is_digits_only(q_vals))) "identity.ncbiGeneId" else "symbol"
    } else {
      as.character(query_fields)
    }
    body$queryFields <- as.list(q_fields)
    body$queryValues <- as.list(q_vals)
  }
  if (!is.null(fields_filter)) body$fieldsFilter <- as.list(as.character(fields_filter))
  if (!is.null(exclude_fields)) body$excludeFields <- as.list(as.character(exclude_fields))
  if (!is.null(ontology_categories)) body$ontologyCategories <- as.list(as.character(ontology_categories))
  if (!is.null(csi_limit)) body$csiLimit <- max(1L, min(2000L, as.integer(csi_limit)[1]))
  if (!is.null(q_max)) body$pVal <- as.numeric(q_max)[1]

  q_params <- if (isTRUE(no_cache)) list(noCache = 1L) else NULL
  data <- .genular_request("POST", "/api/v1/gene/search", query = q_params, body = body, use_cache = !isTRUE(no_cache))
  if (!isTRUE(as_tibble)) {
    return(data)
  }

  results <- data$results %||% list()
  rows <- lapply(results, function(doc) {
    ident <- doc$identity %||% list()
    gtype <- if (is.list(ident$type)) ident$type$label else ident$type
    ens <- unlist(((doc$identifiers %||% list())$ensembl %||% list())$genes %||% list())
    hgnc <- ((doc$nomenclature %||% list())$hgnc %||% list())
    scores <- (((doc$expression %||% list())$csi2 %||% list())$scores) %||% doc$csi2Scores %||% list()
    top <- if (length(scores) > 0L) scores[[1]] else list()
    list(
      ncbi_gene_id = as.integer(ident$ncbiGeneId %||% doc$geneID %||% NA_integer_),
      symbol = as.character(ident$symbol %||% doc$symbol %||% NA_character_),
      name = as.character(ident$name %||% NA_character_),
      gene_type = as.character(gtype %||% NA_character_),
      hgnc_id = as.character(hgnc$id %||% NA_character_),
      ensembl_id = if (length(ens) > 0L) as.character(ens[1]) else NA_character_,
      top_cell_id = as.character(top$cell_id %||% NA_character_),
      top_cell_name = as.character(top$cell_name %||% top$cell_term %||% NA_character_),
      top_csi_score = as.numeric(top$score %||% NA_real_),
      top_calibrated_probability = as.numeric(top$calibratedProbability %||% NA_real_),
      top_confidence_class = as.character(top$confidenceClass %||% NA_character_),
      top_evidence_tier = as.character(top$evidenceTier %||% NA_character_),
      csi_row_count = as.integer(length(scores))
    )
  })
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/gene/search")
}

#' @rdname search_genes
#' @param identifiers Character or numeric vector of gene symbols or NCBI Gene IDs.
#' @param chunk_size Integer batch size per HTTP request (default `100L`).
#' @param include_csi Logical; hydrate top CSI summary scores per gene.
#' @export
fetch_genes_batch <- function(
    identifiers,
    chunk_size = 100L,
    include_csi = FALSE,
    context = "overall",
    baseline = "primary") {
  clean <- unique(trimws(as.character(identifiers)))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    return(tibble::tibble())
  }
  q_field <- if (all(.is_digits_only(clean))) "identity.ncbiGeneId" else "symbol"
  excl <- if (isTRUE(include_csi)) c("variants", "publications", "proteins") else c("expression", "variants", "publications", "proteins")
  step <- max(1L, min(250L, as.integer(chunk_size)[1]))
  starts <- seq.int(1L, length(clean), by = step)

  frames <- vector("list", length(starts))
  last_prov <- list()
  for (i in seq_along(starts)) {
    s <- starts[i]
    batch <- clean[s:min(length(clean), s + step - 1L)]
    tbl <- search_genes(
      query_values = batch,
      query_fields = q_field,
      exclude_fields = excl,
      context = context,
      baseline = baseline,
      search_type = "or",
      limit = length(batch),
      as_tibble = TRUE
    )
    last_prov <- genular_provenance(tbl)
    frames[[i]] <- tbl
  }
  out <- dplyr::bind_rows(frames)
  attr(out, "genular_provenance") <- last_prov
  class(out) <- unique(c("genular_tbl", class(out)))
  out
}

#' @rdname search_genes
#' @param gene_id Character or integer gene identifier (HGNC symbol, Entrez ID,
#'   or Ensembl ID).
#' @export
get_gene_associations <- function(
    gene_id,
    context = "overall",
    baseline = "primary",
    limit = 250L,
    q_max = NULL,
    no_cache = FALSE) {
  raw <- trimws(as.character(gene_id)[1])
  if (.is_digits_only(raw)) {
    qf <- "identity.ncbiGeneId"
    qv <- raw
  } else if (.is_ensg_id(raw)) {
    qf <- "identifiers.ensembl.genes"
    qv <- sub("\\.[0-9]+$", "", toupper(raw))
  } else {
    qf <- "symbol"
    qv <- toupper(raw)
  }

  resp <- search_genes(
    query_values = qv,
    query_fields = qf,
    fields_filter = c("identity.ncbiGeneId", "identity.symbol", "identity.name", "identifiers.ensembl.genes", "expression.csi2"),
    context = context,
    baseline = baseline,
    csi_limit = limit,
    q_max = q_max,
    limit = 1L,
    no_cache = no_cache,
    as_tibble = FALSE
  )
  results <- resp$results %||% list()
  if (length(results) == 0L) {
    rlang::abort(
      sprintf("Gene '%s' not found.", gene_id),
      class = c("genular_not_found_error", "genular_error")
    )
  }
  doc <- results[[1]]
  scores <- (((doc$expression %||% list())$csi2 %||% list())$scores) %||% doc$csi2Scores %||% list()
  tbl <- .rows_to_tibble(scores)
  preferred <- c(
    "symbol", "ncbi_gene_id", "gene_id", "cell_id", "cell_name", "context",
    "context_label", "score", "calibratedProbability", "confidenceClass",
    "evidenceTier", "bestContextTier", "q", "qCellGivenGene", "log2FoldChange",
    "cliffDelta", "prevalenceTarget", "prevalenceBaseline", "artifactClass",
    "nTargetSourceClusters", "supportingContextCount", "assessableContextCount",
    "representativeContext", "representativeContextLabel", "baselineMode"
  )
  if (nrow(tbl) > 0L) {
    keep <- c(intersect(preferred, names(tbl)), setdiff(names(tbl), preferred))
    tbl <- tbl[, keep, drop = FALSE]
  }
  .as_genular_tbl(tbl, resp, endpoint = "/api/v1/gene/search")
}

#' @rdname search_genes
#' @param gene_ids Vector of gene symbols or numeric NCBI Entrez Gene IDs.
#' @export
get_gene_contexts <- function(gene_ids, baseline = "primary", as_tibble = TRUE) {
  int_ids <- vapply(gene_ids, function(g) {
    s <- trimws(as.character(g)[1])
    if (.is_digits_only(s)) as.integer(s) else resolve_gene(s)$ncbi_gene_id
  }, integer(1))
  int_ids <- unique(int_ids[int_ids > 0L])
  if (length(int_ids) == 0L) {
    rlang::abort("At least one valid gene identifier is required.", class = c("genular_validation_error", "genular_error"))
  }
  data <- .genular_request(
    "POST",
    "/api/v1/gene/contexts",
    body = list(geneIDs = as.list(int_ids), baselineSelector = as.character(baseline)[1])
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/gene/contexts")
}

#' @rdname search_genes
#' @export
get_gene_multiomic <- function(gene_id, no_cache = FALSE) {
  s <- trimws(as.character(gene_id)[1])
  entrez <- if (.is_digits_only(s)) as.integer(s) else resolve_gene(s)$ncbi_gene_id
  q <- if (isTRUE(no_cache)) list(noCache = 1L) else NULL
  .genular_request("GET", sprintf("/api/v1/gene/%d/multiomic", entrez), query = q, use_cache = !isTRUE(no_cache))
}

#' @rdname search_genes
#' @param cell_id Optional Cell Ontology ID filter for Parquet archival lookup.
#' @export
lookup_archival_csi <- function(gene_id, cell_id = NULL, context = NULL, limit = 25L, as_tibble = TRUE) {
  raw <- trimws(as.character(gene_id)[1])
  ensg <- if (.is_ensg_id(raw)) sub("\\.[0-9]+$", "", toupper(raw)) else resolve_gene(raw)$ensembl_id
  if (is.na(ensg) || !.is_ensg_id(ensg)) {
    rlang::abort(
      sprintf("Gene '%s' does not map to an Ensembl Gene ID required for Parquet archival lookup.", gene_id),
      class = c("genular_validation_error", "genular_error")
    )
  }
  body <- list(gene_id = ensg, limit = max(1L, min(50L, as.integer(limit)[1])))
  if (!is.null(cell_id) && nzchar(cell_id)) body$cell_id <- normalize_cell_id(cell_id)
  if (!is.null(context) && nzchar(context)) body$context <- trimws(as.character(context)[1])

  data <- .genular_request("POST", "/api/v1/csi2/archival-lookup", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$rows %||% list()), data, endpoint = "/api/v1/csi2/archival-lookup")
}

#' @rdname search_genes
#' @param dest Character destination directory or `.zip` file path.
#' @param extract Logical; extract the reproducibility ZIP archive and return
#'   the extracted folder path when `TRUE`.
#' @export
download_gene_bundle <- function(gene_id, dest = tempdir(), extract = FALSE) {
  s <- trimws(as.character(gene_id)[1])
  if (.is_digits_only(s)) {
    entrez <- as.integer(s)
    sym <- paste0("gene_", entrez)
  } else {
    res <- resolve_gene(s)
    entrez <- res$ncbi_gene_id
    sym <- if (nzchar(res$symbol)) res$symbol else paste0("gene_", entrez)
  }
  resp <- .genular_request_raw("GET", sprintf("/api/v1/gene/%d/bundle", entrez))
  dest <- path.expand(as.character(dest)[1])
  if (dir.exists(dest) || !grepl("\\.zip$", dest, ignore.case = TRUE)) {
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    out_zip <- file.path(dest, sprintf("genular_%s_%d_reproducibility_bundle.zip", sym, entrez))
  } else {
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    out_zip <- dest
  }
  writeBin(httr2::resp_body_raw(resp), out_zip)
  if (isTRUE(extract)) {
    ex_dir <- sub("\\.zip$", "", out_zip, ignore.case = TRUE)
    dir.create(ex_dir, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(out_zip, exdir = ex_dir)
    return(ex_dir)
  }
  out_zip
}
