#' Normalize or Resolve Cell Ontology Identifiers
#'
#' `normalize_cell_id()` converts `"CL:0000907"` or `"cl0000907"` into
#' canonical uppercase `"CL0000907"`. `resolve_cell_id()` accepts either a CL
#' accession or a human-readable cell name (`"B cell"`) and resolves its
#' canonical CL ID.
#'
#' @param cell_id Character vector or scalar Cell Ontology ID / cell name.
#' @return Normalized uppercase Cell Ontology ID character vector/scalar.
#' @examples
#' normalize_cell_id("CL:0000907")
#' @export
normalize_cell_id <- function(cell_id) {
  clean <- toupper(gsub(":", "", trimws(as.character(cell_id))))
  clean
}

#' @rdname normalize_cell_id
#' @export
resolve_cell_id <- function(cell_id) {
  clean <- trimws(as.character(cell_id)[1])
  if (grepl("^CL:?[0-9]{7}$", clean, ignore.case = TRUE)) {
    return(normalize_cell_id(clean))
  }
  tbl <- search_cells(query = clean, limit = 5L)
  if (nrow(tbl) == 0L || !"cell_id" %in% names(tbl)) {
    rlang::abort(
      sprintf("Could not resolve cell type '%s' in Genular Cell Ontology.", cell_id),
      class = c("genular_not_found_error", "genular_error")
    )
  }
  normalize_cell_id(tbl$cell_id[1])
}

#' Search Cell Ontology Types, Evidence-Tiered Markers, GMT Gene Sets & Plasticity
#'
#' Functions for browsing 994 CSI-scored Cell Ontology types
#' (`search_cells()`), listing available tissue/disease contexts
#' (`get_cell_contexts()`), retrieving evidence-tiered positive/depleted markers
#' (`get_cell_markers()`, `get_cell_associations()`, `get_cell_marker_symbols()`),
#' identifying anchor identity genes (`get_cell_anchors()`), searching genes by
#' multi-cell score criteria (`search_genes_by_cells()`), exporting calibrated
#' signatures (`export_cell_signature()`, `as_gmt()`), and computing
#' cross-context transcriptional plasticity (`analyze_cell_plasticity()`).
#'
#' @param query Optional character search string or vector for `search_cells()`.
#' @param cell_ids Character vector of Cell Ontology IDs or cell names.
#' @param cell_id Single Cell Ontology ID or cell name.
#' @param context Character vector or scalar CSI context (`"overall"` or
#'   `"UBERON...|MONDO..."`).
#' @param baseline Character CSI baseline mode (`"primary"`, `"sibling"`,
#'   `"lineage"`, `"broad"`).
#' @param require_prob_eligible Logical; restrict to contexts with calibrated
#'   probability eligibility.
#' @param min_prob_contexts Integer minimum probability-eligible context count.
#' @param page Integer page index.
#' @param limit Integer maximum rows to return.
#' @param flatten_lineage Logical; flatten recursive ontology children into a
#'   tidy table (default `TRUE`).
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default) or
#'   raw list (`FALSE`).
#' @return A `genular_tbl` [tibble::tibble()], named list of gene sets (`as_gmt`),
#'   or structured plasticity list.
#' @examples
#' \dontrun{
#' search_cells("CD8", limit = 5)
#' get_cell_markers("CL0000907", limit = 20)
#' gmt <- as_gmt(c("CL0000907", "CL0000236"), top_n = 30)
#' }
#' @export
search_cells <- function(
    query = NULL,
    context = "overall",
    baseline = "primary",
    require_prob_eligible = FALSE,
    min_prob_contexts = 0L,
    page = 1L,
    limit = 25L,
    flatten_lineage = TRUE,
    as_tibble = TRUE) {
  qv <- if (is.null(query)) list() else as.list(trimws(as.character(query)[nzchar(trimws(as.character(query)))]))
  body <- list(
    queryValues = qv,
    contextType = as.list(as.character(context)),
    baselineSelector = as.character(baseline)[1],
    requireProbEligible = isTRUE(require_prob_eligible),
    minProbContexts = max(0L, as.integer(min_prob_contexts)[1]),
    page = max(1L, as.integer(page)[1]),
    limit = max(1L, min(1000L, as.integer(limit)[1]))
  )
  data <- .genular_request("POST", "/api/v1/cells/suggest", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }

  collected <- list()
  collect_rec <- function(items, depth = 0L) {
    for (it in items) {
      if (!is.list(it)) next
      ctxs <- it$contexts %||% list()
      collected[[length(collected) + 1L]] <<- list(
        cell_id = normalize_cell_id(it$cell_id %||% ""),
        cell_name = as.character(it$cell_name %||% it$name %||% NA_character_),
        lineage = as.character(it$lineage %||% NA_character_),
        search_score = as.numeric(it$search_score %||% NA_real_),
        context_count = as.integer(length(ctxs)),
        depth = as.integer(depth)
      )
      kids <- it$childs %||% it$children %||% list()
      if (isTRUE(flatten_lineage) && length(kids) > 0L) {
        collect_rec(kids, depth + 1L)
      }
    }
  }
  collect_rec(data$results %||% list(), 0L)
  tbl <- .rows_to_tibble(collected)
  if (nrow(tbl) > 0L && "cell_id" %in% names(tbl)) {
    tbl <- tbl[!duplicated(tbl$cell_id), , drop = FALSE]
  }
  .as_genular_tbl(tbl, data, endpoint = "/api/v1/cells/suggest")
}

#' @rdname search_cells
#' @export
get_cell_contexts <- function(cell_ids, baseline = "primary", require_prob_eligible = FALSE, as_tibble = TRUE) {
  norm_ids <- vapply(cell_ids, resolve_cell_id, character(1), USE.NAMES = FALSE)
  data <- .genular_request(
    "POST",
    "/api/v1/cells/contexts",
    body = list(
      cellIDs = as.list(norm_ids),
      baselineSelector = as.character(baseline)[1],
      requireProbEligible = isTRUE(require_prob_eligible)
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  rows <- list()
  for (entry in (data$results %||% list())) {
    cid <- entry$cell_id %||% NA_character_
    cname <- entry$cell_name %||% NA_character_
    for (ctx in (entry$contexts %||% list())) {
      rows[[length(rows) + 1L]] <- list(
        cell_id = cid,
        cell_name = cname,
        context = ctx$context %||% NA_character_,
        label = ctx$label %||% NA_character_,
        max_score = as.numeric(ctx$maxScore %||% NA_real_)
      )
    }
  }
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/cells/contexts")
}

#' @rdname search_cells
#' @param q_max Optional numeric FDR `q`-value cutoff.
#' @param exclude_housekeeping Logical; exclude ribosomal/mitochondrial
#'   housekeeping genes (default `TRUE`).
#' @param direction Character; `"top"`, `"bottom"`, or `"both"`.
#' @export
get_cell_markers <- function(
    cell_ids,
    context = "overall",
    baseline = "primary",
    limit = 50L,
    q_max = NULL,
    exclude_housekeeping = TRUE,
    direction = c("top", "bottom", "both"),
    as_tibble = TRUE) {
  direction <- match.arg(direction)
  norm_ids <- vapply(cell_ids, resolve_cell_id, character(1), USE.NAMES = FALSE)
  body <- list(
    cellIDs = as.list(norm_ids),
    contextType = as.list(as.character(context)),
    baselineSelector = as.character(baseline)[1],
    limit = max(1L, min(250L, as.integer(limit)[1])),
    excludeHousekeeping = isTRUE(exclude_housekeeping)
  )
  if (!is.null(q_max)) body$qMax <- as.numeric(q_max)[1]
  data <- .genular_request("POST", "/api/v1/cells/getTopBottomGenes", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }

  clean_row <- function(r, dir_lbl) {
    r$csi2_details <- NULL
    if (is.null(r$ensembl_id) && is.list(r$crossReference)) {
      r$ensembl_id <- r$crossReference$enseGeneID
    }
    r$crossReference <- NULL
    r$direction <- dir_lbl
    r
  }
  top_rows <- lapply(data$topGenes %||% list(), clean_row, dir_lbl = "positive")
  bot_rows <- lapply(data$bottomGenes %||% list(), clean_row, dir_lbl = "depleted")
  selected <- switch(direction,
    top = top_rows,
    bottom = bot_rows,
    both = c(top_rows, bot_rows)
  )
  .as_genular_tbl(.rows_to_tibble(selected), data, endpoint = "/api/v1/cells/getTopBottomGenes")
}

#' @rdname search_cells
#' @export
get_cell_associations <- function(
    cell_id,
    context = "overall",
    baseline = "primary",
    limit = 100L,
    q_max = NULL) {
  export_cell_signature(
    cell_id = cell_id,
    context = context,
    baseline = baseline,
    limit = limit,
    q_max = q_max,
    format = "tibble"
  )
}

#' @rdname search_cells
#' @export
get_cell_marker_symbols <- function(
    cell_ids,
    context = "overall",
    baseline = "primary",
    limit = 50L,
    exclude_housekeeping = TRUE) {
  norm_ids <- vapply(cell_ids, resolve_cell_id, character(1), USE.NAMES = FALSE)
  data <- .genular_request(
    "POST",
    "/api/v1/cells/getTopBottomGenesSymbol",
    body = list(
      cellIDs = as.list(norm_ids),
      contextType = as.list(as.character(context)),
      baselineSelector = as.character(baseline)[1],
      limit = max(1L, min(250L, as.integer(limit)[1])),
      excludeHousekeeping = isTRUE(exclude_housekeeping)
    )
  )
  list(
    top = as.character(unlist(data$topGenes %||% list())),
    bottom = as.character(unlist(data$bottomGenes %||% list()))
  )
}

#' @rdname search_cells
#' @export
get_cell_anchors <- function(cell_ids, context = "overall", baseline = "primary", limit = 15L, as_tibble = TRUE) {
  norm_ids <- vapply(cell_ids, resolve_cell_id, character(1), USE.NAMES = FALSE)
  data <- .genular_request(
    "POST",
    "/api/v1/cells/anchorGenes",
    body = list(
      cellIDs = as.list(norm_ids),
      contextType = as.list(as.character(context)),
      baselineSelector = as.character(baseline)[1],
      limit = max(1L, min(100L, as.integer(limit)[1]))
    )
  )
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/cells/anchorGenes")
}

#' @rdname search_cells
#' @param cell_criteria Named list of cell thresholds (e.g.
#'   `list(CL0000236 = ">= 75")`) or character vector of Cell Ontology IDs.
#' @param search_type Character `"and"` or `"or"`.
#' @param order_by Character sort field (default `"maxScore"`).
#' @param sort_direction Character `"desc"` or `"asc"`.
#' @export
search_genes_by_cells <- function(
    cell_criteria,
    context = "overall",
    baseline = "primary",
    search_type = "and",
    order_by = "maxScore",
    sort_direction = "desc",
    page = 1L,
    limit = 25L,
    as_tibble = TRUE) {
  if (is.list(cell_criteria) && !is.null(names(cell_criteria))) {
    names(cell_criteria) <- normalize_cell_id(names(cell_criteria))
    qv <- cell_criteria
  } else {
    qv <- as.list(normalize_cell_id(unlist(cell_criteria)))
  }
  body <- list(
    queryValues = qv,
    fieldsFilter = as.list(c("identity.ncbiGeneId", "identity.symbol", "identity.name", "expression.csi2")),
    excludeFields = as.list(c("variants", "publications", "proteins")),
    contextType = as.list(as.character(context)),
    baselineSelector = as.character(baseline)[1],
    searchType = as.character(search_type)[1],
    orderBy = as.character(order_by)[1],
    sortDirection = as.character(sort_direction)[1],
    page = max(1L, as.integer(page)[1]),
    limit = max(1L, as.integer(limit)[1])
  )
  data <- .genular_request("POST", "/api/v1/cells/search", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  rows <- lapply(data$results %||% list(), function(doc) {
    ident <- doc$identity %||% list()
    scores <- (((doc$expression %||% list())$csi2 %||% list())$scores) %||% doc$csi2Scores %||% list()
    top <- if (length(scores) > 0L) scores[[1]] else list()
    list(
      ncbi_gene_id = as.integer(ident$ncbiGeneId %||% doc$geneID %||% NA_integer_),
      symbol = as.character(ident$symbol %||% doc$symbol %||% NA_character_),
      name = as.character(ident$name %||% NA_character_),
      max_score = as.numeric(doc$maxScore %||% top$score %||% NA_real_),
      top_cell_id = as.character(top$cell_id %||% NA_character_),
      calibrated_probability = as.numeric(top$calibratedProbability %||% NA_real_),
      confidence_class = as.character(top$confidenceClass %||% NA_character_),
      evidence_tier = as.character(top$evidenceTier %||% NA_character_)
    )
  })
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/cells/search")
}

#' @rdname search_cells
#' @param format Character export format: `"tibble"`, `"json"`, `"csv"`, or `"gmt"`.
#' @param file Optional file path to save `"csv"` or `"gmt"` output.
#' @export
export_cell_signature <- function(
    cell_id,
    context = "overall",
    baseline = "primary",
    limit = 200L,
    q_max = NULL,
    format = c("tibble", "json", "csv", "gmt"),
    file = NULL) {
  format <- match.arg(format)
  cid <- resolve_cell_id(cell_id)
  wire_fmt <- if (format == "tibble") "json" else format
  q <- list(
    format = wire_fmt,
    baseline = as.character(baseline)[1],
    context = as.character(context)[1],
    limit = max(1L, min(5000L, as.integer(limit)[1]))
  )
  if (!is.null(q_max)) q$qMax <- as.numeric(q_max)[1]

  if (wire_fmt %in% c("csv", "gmt")) {
    resp <- .genular_request_raw("GET", sprintf("/api/v1/cell/%s/export", cid), query = q)
    txt <- httr2::resp_body_string(resp)
    if (!is.null(file)) {
      writeLines(txt, con = path.expand(file), useBytes = TRUE)
    }
    return(txt)
  }

  data <- .genular_request("GET", sprintf("/api/v1/cell/%s/export", cid), query = q)
  if (format == "json") {
    return(data)
  }
  tbl <- .as_genular_tbl(.rows_to_tibble(data$signatures %||% list()), data, endpoint = sprintf("/api/v1/cell/%s/export", cid))
  if (!is.null(file)) {
    utils::write.csv(tbl, file = path.expand(file), row.names = FALSE)
  }
  tbl
}

#' @rdname search_cells
#' @param top_n Integer number of top markers per cell set or plasticity heatmap.
#' @export
as_gmt <- function(cell_ids, context = "overall", baseline = "primary", top_n = 50L, file = NULL) {
  gene_sets <- list()
  gmt_lines <- character()
  for (raw_cid in cell_ids) {
    cid <- resolve_cell_id(raw_cid)
    tbl <- export_cell_signature(cid, context = context, baseline = baseline, limit = top_n, format = "tibble")
    if (nrow(tbl) == 0L || !"symbol" %in% names(tbl)) next
    genes <- unique(tbl$symbol[!is.na(tbl$symbol) & nzchar(tbl$symbol)])
    if (length(genes) == 0L) next
    sname <- paste0(cid, "_", gsub("\\|", "_", context))
    prov <- genular_provenance(tbl)
    desc <- sprintf("Genular_%s_%s", prov$version %||% "CSI", prov$release_id %||% "active")
    gene_sets[[sname]] <- genes
    gmt_lines <- c(gmt_lines, paste(c(sname, desc, genes), collapse = "\t"))
  }
  if (!is.null(file)) {
    writeLines(gmt_lines, con = path.expand(file))
  }
  gene_sets
}

#' @rdname search_cells
#' @param contexts Character vector of 2 to 6 distinct CSI tissue/disease contexts.
#' @export
analyze_cell_plasticity <- function(cell_id, contexts, top_n = 25L) {
  if (length(contexts) < 2L || length(contexts) > 6L) {
    rlang::abort("`analyze_cell_plasticity()` requires between 2 and 6 distinct contexts.", class = c("genular_validation_error", "genular_error"))
  }
  cid <- resolve_cell_id(cell_id)
  .genular_request(
    "POST",
    sprintf("/api/v1/cell/%s/plasticity", cid),
    body = list(contexts = as.list(as.character(contexts)), top_n = max(5L, min(60L, as.integer(top_n)[1])))
  )
}

#' @rdname search_cells
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @export
get_cell_hierarchy_map <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/cells/hierarchy-map", use_cache = use_cache)
}
