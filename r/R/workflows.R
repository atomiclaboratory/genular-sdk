#' Multi-Omic Bioinformatics Workflow Tools: Harmonization, Triage, Locus, HPO, Panel & Proteomics
#'
#' High-throughput batch workflows powered by Genular's indexed multi-omic
#' knowledgebase and in-RAM Cell Significance Index (CSI) engine:
#' * `harmonize_gene_ids()`: resolves mixed identifiers (HGNC symbols, obsolete
#'   symbols like `C10orf54` -> `VSIR`, CD/protein aliases like `CD20`, `HER2`,
#'   `PD-1`, versioned Ensembl `ENSG`/`ENST`/`ENSP`, RefSeq `NM_`/`NP_`, primary
#'   and secondary UniProt accessions including FASTA headers and `-2` isoforms,
#'   NCBI Entrez, `HGNC:...`, mouse `MGI:...`, rat `RGD:...`, and Excel
#'   date-corrupted symbols like `1-Mar` -> `MARCHF1`) into a canonical 1-to-1
#'   table with MANE Select transcripts and GRCh38 coordinates.
#' * `triage_genes()`: batch-enriches GWAS, CRISPR, RNA-seq, or proteomics hit
#'   lists with peak CSI cell states, 12-organ target safety, clinical drugs,
#'   ClinGen dosage/validity, ClinVar pathogenic counts, HPO depth, and rodent
#'   orthologs, ranked under `"balanced"`, `"therapeutic_target"`,
#'   `"clinical_genetics"`, or `"biomarker"` modes.
#' * `locus_to_cells()`: maps GRCh38 genomic intervals (`"chr17:39500000-40000000"`)
#'   or cytobands (`"17q12"`) to overlapping human genes and FDR-ranked converging
#'   CSI human cell types.
#' * `phenotype_to_cells()`: maps Human Phenotype Ontology (HPO) IDs
#'   (`c("HP:0002721", "HP:0001875")`) or clinical symptom names to disease genes
#'   and converging causal human cell types.
#' * `translate_marker_panel()`: translates CITE-seq or flow cytometry antibody
#'   panels (`c("CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR")`) to canonical
#'   genes, flags multi-subunit complexes, attaches live Leonore cytometry cohort
#'   counts, and identifies human-specific targets lacking mouse/rat orthologs.
#' * `infer_proteome_cell_origin()` and `annotate_proteomics_table()`: split
#'   DIA-NN / MaxQuant / FragPipe / Olink / SomaScan protein-group tables, attach
#'   membrane/secreted topology and peak CSI cell states, and compute exact
#'   hypergeometric BH FDR cellular-origin enrichment across all human proteins.
#'
#' @param identifiers Character or numeric vector of gene/protein identifiers.
#' @param fix_excel_dates Logical; rescue Excel date-mangled gene symbols such as
#'   `"1-Mar"` -> `"MARCHF1"` and `"2-Sep"` -> `"SEPTIN2"` (`TRUE` default).
#' @param include_mane Logical; include MANE Select RefSeq and Ensembl transcript
#'   IDs (`TRUE` default).
#' @param chunk_size Integer batch size per HTTP request.
#' @param ranking_mode Character triage priority profile: `"balanced"`,
#'   `"therapeutic_target"`, `"clinical_genetics"`, or `"biomarker"`.
#' @param include_convergence Logical; also compute FDR-ranked converging CSI
#'   cell states across the triaged gene set (`FALSE` default).
#' @param region Character GRCh38 genomic interval (e.g.
#'   `"chr17:39500000-40000000"`).
#' @param flanking_kb Numeric symmetric flanking extension in kilobases (default `0`).
#' @param cytoband Optional character cytoband (e.g. `"17q12"`).
#' @param protein_coding_only Logical; restrict locus genes to protein-coding
#'   records (`FALSE` default).
#' @param phenotypes Character vector of HPO IDs (`"HP:0002721"`) or symptom names.
#' @param match_mode Character `"union"` or `"intersection"`.
#' @param min_term_matches Integer minimum HPO terms matched per gene (default `1L`).
#' @param top_cells Integer maximum converging cell types returned (default `30L`).
#' @param markers Character vector of CITE-seq / flow cytometry antibody markers.
#' @param weights Optional named numeric vector of per-protein/gene weights (e.g.
#'   absolute log2 fold changes) for `infer_proteome_cell_origin()`.
#' @param min_csi Numeric minimum CSI threshold for cellular-origin enrichment
#'   (default `30`).
#' @param include_gene_details Logical; return per-protein topology/CSI records
#'   (`TRUE` default).
#' @param df A `data.frame` or `tibble` from DIA-NN, MaxQuant, Olink, or SomaScan.
#' @param id_col Character column name holding UniProt protein groups or gene IDs.
#' @param value_col Optional numeric column name (e.g. `"log2FC"`) used to weight
#'   cell-of-origin accumulation by `abs(value)`.
#' @param split_delim Character protein-group delimiter (default `";"`).
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`) or structured list.
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list containing
#'   tidy tibbles and CSI provenance metadata.
#' @examples
#' \dontrun{
#' harmonize_gene_ids(c("ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "MGI:95410"))
#' triage_genes(c("ERBB2", "MS4A1", "CD8A", "TP53", "BTK"), ranking_mode = "therapeutic_target")
#' locus_to_cells("chr17:39500000-40000000", protein_coding_only = TRUE)
#' phenotype_to_cells(c("HP:0002721", "HP:0001875"))
#' translate_marker_panel(c("CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR"))
#' }
#' @export
harmonize_gene_ids <- function(
    identifiers,
    fix_excel_dates = TRUE,
    include_mane = TRUE,
    chunk_size = 500L,
    as_tibble = TRUE,
    use_cache = TRUE) {
  clean <- trimws(as.character(identifiers))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    rlang::abort("Provide at least one identifier to harmonize.", class = c("genular_validation_error", "genular_error"))
  }

  step <- max(1L, min(1000L, as.integer(chunk_size)[1]))
  starts <- seq.int(1L, length(clean), by = step)
  all_rows <- list()
  last_data <- list()
  totals <- list(
    total_input = 0L, matched = 0L, ambiguous = 0L,
    unmapped = 0L, excel_rescued = 0L, with_csi = 0L
  )

  for (s in starts) {
    batch <- clean[s:min(length(clean), s + step - 1L)]
    data <- .genular_request(
      "POST",
      "/api/v1/genes/harmonize",
      body = list(
        identifiers = as.list(batch),
        fix_excel_dates = isTRUE(fix_excel_dates),
        include_mane = isTRUE(include_mane)
      ),
      use_cache = use_cache
    )
    last_data <- data
    rows <- data$results %||% list()
    if (length(rows) > 0L) {
      all_rows <- c(all_rows, rows)
    }
    summ <- data$summary %||% list()
    for (nm in names(totals)) {
      totals[[nm]] <- totals[[nm]] + as.integer(summ[[nm]] %||% 0L)
    }
  }

  if (!isTRUE(as_tibble)) {
    return(list(status = "success", summary = totals, results = all_rows))
  }
  tbl <- .as_genular_tbl(.rows_to_tibble(all_rows), last_data, endpoint = "/api/v1/genes/harmonize")
  attr(tbl, "harmonize_summary") <- totals
  tbl
}

#' @rdname harmonize_gene_ids
#' @export
triage_genes <- function(
    identifiers,
    ranking_mode = "balanced",
    include_convergence = FALSE,
    chunk_size = 200L,
    as_tibble = TRUE,
    use_cache = TRUE) {
  clean <- trimws(as.character(identifiers))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    rlang::abort("Provide at least one gene identifier to triage.", class = c("genular_validation_error", "genular_error"))
  }
  mode <- as.character(ranking_mode)[1]
  if (!mode %in% c("balanced", "therapeutic_target", "clinical_genetics", "biomarker")) {
    rlang::abort(
      "`ranking_mode` must be 'balanced', 'therapeutic_target', 'clinical_genetics', or 'biomarker'.",
      class = c("genular_validation_error", "genular_error")
    )
  }

  step <- max(1L, min(250L, as.integer(chunk_size)[1]))
  starts <- seq.int(1L, length(clean), by = step)
  multi_batch <- length(starts) > 1L

  all_rows <- list()
  unmapped <- character(0)
  conv_rows <- list()
  last_data <- list()

  for (s in starts) {
    batch <- clean[s:min(length(clean), s + step - 1L)]
    data <- .genular_request(
      "POST",
      "/api/v1/genes/triage",
      body = list(
        identifiers = as.list(batch),
        ranking_mode = mode,
        include_convergence = isTRUE(include_convergence) && !multi_batch
      ),
      use_cache = use_cache
    )
    last_data <- data
    rows <- data$results %||% list()
    if (length(rows) > 0L) {
      all_rows <- c(all_rows, rows)
    }
    unm <- unlist(data$unmapped %||% list())
    if (length(unm) > 0L) {
      unmapped <- c(unmapped, as.character(unm))
    }
    if (!multi_batch && isTRUE(include_convergence)) {
      conv_rows <- data$cell_convergence %||% list()
    }
  }

  # Deduplicate merged batches by ncbi_gene_id and re-rank globally
  seen <- character(0)
  dedup <- list()
  for (r in all_rows) {
    nid_k <- as.character(r$ncbi_gene_id %||% "")
    if (nzchar(nid_k) && nid_k %in% seen) next
    if (nzchar(nid_k)) seen <- c(seen, nid_k)
    dedup[[length(dedup) + 1L]] <- r
  }
  if (length(dedup) > 0L) {
    sc <- vapply(dedup, function(x) as.numeric(x$priority_score %||% 0), numeric(1))
    pk <- vapply(dedup, function(x) as.numeric(x$peak_csi %||% 0), numeric(1))
    ord <- order(-sc, -pk)
    dedup <- dedup[ord]
    for (i in seq_along(dedup)) {
      dedup[[i]]$priority_rank <- as.integer(i)
    }
  }

  if (multi_batch && isTRUE(include_convergence) && length(seen) > 0L) {
    co_data <- .genular_request(
      "POST",
      "/api/v1/proteome/cell-origin",
      body = list(
        identifiers = as.list(utils::head(seen, 500L)),
        top_cells = 25L,
        min_csi = 30,
        include_gene_details = FALSE
      ),
      use_cache = use_cache
    )
    conv_rows <- co_data$cell_origins %||% list()
  }

  genes_tbl <- .as_genular_tbl(.rows_to_tibble(dedup), last_data, endpoint = "/api/v1/genes/triage")
  if (isTRUE(include_convergence)) {
    conv_tbl <- .as_genular_tbl(.rows_to_tibble(conv_rows), last_data, endpoint = "/api/v1/genes/triage")
    return(list(
      genes = genes_tbl,
      cell_convergence = conv_tbl,
      unmapped = unique(unmapped),
      ranking_mode = mode
    ))
  }
  if (!isTRUE(as_tibble)) {
    return(list(status = "success", ranking_mode = mode, results = dedup, unmapped = unique(unmapped)))
  }
  genes_tbl
}

#' @rdname harmonize_gene_ids
#' @export
locus_to_cells <- function(
    region = NULL,
    flanking_kb = 0,
    cytoband = NULL,
    protein_coding_only = FALSE,
    top_cells = 30L,
    as_tibble = FALSE,
    use_cache = TRUE) {
  q <- list(
    flanking_kb = as.numeric(flanking_kb)[1],
    protein_coding_only = if (isTRUE(protein_coding_only)) "1" else "0",
    top_cells = max(1L, min(100L, as.integer(top_cells)[1]))
  )
  if (!is.null(region) && nzchar(trimws(as.character(region)[1]))) {
    q$region <- trimws(as.character(region)[1])
  } else if (!is.null(cytoband) && nzchar(trimws(as.character(cytoband)[1]))) {
    q$cytoband <- trimws(as.character(cytoband)[1])
  } else {
    rlang::abort(
      "Provide either `region` (e.g. 'chr17:39500000-40000000') or `cytoband` (e.g. '17q12').",
      class = c("genular_validation_error", "genular_error")
    )
  }

  data <- .genular_request("GET", "/api/v1/genes/locus", query = q, use_cache = use_cache)
  genes_tbl <- .as_genular_tbl(.rows_to_tibble(data$genes %||% list()), data, endpoint = "/api/v1/genes/locus")
  if (isTRUE(as_tibble)) {
    return(genes_tbl)
  }
  cells_tbl <- .as_genular_tbl(.rows_to_tibble(data$cell_convergence %||% list()), data, endpoint = "/api/v1/genes/locus")
  list(
    locus = data$locus %||% list(),
    genes = genes_tbl,
    cell_convergence = cells_tbl,
    release_id = data$release_id %||% NA_character_,
    compute_ms = data$compute_ms %||% NA_real_
  )
}

#' @rdname harmonize_gene_ids
#' @export
phenotype_to_cells <- function(
    phenotypes,
    match_mode = "union",
    min_term_matches = 1L,
    top_cells = 30L,
    as_tibble = FALSE,
    use_cache = TRUE) {
  terms <- trimws(as.character(phenotypes))
  terms <- terms[nzchar(terms)]
  if (length(terms) == 0L) {
    rlang::abort("Provide at least one HPO ID (e.g. 'HP:0002721') or phenotype name.", class = c("genular_validation_error", "genular_error"))
  }
  mode <- as.character(match_mode)[1]
  if (!mode %in% c("union", "intersection")) {
    rlang::abort("`match_mode` must be 'union' or 'intersection'.", class = c("genular_validation_error", "genular_error"))
  }

  data <- .genular_request(
    "POST",
    "/api/v1/phenotypes/to-cells",
    body = list(
      phenotypes = as.list(utils::head(terms, 25L)),
      match_mode = mode,
      min_term_matches = max(1L, as.integer(min_term_matches)[1]),
      top_cells = max(1L, min(100L, as.integer(top_cells)[1]))
    ),
    use_cache = use_cache
  )
  cells_tbl <- .as_genular_tbl(.rows_to_tibble(data$cell_convergence %||% list()), data, endpoint = "/api/v1/phenotypes/to-cells")
  if (isTRUE(as_tibble)) {
    return(cells_tbl)
  }
  genes_tbl <- .as_genular_tbl(.rows_to_tibble(data$genes %||% list()), data, endpoint = "/api/v1/phenotypes/to-cells")
  list(
    summary = data$summary %||% list(),
    resolved_phenotypes = .rows_to_tibble(data$resolved_phenotypes %||% list()),
    unresolved_phenotypes = as.character(unlist(data$unresolved_phenotypes %||% list())),
    genes = genes_tbl,
    cell_convergence = cells_tbl,
    release_id = data$release_id %||% NA_character_,
    compute_ms = data$compute_ms %||% NA_real_
  )
}

#' @rdname harmonize_gene_ids
#' @export
translate_marker_panel <- function(
    markers,
    chunk_size = 250L,
    as_tibble = TRUE,
    use_cache = TRUE) {
  clean <- trimws(as.character(markers))
  clean <- clean[nzchar(clean)]
  if (length(clean) == 0L) {
    rlang::abort("Provide at least one antibody/surface marker name.", class = c("genular_validation_error", "genular_error"))
  }

  step <- max(1L, min(250L, as.integer(chunk_size)[1]))
  starts <- seq.int(1L, length(clean), by = step)
  all_rows <- list()
  last_data <- list()
  summary_acc <- list()

  for (s in starts) {
    batch <- clean[s:min(length(clean), s + step - 1L)]
    data <- .genular_request(
      "POST",
      "/api/v1/genes/translate-panel",
      body = list(markers = as.list(batch)),
      use_cache = use_cache
    )
    last_data <- data
    rows <- data$results %||% list()
    if (length(rows) > 0L) {
      all_rows <- c(all_rows, rows)
    }
    for (nm in names(data$summary %||% list())) {
      v <- data$summary[[nm]]
      if (is.numeric(v)) {
        summary_acc[[nm]] <- (summary_acc[[nm]] %||% 0L) + as.integer(v)
      }
    }
  }

  if (!isTRUE(as_tibble)) {
    return(list(status = "success", summary = summary_acc, results = all_rows))
  }
  tbl <- .as_genular_tbl(.rows_to_tibble(all_rows), last_data, endpoint = "/api/v1/genes/translate-panel")
  attr(tbl, "panel_summary") <- summary_acc
  tbl
}

#' @rdname harmonize_gene_ids
#' @export
infer_proteome_cell_origin <- function(
    identifiers,
    weights = NULL,
    top_cells = 30L,
    min_csi = 30,
    include_gene_details = TRUE,
    as_tibble = TRUE,
    use_cache = TRUE) {
  clean <- trimws(as.character(identifiers))
  clean <- utils::head(clean[nzchar(clean)], 500L)
  if (length(clean) == 0L) {
    rlang::abort("Provide at least one gene symbol, NCBI Gene ID, or UniProt accession.", class = c("genular_validation_error", "genular_error"))
  }
  body <- list(
    identifiers = as.list(clean),
    top_cells = max(1L, min(100L, as.integer(top_cells)[1])),
    min_csi = max(10, min(95, as.numeric(min_csi)[1])),
    include_gene_details = isTRUE(include_gene_details)
  )
  if (!is.null(weights) && length(weights) > 0L && !is.null(names(weights))) {
    w_list <- as.list(as.numeric(weights))
    names(w_list) <- names(weights)
    body$weights <- w_list
  }
  data <- .genular_request("POST", "/api/v1/proteome/cell-origin", body = body, use_cache = use_cache)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  tbl <- .as_genular_tbl(.rows_to_tibble(data$cell_origins %||% list()), data, endpoint = "/api/v1/proteome/cell-origin")
  attr(tbl, "secretome_summary") <- data$secretome_summary %||% list()
  tbl
}

.strip_fasta_isoform <- function(raw_tok) {
  t <- trimws(as.character(raw_tok)[1])
  if (grepl("^(sp|tr)\\|[A-Za-z0-9]{6,10}(-[0-9]+)?\\|[A-Za-z0-9_]+$", t)) {
    t <- toupper(sub("^(sp|tr)\\|([A-Za-z0-9-]+)\\|.*$", "\\2", t))
  }
  if (grepl("^[A-Za-z0-9]{6,10}-[0-9]+$", t)) {
    t <- toupper(sub("-[0-9]+$", "", t))
  }
  t
}

#' @rdname harmonize_gene_ids
#' @export
annotate_proteomics_table <- function(
    df,
    id_col = "protein_group",
    value_col = NULL,
    split_delim = ";",
    top_cells = 30L,
    min_csi = 30,
    use_cache = TRUE) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    rlang::abort("`df` must be a non-empty data.frame or tibble.", class = c("genular_validation_error", "genular_error"))
  }
  if (!id_col %in% names(df)) {
    rlang::abort(sprintf("Column '%s' not found in `df`.", id_col), class = c("genular_validation_error", "genular_error"))
  }
  if (!is.null(value_col) && !value_col %in% names(df)) {
    rlang::abort(sprintf("Value column '%s' not found in `df`.", value_col), class = c("genular_validation_error", "genular_error"))
  }

  raw_ids <- as.character(df[[id_col]])
  n_rows <- length(raw_ids)
  prim_toks <- character(n_rows)
  grp_sizes <- integer(n_rows)

  for (i in seq_len(n_rows)) {
    parts <- if (nzchar(split_delim)) strsplit(raw_ids[i], split_delim, fixed = TRUE)[[1]] else raw_ids[i]
    parts <- trimws(parts)
    parts <- parts[nzchar(parts)]
    grp_sizes[i] <- length(parts)
    prim_toks[i] <- if (length(parts) > 0L) .strip_fasta_isoform(parts[1]) else ""
  }

  uniq_toks <- unique(prim_toks[nzchar(prim_toks)])
  tok_to_gid <- list()
  tok_to_sym <- list()

  if (length(uniq_toks) > 0L) {
    tryCatch({
      h_tbl <- harmonize_gene_ids(uniq_toks, fix_excel_dates = TRUE, include_mane = FALSE, as_tibble = TRUE, use_cache = use_cache)
      if (nrow(h_tbl) > 0L) {
        for (j in seq_len(nrow(h_tbl))) {
          st <- as.character(h_tbl$status[j] %||% "unmapped")
          gid <- h_tbl$ncbi_gene_id[j]
          if (!identical(st, "unmapped") && !is.na(gid)) {
            inp <- as.character(h_tbl$input[j])
            tok_to_gid[[inp]] <- as.integer(gid)
            tok_to_sym[[inp]] <- as.character(h_tbl$symbol[j] %||% NA_character_)
          }
        }
      }
    }, error = function(e) NULL)
  }

  val_nums <- if (!is.null(value_col)) suppressWarnings(as.numeric(df[[value_col]])) else rep(NA_real_, n_rows)
  target_ids <- character(n_rows)
  weights_map <- list()
  for (i in seq_len(n_rows)) {
    p <- prim_toks[i]
    if (!nzchar(p)) next
    tid <- if (!is.null(tok_to_gid[[p]])) as.character(tok_to_gid[[p]]) else p
    target_ids[i] <- tid
    if (!is.na(val_nums[i]) && abs(val_nums[i]) > 0) {
      w <- abs(val_nums[i])
      prev <- weights_map[[tid]] %||% 0
      if (w > prev) weights_map[[tid]] <- w
    }
  }

  uniq_targets <- unique(target_ids[nzchar(target_ids)])
  w_vec <- if (length(weights_map) > 0L) unlist(weights_map) else NULL
  co_resp <- infer_proteome_cell_origin(
    uniq_targets,
    weights = w_vec,
    top_cells = top_cells,
    min_csi = min_csi,
    include_gene_details = TRUE,
    as_tibble = FALSE,
    use_cache = use_cache
  )

  prot_by_key <- list()
  for (p in (co_resp$proteins %||% list())) {
    if (!is.list(p)) next
    if (!is.null(p$ncbi_gene_id)) prot_by_key[[as.character(as.integer(p$ncbi_gene_id))]] <- p
    if (!is.null(p$symbol)) prot_by_key[[toupper(as.character(p$symbol))]] <- p
    if (!is.null(p$uniprot_id)) prot_by_key[[toupper(as.character(p$uniprot_id))]] <- p
  }

  annot_rows <- vector("list", n_rows)
  unmapped <- character(0)
  for (i in seq_len(n_rows)) {
    p_tok <- prim_toks[i]
    tid <- target_ids[i]
    rec <- prot_by_key[[tid]] %||% prot_by_key[[toupper(p_tok)]]
    if (is.null(rec)) {
      if (nzchar(p_tok)) unmapped <- c(unmapped, p_tok)
      annot_rows[[i]] <- list(
        primary_protein_id = if (nzchar(p_tok)) p_tok else NA_character_,
        protein_group_size = grp_sizes[i],
        canonical_symbol = tok_to_sym[[p_tok]] %||% NA_character_,
        ncbi_gene_id = tok_to_gid[[p_tok]] %||% NA_integer_,
        uniprot_id = NA_character_,
        is_surfaceome = NA,
        is_secreted = NA,
        has_signal_peptide = NA,
        tm_count = NA_integer_,
        topology_label = NA_character_,
        max_ectodomain_aa = NA_integer_,
        soluble_sink_risk = NA,
        top_cell_id = NA_character_,
        top_cell_name = NA_character_,
        primary_lineage = NA_character_,
        peak_csi = NA_real_,
        vital_organ_safety_pct = NA_real_,
        pdb_count = NA_integer_,
        pfam_domains = NA_character_
      )
    } else {
      pfams <- unlist(rec$pfam_domains %||% list())
      annot_rows[[i]] <- list(
        primary_protein_id = p_tok,
        protein_group_size = grp_sizes[i],
        canonical_symbol = as.character(rec$symbol %||% NA_character_),
        ncbi_gene_id = as.integer(rec$ncbi_gene_id %||% NA_integer_),
        uniprot_id = as.character(rec$uniprot_id %||% NA_character_),
        is_surfaceome = isTRUE(rec$is_surfaceome),
        is_secreted = isTRUE(rec$is_secreted),
        has_signal_peptide = isTRUE(rec$has_signal_peptide),
        tm_count = as.integer(rec$tm_count %||% NA_integer_),
        topology_label = as.character(rec$topology_label %||% NA_character_),
        max_ectodomain_aa = as.integer(rec$max_ectodomain_aa %||% NA_integer_),
        soluble_sink_risk = isTRUE(rec$soluble_sink_risk),
        top_cell_id = as.character(rec$top_cell_id %||% NA_character_),
        top_cell_name = as.character(rec$top_cell_name %||% NA_character_),
        primary_lineage = as.character(rec$primary_lineage %||% NA_character_),
        peak_csi = as.numeric(rec$max_csi %||% NA_real_),
        vital_organ_safety_pct = as.numeric(rec$vital_organ_safety_pct %||% NA_real_),
        pdb_count = as.integer(rec$pdb_count %||% NA_integer_),
        pfam_domains = if (length(pfams) > 0L) paste(pfams, collapse = "; ") else NA_character_
      )
    }
  }

  annotated_tbl <- dplyr::bind_cols(tibble::as_tibble(df), .rows_to_tibble(annot_rows))
  annotated_tbl <- .as_genular_tbl(annotated_tbl, co_resp, endpoint = "/api/v1/proteome/cell-origin")
  origins_tbl <- .as_genular_tbl(.rows_to_tibble(co_resp$cell_origins %||% list()), co_resp, endpoint = "/api/v1/proteome/cell-origin")
  lineage_tbl <- .rows_to_tibble(co_resp$lineage_summary %||% list())

  list(
    annotated = annotated_tbl,
    cell_origins = origins_tbl,
    lineage_summary = lineage_tbl,
    secretome_summary = co_resp$secretome_summary %||% list(),
    unmapped = unique(unmapped),
    compute_ms = co_resp$compute_ms %||% NA_real_
  )
}
