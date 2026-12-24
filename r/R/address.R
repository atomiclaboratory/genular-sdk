.default_protected_organs <- c(
  "brain_cns",
  "heart_cardiovascular",
  "lung_respiratory",
  "liver_hepatobiliary",
  "kidney_renal"
)

#' Target Search (CAR-T Gates, Safety Audits & FACS Panels)
#'
#' Programmatic interface to Genular Target Search (`/api/v1/cell-address/*`).
#' Registered users authenticating with `GENULAR_API_KEY` automatically unlock
#' unlimited custom queries.
#'
#' * `compile_cell_address()`: compile any free-text or structured blueprint.
#' * `design_therapeutic_gate()`: compile 1-gene and 2-gene (`AND`/`NOT`) CAR-T
#'   or bispecific logic gates sparing vital organs.
#' * `audit_gene_safety()`: run a whole-body off-tumor toxicity audit across
#'   protected human organ systems and synthesize rescue logic gates.
#' * `drilldown_organ_safety()`: inspect the exact cell types and tissues driving
#'   off-tumor expression inside a protected vital organ.
#' * `design_facs_panel()`: compile a surface-verified spectral flow cytometry /
#'   FACS / CITE-seq antibody panel.
#' * `list_address_presets()`, `get_address_quota()`, `suggest_cell_address()`,
#'   `share_cell_address()`.
#'
#' @param query Optional natural-language cell-addressing query string.
#' @param mode Optional search mode (`"therapeutic"`, `"audit"`, `"panel"`,
#'   `"explore"`, or `"compare"`).
#' @param cell_id Optional Cell Ontology ID (e.g. `"CL0000236"`).
#' @param context Optional `UBERON|MONDO/PATO` context string.
#' @param gene Target HGNC gene symbol for toxicity audit (e.g. `"ERBB2"`).
#' @param disease_id Optional Disease Ontology ID.
#' @param tissue_id Optional UBERON tissue ID.
#' @param protected_organs Character vector of protected vital organ system IDs.
#' @param panel_submode Character panel submode (default `"facs"`).
#' @param panel_size Integer antibody panel size (default `8L`).
#' @param no_cache Logical; bypass server blueprint cache when `TRUE`.
#' @return Structured blueprint list (`genular_blueprint` S3 class) or
#'   `genular_tbl` tibble (`list_address_presets`, `drilldown_organ_safety`).
#' @examples
#' \dontrun{
#' gate <- design_therapeutic_gate(
#'   cell_id = "CL0000236",
#'   context = "UBERON0000178|PATO0000461"
#' )
#' audit <- audit_gene_safety("ERBB2")
#' lung_cells <- drilldown_organ_safety("ERBB2", "lung_respiratory")
#' }
#' @export
compile_cell_address <- function(
    query = NULL,
    mode = NULL,
    cell_id = NULL,
    context = NULL,
    gene = NULL,
    disease_id = NULL,
    tissue_id = NULL,
    protected_organs = NULL,
    panel_submode = NULL,
    panel_size = NULL,
    no_cache = FALSE) {
  body <- list()
  if (!is.null(query) && nzchar(trimws(query))) body$query <- trimws(as.character(query)[1])
  if (!is.null(mode) && nzchar(trimws(mode))) body$mode <- trimws(as.character(mode)[1])
  if (!is.null(cell_id) && nzchar(trimws(cell_id))) body$cell_id <- normalize_cell_id(cell_id)[1]
  if (!is.null(context) && nzchar(trimws(context)) && context != "overall") body$context <- trimws(as.character(context)[1])
  if (!is.null(gene) && nzchar(trimws(gene))) body$gene <- toupper(trimws(as.character(gene)[1]))
  if (!is.null(disease_id) && nzchar(trimws(disease_id))) body$disease_id <- toupper(gsub(":", "", trimws(as.character(disease_id)[1])))
  if (!is.null(tissue_id) && nzchar(trimws(tissue_id))) body$tissue_id <- toupper(gsub(":", "", trimws(as.character(tissue_id)[1])))
  if (!is.null(protected_organs)) body$protected_organs <- as.list(as.character(protected_organs))
  if (!is.null(panel_submode)) body$panel_submode <- as.character(panel_submode)[1]
  if (!is.null(panel_size)) body$panel_size <- as.integer(panel_size)[1]
  if (isTRUE(no_cache)) body$no_cache <- TRUE

  res <- .genular_request("POST", "/api/v1/cell-address/compile", body = body, use_cache = !isTRUE(no_cache))
  attr(res, "genular_provenance") <- .extract_provenance(res, endpoint = "/api/v1/cell-address/compile")
  class(res) <- unique(c("genular_blueprint", class(res)))
  res
}

#' @rdname compile_cell_address
#' @export
design_therapeutic_gate <- function(
    cell_id = NULL,
    query = NULL,
    context = "overall",
    protected_organs = .default_protected_organs,
    no_cache = FALSE) {
  compile_cell_address(
    query = query,
    mode = "therapeutic",
    cell_id = cell_id,
    context = context,
    protected_organs = protected_organs,
    no_cache = no_cache
  )
}

#' @rdname compile_cell_address
#' @export
audit_gene_safety <- function(
    gene,
    protected_organs = c(.default_protected_organs, "hematopoietic_blood_bm"),
    no_cache = FALSE) {
  compile_cell_address(
    mode = "audit",
    gene = gene,
    protected_organs = protected_organs,
    no_cache = no_cache
  )
}

#' @rdname compile_cell_address
#' @export
design_facs_panel <- function(
    cell_id = NULL,
    query = NULL,
    context = NULL,
    panel_size = 8L,
    panel_submode = "facs",
    no_cache = FALSE) {
  compile_cell_address(
    query = query,
    mode = "panel",
    cell_id = cell_id,
    context = context,
    panel_size = panel_size,
    panel_submode = panel_submode,
    no_cache = no_cache
  )
}

#' @rdname compile_cell_address
#' @param gene_a Primary HGNC gene symbol to inspect in `organ_id`.
#' @param organ_id Protected organ system key (e.g. `"lung_respiratory"`,
#'   `"kidney_renal"`, `"heart_cardiovascular"`, `"brain_cns"`, `"liver_hepatobiliary"`).
#' @param gene_b Optional secondary partner gene for 2-gene gate drilldowns.
#' @param gate_type Character `"SINGLE"`, `"AND"`, or `"NOT"`.
#' @param view_mode Character `"csi_clean"` (default) or `"naive_raw"`.
#' @param exclude_cell_id Optional target `CL` ID to exclude from off-tumor hits.
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE`, default).
#' @export
drilldown_organ_safety <- function(
    gene_a,
    organ_id,
    gene_b = NULL,
    gate_type = "SINGLE",
    view_mode = "csi_clean",
    exclude_cell_id = NULL,
    as_tibble = TRUE) {
  body <- list(
    gene_a = toupper(trimws(as.character(gene_a)[1])),
    organ_id = trimws(as.character(organ_id)[1]),
    gate_type = toupper(trimws(as.character(gate_type)[1])),
    view_mode = tolower(trimws(as.character(view_mode)[1]))
  )
  if (!is.null(gene_b) && nzchar(gene_b)) body$gene_b <- toupper(trimws(as.character(gene_b)[1]))
  if (!is.null(exclude_cell_id) && nzchar(exclude_cell_id)) body$exclude_cell_id <- normalize_cell_id(exclude_cell_id)[1]

  data <- .genular_request("POST", "/api/v1/cell-address/organ-drilldown", body = body)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  rows <- data$rows %||% data$cells %||% data$results %||% list()
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/cell-address/organ-drilldown")
}

#' @rdname compile_cell_address
#' @export
list_address_presets <- function() {
  data <- .genular_request("GET", "/api/v1/cell-address/presets", query = list(include_default = "0"))
  .as_genular_tbl(.rows_to_tibble(data$presets %||% list()), data, endpoint = "/api/v1/cell-address/presets")
}

#' @rdname compile_cell_address
#' @export
get_address_quota <- function() {
  data <- .genular_request("GET", "/api/v1/cell-address/quota", use_cache = FALSE)
  q <- data$quota %||% data
  tibble::tibble(
    authenticated = isTRUE(q$authenticated),
    unlimited = isTRUE(q$unlimited),
    limit = as.integer(q$limit %||% NA_integer_),
    used = as.integer(q$used %||% 0L),
    remaining = as.integer(q$remaining %||% NA_integer_)
  )
}

#' @rdname compile_cell_address
#' @param limit Integer autocomplete suggestion limit.
#' @export
suggest_cell_address <- function(query, limit = 8L) {
  .genular_request(
    "GET",
    "/api/v1/cell-address/suggest",
    query = list(q = trimws(as.character(query)[1]), limit = max(1L, min(25L, as.integer(limit)[1])))
  )
}

#' @rdname compile_cell_address
#' @param state Named list of cell-addressing parameters to snapshot into an
#'   immutable `/s/<token>` permalink.
#' @export
share_cell_address <- function(state) {
  .genular_request("POST", "/api/v1/cell-address/share", body = list(state = state), use_cache = FALSE)
}

#' @rdname compile_cell_address
#' @param genes Character vector (or comma-separated string) of 1 to 3 HGNC gene symbols.
#' @param cell_name Optional human-readable cell name hint for single-cell verification.
#' @param tissue_label,disease_label Optional tissue and disease label hints.
#' @param dataset_uuid Optional explicit dataset version UUID.
#' @export
verify_cell_address_single_cell <- function(
    genes,
    gate_type = NULL,
    cell_id = NULL,
    cell_name = NULL,
    tissue_label = NULL,
    disease_label = NULL,
    dataset_uuid = NULL,
    no_cache = FALSE) {
  if (length(genes) == 1L && grepl("[,;]", as.character(genes)[1])) {
    gvec <- unlist(strsplit(as.character(genes)[1], "[,;]"))
  } else {
    gvec <- as.character(genes)
  }
  gvec <- utils::head(toupper(trimws(gvec[nzchar(trimws(gvec))])), 3L)
  body <- list(genes = as.list(gvec))
  if (!is.null(gate_type) && nzchar(trimws(as.character(gate_type)[1]))) body$gate_type <- toupper(trimws(as.character(gate_type)[1]))
  if (!is.null(cell_id) && nzchar(trimws(as.character(cell_id)[1]))) body$cell_id <- normalize_cell_id(cell_id)[1]
  if (!is.null(cell_name) && nzchar(trimws(as.character(cell_name)[1]))) body$cell_name <- trimws(as.character(cell_name)[1])
  if (!is.null(tissue_label) && nzchar(trimws(as.character(tissue_label)[1]))) body$tissue_label <- trimws(as.character(tissue_label)[1])
  if (!is.null(disease_label) && nzchar(trimws(as.character(disease_label)[1]))) body$disease_label <- trimws(as.character(disease_label)[1])
  if (!is.null(dataset_uuid) && nzchar(trimws(as.character(dataset_uuid)[1]))) body$dataset_uuid <- trimws(as.character(dataset_uuid)[1])
  if (isTRUE(no_cache)) body$no_cache <- TRUE
  .genular_request(
    "POST",
    "/api/v1/cell-address/verify-single-cell",
    body = body,
    use_cache = !isTRUE(no_cache)
  )
}

#' @rdname compile_cell_address
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @export
get_address_benchmark_summary <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/cell-address/benchmark-summary", use_cache = use_cache)
}
