#' Therapeutics, Drug Safety Simulation & Disease-to-Health State Restoration
#'
#' Programmatic R interface to Genular's Therapeutics, 12-organ single-cell
#' polypharmacology safety simulation, target modality routing, and same-organ
#' Disease-to-Health State Restoration endpoints (`/api/v1/drugs`,
#' `/api/v1/drug/*`, `/api/v1/gene/{id}/modality`, `/api/v1/modulation/*`):
#' * `get_modulation_status()` and `get_modulation_benchmark()`: index census
#'   and retrospective clinical validation metrics.
#' * `list_drugs()`, `get_drug_profile()`, and `simulate_drug_dose()`: browse
#'   ChEMBL clinical drugs, inspect target spectra and safety summaries, and
#'   simulate Hill occupancy and 12-organ hazard at custom free concentrations
#'   or 2-drug combinations.
#' * `get_gene_modality()`: inspect therapeutic modality routing, linked
#'   clinical drugs, and split-address endocytic delivery partners for a gene.
#' * `list_restoration_ecosystems()`, `compute_state_restoration()`, and
#'   `get_restoration_drugs()`: browse matched disease-organ ecosystems and
#'   compute 3-tier same-organ State Restoration plans.
#'
#' @param search Optional search string.
#' @param phase Clinical phase filter (`"all"`, `"approved"`, `"phase3"`,
#'   `"phase12"`, `"probe"`).
#' @param molecule_type Molecule type filter (default `"all"`).
#' @param atc ATC level-1 filter (default `"all"`).
#' @param action Primary action sign filter (`"all"`, `"negative"`,
#'   `"positive"`, `"binding"`).
#' @param safety Safety filter (`"all"`, `"no_black_box"`, `"clean_vital"`).
#' @param sort Sort key (default `"recommended"`).
#' @param page Integer page number.
#' @param per_page Integer results per page.
#' @param chembl_id ChEMBL compound ID (e.g. `"CHEMBL941"` for Imatinib).
#' @param pC Optional free concentration on the `-log10(M)` scale.
#' @param conc_nm Optional free concentration in nanomolar (nM).
#' @param partner_chembl_id Optional partner ChEMBL ID for 2-drug combination
#'   safety simulation.
#' @param partner_pC Optional partner concentration (`-log10(M)`).
#' @param gene_id HGNC symbol or numeric NCBI Gene ID (e.g. `"EGFR"` or `1956`).
#' @param organ_system Organ system filter (default `"all"`).
#' @param disease_id Disease Ontology ID (e.g. `"MONDO0005812"`).
#' @param tissue_id Optional UBERON tissue ID (e.g. `"UBERON0000178"`).
#' @param cell_id Optional Cell Ontology ID to scope restoration to one cell type.
#' @param min_cells Minimum matched cell types when listing ecosystems.
#' @param min_phase Minimum ChEMBL clinical phase (default `0`).
#' @param max_drugs Maximum Tier 1 restoration drugs to return (default `20L`).
#' @param evidence_mode Evidence filter (`"all"`, `"dual_validated"`,
#'   `"transcriptomic"`).
#' @param as_tibble Logical; return a `genular_tbl` tibble (`TRUE` default).
#' @param use_cache Logical; use auth-scoped local RDS cache (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured named list.
#' @examples
#' \dontrun{
#' list_restoration_ecosystems(search = "influenza")
#' plan <- compute_state_restoration("MONDO0005812", tissue_id = "UBERON0000178")
#' drug <- get_drug_profile("CHEMBL941")
#' sim <- simulate_drug_dose("CHEMBL941", pC = 6.5)
#' }
#' @export
get_modulation_status <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/modulation/status", use_cache = use_cache)
}

#' @rdname get_modulation_status
#' @export
get_modulation_benchmark <- function(use_cache = TRUE) {
  .genular_request("GET", "/api/v1/modulation/benchmark", use_cache = use_cache)
}

#' @rdname get_modulation_status
#' @export
list_drugs <- function(
    search = "",
    phase = "all",
    molecule_type = "all",
    atc = "all",
    action = "all",
    safety = "all",
    sort = "recommended",
    page = 1L,
    per_page = 24L,
    as_tibble = TRUE) {
  q <- list(
    search = trimws(as.character(search)[1]),
    phase = as.character(phase)[1],
    molecule_type = as.character(molecule_type)[1],
    atc = as.character(atc)[1],
    action = as.character(action)[1],
    safety = as.character(safety)[1],
    sort = as.character(sort)[1],
    page = max(1L, as.integer(page)[1]),
    per_page = max(1L, min(100L, as.integer(per_page)[1]))
  )
  data <- .genular_request("GET", "/api/v1/drugs", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/drugs")
}

#' @rdname get_modulation_status
#' @export
get_drug_profile <- function(chembl_id, use_cache = TRUE) {
  cid <- toupper(trimws(as.character(chembl_id)[1]))
  if (!nzchar(cid)) {
    rlang::abort("`chembl_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(cid, reserved = TRUE)
  .genular_request("GET", sprintf("/api/v1/drug/%s", enc), use_cache = use_cache)
}

#' @rdname get_modulation_status
#' @export
simulate_drug_dose <- function(
    chembl_id,
    pC = NULL,
    conc_nm = NULL,
    partner_chembl_id = NULL,
    partner_pC = NULL,
    use_cache = TRUE) {
  cid <- toupper(trimws(as.character(chembl_id)[1]))
  if (!nzchar(cid)) {
    rlang::abort("`chembl_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  body <- list()
  if (!is.null(pC)) body$pC <- as.numeric(pC)[1]
  if (!is.null(conc_nm)) body$conc_nm <- as.numeric(conc_nm)[1]
  if (!is.null(partner_chembl_id) && nzchar(trimws(as.character(partner_chembl_id)[1]))) {
    body$partner_chembl_id <- toupper(trimws(as.character(partner_chembl_id)[1]))
  }
  if (!is.null(partner_pC)) body$partner_pC <- as.numeric(partner_pC)[1]
  enc <- utils::URLencode(cid, reserved = TRUE)
  .genular_request(
    "POST",
    sprintf("/api/v1/drug/%s/simulate-dose", enc),
    body = body,
    use_cache = use_cache
  )
}

#' @rdname get_modulation_status
#' @export
get_gene_modality <- function(gene_id, use_cache = TRUE) {
  raw <- trimws(as.character(gene_id)[1])
  if (!nzchar(raw)) {
    rlang::abort("`gene_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  enc <- utils::URLencode(raw, reserved = TRUE)
  .genular_request("GET", sprintf("/api/v1/gene/%s/modality", enc), use_cache = use_cache)
}

#' @rdname get_modulation_status
#' @export
list_restoration_ecosystems <- function(
    search = "",
    organ_system = "all",
    disease_id = "",
    tissue_id = "",
    min_cells = 1L,
    page = 1L,
    per_page = 30L,
    as_tibble = TRUE) {
  q <- list(
    search = trimws(as.character(search)[1]),
    organ_system = as.character(organ_system)[1],
    min_cells = max(1L, as.integer(min_cells)[1]),
    page = max(1L, as.integer(page)[1]),
    per_page = max(1L, min(100L, as.integer(per_page)[1]))
  )
  if (nzchar(trimws(as.character(disease_id)[1]))) {
    q$disease_id <- normalize_disease_id(disease_id)[1]
  }
  if (nzchar(trimws(as.character(tissue_id)[1]))) {
    q$tissue_id <- normalize_tissue_id(tissue_id)[1]
  }
  data <- .genular_request("GET", "/api/v1/modulation/ecosystems", query = q)
  if (!isTRUE(as_tibble)) {
    return(data)
  }
  .as_genular_tbl(.rows_to_tibble(data$results %||% list()), data, endpoint = "/api/v1/modulation/ecosystems")
}

#' @rdname get_modulation_status
#' @export
compute_state_restoration <- function(
    disease_id,
    tissue_id = NULL,
    cell_id = NULL,
    min_phase = 0,
    max_drugs = 20L,
    evidence_mode = "all",
    use_cache = TRUE) {
  did <- normalize_disease_id(disease_id)[1]
  if (!nzchar(did)) {
    rlang::abort("`disease_id` is required.", class = c("genular_validation_error", "genular_error"))
  }
  body <- list(
    disease_id = did,
    min_phase = as.numeric(min_phase)[1],
    max_drugs = max(1L, min(100L, as.integer(max_drugs)[1])),
    evidence_mode = tolower(trimws(as.character(evidence_mode)[1]))
  )
  if (!is.null(tissue_id) && nzchar(trimws(as.character(tissue_id)[1]))) {
    body$tissue_id <- normalize_tissue_id(tissue_id)[1]
  }
  if (!is.null(cell_id) && nzchar(trimws(as.character(cell_id)[1]))) {
    body$cell_id <- normalize_cell_id(cell_id)[1]
  }
  .genular_request("POST", "/api/v1/modulation/restore", body = body, use_cache = use_cache)
}

#' @rdname get_modulation_status
#' @export
get_restoration_drugs <- function(
    disease_id,
    tissue_id = NULL,
    cell_id = NULL,
    min_phase = 0,
    max_drugs = 20L,
    evidence_mode = "all") {
  data <- compute_state_restoration(
    disease_id = disease_id,
    tissue_id = tissue_id,
    cell_id = cell_id,
    min_phase = min_phase,
    max_drugs = max_drugs,
    evidence_mode = evidence_mode
  )
  plan <- if (is.list(data$restoration_plan)) data$restoration_plan else list()
  rows <- plan$tier1_drugs %||% list()
  .as_genular_tbl(.rows_to_tibble(rows), data, endpoint = "/api/v1/modulation/restore")
}
