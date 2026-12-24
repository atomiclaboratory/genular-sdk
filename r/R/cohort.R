#' Cohort Analysis: Encrypted Marker Audit, Ontology Annotation & Donor CSI Scoring
#'
#' Programmatic R interface to Genular's privacy-preserving Cohort Analysis
#' (`/api/v1/csi2/*`):
#' * `cohort_presets()` & `get_cohort_preset()`: free curated biological reference
#'   presets accessible without an API key.
#' * `cohort_quota()`: inspect your tier's daily job allowance, max upload MB,
#'   allowed formats, and surge credit balance.
#' * `submit_cohort_job()`, `list_cohort_jobs()`, `get_cohort_job()`,
#'   `wait_cohort_job()`, `export_cohort_job()`, `shred_cohort_job()`: low-level
#'   encrypted asynchronous job lifecycle controls (`AES-256-GCM`, optional
#'   zero-knowledge `Argon2id` passphrase, and 1-click crypto-shredding).
#' * `audit_cluster_markers()`: Workflow 1 (Cluster Marker Audit & Artifact Screener).
#' * `annotate_clusters_csi()`: Workflow 2 (Context- & Ontology-Aware Cell-Type
#'   Annotator with Cell Ontology DAG ancestor fallback).
#' * `score_cohort_csi()`: Workflow 3 (Donor-Aware Provisional CSI Scorer &
#'   Atlas Consensus Delta-CSI Comparator).
#'
#' @param preset_id Character curated reference preset ID.
#' @param workflow Character workflow: `"marker_audit"`, `"cluster_annotator"`,
#'   or `"cohort_csi_scorer"`.
#' @param data A `data.frame` / `tibble`, named list of cluster marker vectors,
#'   or path to a CSV/TSV/JSON/Parquet/`.h5ad` file.
#' @param title Optional character job label.
#' @param context Character CSI context (`"overall"` or `UBERON...|MONDO...`).
#' @param baseline Character CSI baseline (`"primary"`, `"sibling"`, `"lineage"`, `"broad"`).
#' @param gene_set Character `"all"` or `"protein_coding"`.
#' @param retention_ttl Character auto-shred retention (`"1h"`, `"24h"`, `"7d"`).
#' @param donor_col,cluster_col Column names for donor and cluster identifiers.
#' @param target_cell_id Optional target Cell Ontology ID for single-cluster audits.
#' @param cluster_cell_map Optional named list/vector mapping cluster names to `CL...` IDs.
#' @param passphrase Optional zero-knowledge passphrase (`X-CSI-Passphrase` header).
#' @param job_id Character job identifier returned by `submit_cohort_job()`.
#' @param include_result Logical; decrypt and include result payload when completed.
#' @param poll_interval Initial polling interval in seconds (adaptive backoff).
#' @param max_wait Maximum wait timeout in seconds (default `300`).
#' @param shred_after_fetch Logical; immediately crypto-shred the server job after
#'   fetching results (`FALSE` default).
#' @param format Character export format (`"csv"`, `"tsv"`, `"json"`, or `"tibble"`).
#' @param limit Integer max jobs to list.
#' @param as_tibble Logical; return a provenance-stamped `genular_tbl` (`TRUE` default).
#' @return A `genular_tbl` [tibble::tibble()] or structured list with active CSI
#'   release provenance.
#' @examples
#' \dontrun{
#' cohort_presets()
#' cohort_quota()
#' audit_tbl <- audit_cluster_markers(markers_df, shred_after_fetch = TRUE)
#' }
#' @export
cohort_presets <- function() {
  data <- .genular_request("GET", "/api/v1/csi2/presets", use_cache = TRUE)
  .rows_to_tibble(data$presets %||% list())
}

#' @rdname cohort_presets
#' @export
get_cohort_preset <- function(preset_id) {
  pid <- trimws(as.character(preset_id)[1])
  if (!nzchar(pid)) {
    rlang::abort("`preset_id` must be a non-empty string.", class = c("genular_validation_error", "genular_error"))
  }
  .genular_request("GET", sprintf("/api/v1/csi2/presets/%s", pid), use_cache = TRUE)
}

#' @rdname cohort_presets
#' @param file Optional file path to save exported preset content.
#' @export
export_cohort_preset <- function(preset_id, format = c("csv", "tsv", "json"), file = NULL) {
  format <- match.arg(format)
  pid <- trimws(as.character(preset_id)[1])
  if (!nzchar(pid)) {
    rlang::abort("`preset_id` must be a non-empty string.", class = c("genular_validation_error", "genular_error"))
  }
  resp <- .genular_request_raw(
    "GET",
    sprintf("/api/v1/csi2/presets/%s/export", pid),
    query = list(format = format)
  )
  txt <- httr2::resp_body_string(resp)
  if (!is.null(file)) {
    writeLines(txt, con = path.expand(file), useBytes = TRUE)
  }
  if (format == "json") {
    return(jsonlite::fromJSON(txt, simplifyVector = FALSE))
  }
  txt
}

#' @rdname cohort_presets
#' @export
cohort_quota <- function() {
  .genular_request("GET", "/api/v1/csi2/quota", use_cache = FALSE)
}

#' @rdname cohort_presets
#' @export
list_cohort_jobs <- function(limit = 25L) {
  data <- .genular_request(
    "GET",
    "/api/v1/csi2/jobs",
    query = list(limit = max(1L, min(100L, as.integer(limit)[1]))),
    use_cache = FALSE
  )
  .rows_to_tibble(data$jobs %||% list())
}

#' @rdname cohort_presets
#' @export
submit_cohort_job <- function(
    workflow,
    data,
    title = NULL,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    retention_ttl = "24h",
    donor_col = "donor_id",
    cluster_col = "cluster",
    target_cell_id = NULL,
    cluster_cell_map = NULL,
    passphrase = NULL) {
  wf <- tolower(trimws(as.character(workflow)[1]))
  if (!wf %in% c("marker_audit", "cluster_annotator", "cohort_csi_scorer")) {
    rlang::abort(
      "`workflow` must be one of 'marker_audit', 'cluster_annotator', or 'cohort_csi_scorer'.",
      class = c("genular_validation_error", "genular_error")
    )
  }

  hdrs <- if (!is.null(passphrase) && nzchar(trimws(passphrase))) {
    list(`X-CSI-Passphrase` = trimws(as.character(passphrase)[1]))
  } else {
    NULL
  }

  if (is.character(data) && length(data) == 1L && file.exists(data)) {
    upload_path <- path.expand(data)
    mp <- list(
      dataset_file = curl::form_file(upload_path),
      workflow = wf,
      context = as.character(context)[1],
      baseline = as.character(baseline)[1],
      gene_set = as.character(gene_set)[1],
      retention_ttl = as.character(retention_ttl)[1],
      donor_col = as.character(donor_col)[1],
      cluster_col = as.character(cluster_col)[1]
    )
    if (!is.null(title) && nzchar(title)) mp$title <- as.character(title)[1]
    if (!is.null(target_cell_id) && nzchar(target_cell_id)) mp$target_cell_id <- as.character(target_cell_id)[1]
    if (!is.null(cluster_cell_map)) mp$cluster_cell_map <- jsonlite::toJSON(as.list(cluster_cell_map), auto_unbox = TRUE)

    res <- .genular_request("POST", "/api/v1/csi2/jobs", multipart = mp, headers = hdrs, use_cache = FALSE)
    return(res$job %||% res)
  }

  body <- list(
    workflow = wf,
    context = as.character(context)[1],
    baseline = as.character(baseline)[1],
    gene_set = as.character(gene_set)[1],
    retention_ttl = as.character(retention_ttl)[1],
    donor_col = as.character(donor_col)[1],
    cluster_col = as.character(cluster_col)[1]
  )
  if (!is.null(title) && nzchar(title)) body$title <- as.character(title)[1]
  if (!is.null(target_cell_id) && nzchar(target_cell_id)) body$target_cell_id <- as.character(target_cell_id)[1]
  if (!is.null(cluster_cell_map)) body$cluster_cell_map <- as.list(cluster_cell_map)

  if (is.data.frame(data)) {
    if (nrow(data) == 0L) {
      rlang::abort("`data` data.frame cannot be empty.", class = c("genular_validation_error", "genular_error"))
    }
    con <- textConnection(NULL, "w")
    csv_lines <- tryCatch(
      {
        utils::write.csv(data, file = con, row.names = FALSE)
        textConnectionValue(con)
      },
      finally = close(con)
    )
    body$input_format <- "csv"
    body$csv_text <- paste(csv_lines, collapse = "\n")
  } else if (is.list(data) && !is.null(names(data))) {
    body$cluster_markers <- lapply(data, function(v) as.list(as.character(v)))
  } else {
    rlang::abort(
      "`data` must be a data.frame/tibble, named list of cluster marker vectors, or existing file path.",
      class = c("genular_validation_error", "genular_error")
    )
  }

  res <- .genular_request("POST", "/api/v1/csi2/jobs", body = body, headers = hdrs, use_cache = FALSE)
  res$job %||% res
}

#' @rdname cohort_presets
#' @export
get_cohort_job <- function(job_id, include_result = TRUE, passphrase = NULL) {
  jid <- trimws(as.character(job_id)[1])
  hdrs <- if (!is.null(passphrase) && nzchar(trimws(passphrase))) {
    list(`X-CSI-Passphrase` = trimws(as.character(passphrase)[1]))
  } else {
    NULL
  }
  .genular_request(
    "GET",
    sprintf("/api/v1/csi2/jobs/%s", jid),
    query = list(includeResult = if (isTRUE(include_result)) 1L else 0L),
    headers = hdrs,
    use_cache = FALSE
  )
}

#' @rdname cohort_presets
#' @export
wait_cohort_job <- function(
    job_id,
    poll_interval = 0.75,
    max_wait = 300,
    passphrase = NULL,
    shred_after_fetch = FALSE) {
  deadline <- as.numeric(Sys.time()) + max(5, as.numeric(max_wait)[1])
  delay <- max(0.3, as.numeric(poll_interval)[1])

  repeat {
    payload <- get_cohort_job(job_id, include_result = TRUE, passphrase = passphrase)
    st <- tolower(as.character(payload$status %||% ""))
    if (identical(st, "completed")) {
      if (isTRUE(payload$result_locked)) {
        rlang::abort(
          payload$lock_message %||% "Zero-knowledge passphrase required to decrypt completed job.",
          class = c("genular_auth_error", "genular_error")
        )
      }
      if (isTRUE(shred_after_fetch)) {
        shred_cohort_job(job_id)
      }
      return(payload)
    }
    if (identical(st, "failed")) {
      rlang::abort(
        sprintf("Cohort CSI job '%s' failed: %s", job_id, payload$error_message %||% "Worker error"),
        class = c("genular_server_error", "genular_error")
      )
    }
    if (identical(st, "shredded")) {
      rlang::abort(sprintf("Cohort CSI job '%s' has already been shredded.", job_id), class = "genular_error")
    }
    if (as.numeric(Sys.time()) >= deadline) {
      rlang::abort(sprintf("Timed out waiting for Cohort CSI job '%s' (last status: %s).", job_id, st), class = "genular_error")
    }
    Sys.sleep(delay)
    delay <- min(3.0, delay * 1.25)
  }
}

#' @rdname cohort_presets
#' @export
shred_cohort_job <- function(job_id) {
  jid <- trimws(as.character(job_id)[1])
  .genular_request("DELETE", sprintf("/api/v1/csi2/jobs/%s", jid), use_cache = FALSE)
}

#' @rdname cohort_presets
#' @export
export_cohort_job <- function(job_id, format = "tibble", passphrase = NULL) {
  jid <- trimws(as.character(job_id)[1])
  fmt <- tolower(trimws(as.character(format)[1]))
  raw_fmt <- if (identical(fmt, "tibble")) "csv" else fmt
  hdrs <- if (!is.null(passphrase) && nzchar(trimws(passphrase))) {
    list(`X-CSI-Passphrase` = trimws(as.character(passphrase)[1]))
  } else {
    NULL
  }
  resp <- .genular_request_raw(
    "GET",
    sprintf("/api/v1/csi2/jobs/%s/export", jid),
    query = list(format = raw_fmt),
    headers = hdrs
  )
  txt <- httr2::resp_body_string(resp)
  if (identical(fmt, "tibble")) {
    return(tibble::as_tibble(utils::read.csv(text = txt, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)))
  }
  txt
}

#' @rdname cohort_presets
#' @export
audit_cluster_markers <- function(
    data,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE,
    as_tibble = TRUE) {
  job <- submit_cohort_job(
    workflow = "marker_audit",
    data = data,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    retention_ttl = retention_ttl,
    passphrase = passphrase
  )
  done <- wait_cohort_job(job$job_id, passphrase = passphrase, shred_after_fetch = shred_after_fetch)
  res <- done$result %||% list()
  if (!isTRUE(as_tibble)) return(res)
  tbl <- .as_genular_tbl(.rows_to_tibble(res$audited_markers %||% list()), res, endpoint = "/api/v1/csi2/jobs")
  attr(tbl, "genular_cluster_summaries") <- .rows_to_tibble(res$cluster_summaries %||% list())
  attr(tbl, "genular_job_id") <- job$job_id
  tbl
}

#' @rdname cohort_presets
#' @export
annotate_clusters_csi <- function(
    data,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE,
    as_tibble = TRUE) {
  job <- submit_cohort_job(
    workflow = "cluster_annotator",
    data = data,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    retention_ttl = retention_ttl,
    passphrase = passphrase
  )
  done <- wait_cohort_job(job$job_id, passphrase = passphrase, shred_after_fetch = shred_after_fetch)
  res <- done$result %||% list()
  if (!isTRUE(as_tibble)) return(res)
  tbl <- .as_genular_tbl(.rows_to_tibble(res$cluster_annotations %||% list()), res, endpoint = "/api/v1/csi2/jobs")
  attr(tbl, "genular_mapping_snippets") <- res$mapping_snippets
  attr(tbl, "genular_job_id") <- job$job_id
  tbl
}

#' @rdname cohort_presets
#' @export
score_cohort_csi <- function(
    data,
    context = "overall",
    baseline = "primary",
    gene_set = "all",
    donor_col = "donor_id",
    cluster_col = "cluster",
    cluster_cell_map = NULL,
    retention_ttl = "24h",
    passphrase = NULL,
    shred_after_fetch = FALSE,
    as_tibble = TRUE) {
  job <- submit_cohort_job(
    workflow = "cohort_csi_scorer",
    data = data,
    context = context,
    baseline = baseline,
    gene_set = gene_set,
    donor_col = donor_col,
    cluster_col = cluster_col,
    cluster_cell_map = cluster_cell_map,
    retention_ttl = retention_ttl,
    passphrase = passphrase
  )
  done <- wait_cohort_job(job$job_id, passphrase = passphrase, shred_after_fetch = shred_after_fetch)
  res <- done$result %||% list()
  if (!isTRUE(as_tibble)) return(res)
  tbl <- .as_genular_tbl(.rows_to_tibble(res$comparisons %||% list()), res, endpoint = "/api/v1/csi2/jobs")
  attr(tbl, "genular_cluster_summaries") <- .rows_to_tibble(res$cluster_summaries %||% list())
  attr(tbl, "genular_job_id") <- job$job_id
  tbl
}
