.genular_user_agent <- function() {
  ver <- tryCatch(as.character(utils::packageVersion("genular")), error = function(e) "2.3.0")
  r_minor <- sub("\\..*$", "", as.character(R.version$minor))
  r_ver <- paste0(R.version$major, ".", r_minor)
  os_name <- tryCatch(
    {
      sn <- unname(Sys.info()[["sysname"]])
      if (is.character(sn) && length(sn) == 1L && nzchar(trimws(sn))) trimws(sn) else "Unknown"
    },
    error = function(e) "Unknown"
  )
  sprintf("genular-r/%s (R/%s; %s; +https://genular.atomic-lab.org)", ver, r_ver, os_name)
}

.cacheable_post_prefixes <- c(
  "/api/v1/gene/search",
  "/api/v1/gene/contexts",
  "/api/v1/genes/",
  "/api/v1/phenotypes/",
  "/api/v1/ecosystem/",
  "/api/v1/csi2/archival-lookup",
  "/api/v1/cells/search",
  "/api/v1/cells/suggest",
  "/api/v1/cells/contexts",
  "/api/v1/cells/getTopBottomGenes",
  "/api/v1/cells/getTopBottomGenesSymbol",
  "/api/v1/cells/anchorGenes",
  "/api/v1/cell/",
  "/api/v1/cell-address/compile",
  "/api/v1/cell-address/organ-drilldown",
  "/api/v1/cell-address/verify-single-cell",
  "/api/v1/cell-forge/validate-genes",
  "/api/v1/cell-forge/analyze",
  "/api/v1/cell-forge/compare",
  "/api/v1/cell-forge/compare-cells",
  "/api/v1/cell-forge/cell-plasticity",
  "/api/v1/cell-forge/query-by-annotation",
  "/api/v1/cell-forge/pathway-analysis",
  "/api/v1/cell-forge/pathway-profile-from-state",
  "/api/v1/cell-forge/compare-pathway-profiles",
  "/api/v1/cell-forge/enhance-pathway-comparison",
  "/api/v1/cell-forge/gsea-details",
  "/api/v1/cell-forge/trajectory",
  "/api/v1/cell-forge/trajectory-heatmap",
  "/api/v1/disease/",
  "/api/v1/pathways/",
  "/api/v1/tissue/",
  "/api/v1/tissues/",
  "/api/v1/expression/dotplot",
  "/api/v1/proteome/",
  "/api/v1/modulation/restore",
  "/api/v1/drug/",
  "/api/v1/network/contextual",
  "/api/v1/motifs/cooccurrence",
  "/api/v1/pfam/cooccurrence"
)

.is_endpoint_cacheable <- function(method, path) {
  m <- toupper(method)
  if (m == "GET") {
    return(!grepl("(validate_key|/quota|/csi2/jobs)", path))
  }
  if (m == "POST") {
    return(any(startsWith(path, .cacheable_post_prefixes)))
  }
  FALSE
}

.maybe_pace_rate_limit <- function() {
  if (!isTRUE(.genular_env$auto_pace)) {
    return(invisible(NULL))
  }
  rem <- .genular_env$rate_remaining
  rst <- .genular_env$rate_reset
  if (!is.na(rem) && !is.na(rst) && rem <= 1L) {
    wait_s <- max(0, min(5, rst - as.numeric(Sys.time()) + 0.15))
    if (wait_s > 0) {
      Sys.sleep(wait_s)
    }
  }
  invisible(NULL)
}

.record_rate_headers <- function(resp) {
  rem <- httr2::resp_header(resp, "X-RateLimit-Remaining")
  rst <- httr2::resp_header(resp, "X-RateLimit-Reset")
  if (!is.null(rem) && grepl("^[0-9]+$", rem)) {
    .genular_env$rate_remaining <- as.integer(rem)
  }
  if (!is.null(rst) && grepl("^[0-9]+$", rst)) {
    .genular_env$rate_reset <- as.numeric(rst)
  }
  invisible(NULL)
}

.abort_for_http_error <- function(resp, path) {
  status <- httr2::resp_status(resp)
  parsed <- tryCatch(
    httr2::resp_body_json(resp, simplifyVector = FALSE),
    error = function(e) list()
  )
  msg <- parsed$message %||% parsed$error %||% tryCatch(substr(httr2::resp_body_string(resp), 1L, 300L), error = function(e) paste("HTTP", status))
  msg <- as.character(msg)[1]

  if (status %in% c(401L, 403L)) {
    reason <- parsed$reason %||% NULL
    reason_tag <- if (!is.null(reason) && nzchar(as.character(reason)[1])) sprintf(" [reason=%s]", as.character(reason)[1]) else ""
    rlang::abort(
      sprintf(
        "[%d]%s %s (Configure your key with `genular_auth(api_key = ...)`, set `GENULAR_API_KEY`, or register at https://genular.atomic-lab.org/register?src=r-sdk).",
        status,
        reason_tag,
        msg
      ),
      class = c("genular_auth_error", "genular_error"),
      status_code = status,
      endpoint = path,
      reason = reason,
      payload = parsed
    )
  }
  if (status == 404L) {
    rlang::abort(
      sprintf("[404] %s (%s)", msg, path),
      class = c("genular_not_found_error", "genular_error"),
      status_code = 404L,
      endpoint = path
    )
  }
  if (status %in% c(400L, 422L)) {
    rlang::abort(
      sprintf("[%d] %s (%s)", status, msg, path),
      class = c("genular_validation_error", "genular_error"),
      status_code = status,
      endpoint = path
    )
  }
  if (status == 429L) {
    is_quota <- identical(parsed$status, "quota_exceeded") ||
      identical(parsed$error, "Daily Compute Quota Exceeded") ||
      identical(parsed$error, "Concurrent Job Cap Reached")
    cls <- if (is_quota) "genular_quota_error" else "genular_rate_limit_error"
    rlang::abort(
      sprintf("[429] %s", msg),
      class = c(cls, "genular_error"),
      status_code = 429L,
      endpoint = path
    )
  }
  rlang::abort(
    sprintf("[%d] Genular API error on %s: %s", status, path, msg),
    class = c("genular_server_error", "genular_error"),
    status_code = status,
    endpoint = path
  )
}

.genular_request_raw <- function(
    method,
    path,
    query = NULL,
    body = NULL,
    multipart = NULL,
    headers = NULL) {
  .maybe_pace_rate_limit()
  url <- paste0(genular_base_url(), path)
  req <- httr2::request(url)
  req <- httr2::req_method(req, toupper(method))
  req <- httr2::req_user_agent(req, .genular_user_agent())
  req <- httr2::req_timeout(req, .genular_env$timeout)
  req <- httr2::req_error(req, is_error = function(resp) FALSE)

  api_key <- genular_api_key()
  if (!is.null(api_key) && nzchar(api_key)) {
    req <- httr2::req_headers(req, `X-API-Key` = api_key)
  }
  if (!is.null(headers) && length(headers) > 0L) {
    req <- do.call(httr2::req_headers, c(list(.req = req), headers))
  }
  if (!is.null(query) && length(query) > 0L) {
    query_clean <- Filter(Negate(is.null), query)
    if (length(query_clean) > 0L) {
      req <- do.call(httr2::req_url_query, c(list(.req = req), query_clean))
    }
  }
  if (!is.null(multipart)) {
    req <- do.call(httr2::req_body_multipart, c(list(.req = req), multipart))
  } else if (!is.null(body)) {
    req <- httr2::req_body_json(req, body, auto_unbox = TRUE, null = "null")
  }

  if (.genular_env$max_retries > 0L) {
    req <- httr2::req_retry(
      req,
      max_tries = .genular_env$max_retries + 1L,
      is_transient = function(resp) {
        st <- httr2::resp_status(resp)
        if (st %in% c(502L, 503L, 504L)) {
          return(TRUE)
        }
        if (st == 429L) {
          parsed <- tryCatch(httr2::resp_body_json(resp, simplifyVector = FALSE), error = function(e) list())
          return(!identical(parsed$status, "quota_exceeded"))
        }
        FALSE
      }
    )
  }

  resp <- tryCatch(
    httr2::req_perform(req),
    error = function(e) {
      rlang::abort(
        sprintf(
          "Unable to reach the Genular API at %s (%s). Verify network connectivity or retry later.",
          url,
          conditionMessage(e)
        ),
        class = c("genular_connection_error", "genular_error"),
        endpoint = path,
        parent = e
      )
    }
  )
  .record_rate_headers(resp)
  if (httr2::resp_status(resp) >= 400L) {
    .abort_for_http_error(resp, path)
  }
  resp
}

.genular_request <- function(
    method,
    path,
    query = NULL,
    body = NULL,
    multipart = NULL,
    headers = NULL,
    use_cache = TRUE) {
  can_cache <- isTRUE(use_cache) &&
    .is_cache_enabled() &&
    is.null(multipart) &&
    .is_endpoint_cacheable(method, path) &&
    !identical(as.character(query$noCache %||% "0"), "1")

  cache_key <- NULL
  if (can_cache) {
    cache_key <- .make_cache_hash(
      base_url = genular_base_url(),
      method = method,
      path = path,
      query = query,
      body = body,
      release_tag = .genular_env$release_tag,
      auth_scope = .cache_auth_scope()
    )
    cached <- .cache_get(cache_key)
    if (!is.null(cached)) {
      return(cached)
    }
  }

  resp <- .genular_request_raw(
    method = method,
    path = path,
    query = query,
    body = body,
    multipart = multipart,
    headers = headers
  )
  parsed <- tryCatch(
    httr2::resp_body_json(resp, simplifyVector = FALSE),
    error = function(e) {
      rlang::abort(
        sprintf(
          "Genular API returned a non-JSON response for %s (%s).",
          path,
          conditionMessage(e)
        ),
        class = c("genular_server_error", "genular_error"),
        endpoint = path,
        parent = e
      )
    }
  )

  # Observe active release tag for release-bound cache invalidation
  prov <- .extract_provenance(parsed)
  if (!is.null(prov$release_id)) {
    .genular_env$release_tag <- paste0(prov$release_id, ":", prov$derived_generation_id %||% "")
  }

  if (can_cache && !is.null(cache_key)) {
    .cache_set(cache_key, parsed)
  }
  parsed
}

.rows_to_tibble <- function(rows) {
  if (is.null(rows) || length(rows) == 0L) {
    return(tibble::tibble())
  }
  # Convert list-of-named-lists cleanly into a flat tibble (preserving atomic columns, dropping nested lists unless scalar)
  all_keys <- unique(unlist(lapply(rows, names), use.names = FALSE))
  if (length(all_keys) == 0L) {
    return(tibble::tibble())
  }
  cols <- list()
  for (k in all_keys) {
    vals <- lapply(rows, function(r) r[[k]])
    is_nested <- any(vapply(vals, function(v) is.list(v) && length(v) > 0L, logical(1)))
    if (is_nested) {
      # Keep atomic lists of strings collapsed as comma-separated if simple, else list-column
      all_atomic_vec <- all(vapply(vals, function(v) {
        is.null(v) || (is.list(v) && all(vapply(v, function(el) !is.list(el) && length(el) <= 1L, logical(1))))
      }, logical(1)))
      if (all_atomic_vec) {
        cols[[k]] <- vapply(vals, function(v) {
          if (is.null(v) || length(v) == 0L) NA_character_ else paste(unlist(v), collapse = ", ")
        }, character(1))
      } else {
        cols[[k]] <- vals
      }
    } else {
      unlisted <- lapply(vals, function(v) if (is.null(v) || length(v) == 0L) NA else v[[1]])
      if (all(vapply(unlisted, function(v) is.na(v) || is.logical(v), logical(1)))) {
        cols[[k]] <- vapply(unlisted, as.logical, logical(1))
      } else if (all(vapply(unlisted, function(v) is.na(v) || is.numeric(v), logical(1)))) {
        cols[[k]] <- vapply(unlisted, as.numeric, numeric(1))
      } else {
        cols[[k]] <- vapply(unlisted, as.character, character(1))
      }
    }
  }
  tibble::as_tibble(cols)
}
