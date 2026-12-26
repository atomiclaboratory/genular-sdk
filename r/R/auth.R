#' Mask an API Key for Safe Display
#'
#' Returns a redacted string representation of a Genular API key so secret
#' credentials never leak into console logs, vignettes, or error tracebacks.
#'
#' @param api_key Character scalar or `NULL`.
#' @return A redacted character scalar (e.g. `"39c32d...f582"` or `"<unset>"`).
#' @examples
#' genular_mask_key("abcdef0123456789abcdef0123456789")
#' @export
genular_mask_key <- function(api_key = NULL) {
  if (is.null(api_key) || !nzchar(trimws(as.character(api_key)[1]))) {
    return("<unset>")
  }
  k <- trimws(as.character(api_key)[1])
  if (nchar(k) <= 10L) {
    return("***")
  }
  paste0(substr(k, 1L, 6L), "...", substr(k, nchar(k) - 3L, nchar(k)))
}

#' Configure Genular Authentication and Session Options
#'
#' Configures the API key (`GENULAR_API_KEY`), base URL (`GENULAR_BASE_URL`),
#' timeout, retry budget, and release-bound local disk cache for the active R
#' session. Register at <https://genular.atomic-lab.org/register?src=r-sdk> to obtain a
#' personal API key.
#'
#' @param api_key Optional character string containing your Genular API key. If
#'   `NULL`, falls back to `Sys.getenv("GENULAR_API_KEY")`.
#' @param base_url Optional custom Genular API base URL (defaults to
#'   `"https://genular.atomic-lab.org"` or `Sys.getenv("GENULAR_BASE_URL")`).
#' @param timeout Numeric request timeout in seconds (default `60`).
#' @param max_retries Integer maximum automatic retries on transient HTTP
#'   `429`/`502`/`503`/`504` responses (default `3L`).
#' @param enable_cache Logical; enable release-bound local RDS response caching
#'   (default `TRUE`).
#' @param cache_ttl Numeric cache time-to-live in seconds (default `3600`).
#' @param persist_renviron Logical; if `TRUE` and `api_key` is provided, writes
#'   or updates `GENULAR_API_KEY` inside `~/.Renviron` (`0600` permissions).
#' @return Invisibly returns a named list summarizing active configuration
#'   (with `api_key` redacted).
#' @examples
#' \dontrun{
#' genular_auth(api_key = Sys.getenv("GENULAR_API_KEY"))
#' genular_whoami()
#' }
#' @export
genular_auth <- function(
    api_key = NULL,
    base_url = NULL,
    timeout = NULL,
    max_retries = NULL,
    enable_cache = NULL,
    cache_ttl = NULL,
    persist_renviron = FALSE) {
  if (!is.null(api_key)) {
    clean_key <- trimws(as.character(api_key)[1])
    .genular_env$api_key <- if (nzchar(clean_key)) clean_key else NULL
    if (isTRUE(persist_renviron) && nzchar(clean_key)) {
      .persist_key_to_renviron(clean_key)
    }
  }
  if (!is.null(base_url)) {
    u <- sub("/+$", "", trimws(as.character(base_url)[1]))
    .genular_env$base_url <- if (nzchar(u)) u else NULL
  }
  if (!is.null(timeout)) {
    .genular_env$timeout <- max(1, as.numeric(timeout)[1])
  }
  if (!is.null(max_retries)) {
    .genular_env$max_retries <- max(0L, as.integer(max_retries)[1])
  }
  if (!is.null(enable_cache)) {
    .genular_env$enable_cache <- isTRUE(enable_cache)
  }
  if (!is.null(cache_ttl)) {
    .genular_env$cache_ttl <- max(0, as.numeric(cache_ttl)[1])
  }

  invisible(list(
    base_url = genular_base_url(),
    api_key_masked = genular_mask_key(genular_api_key()),
    timeout = .genular_env$timeout,
    max_retries = .genular_env$max_retries,
    enable_cache = .is_cache_enabled()
  ))
}

.persist_key_to_renviron <- function(api_key) {
  renv_path <- path.expand("~/.Renviron")
  lines <- if (file.exists(renv_path)) readLines(renv_path, warn = FALSE) else character()
  idx <- grep("^\\s*GENULAR_API_KEY\\s*=", lines)
  entry <- sprintf("GENULAR_API_KEY=%s", api_key)
  if (length(idx) > 0L) {
    lines[idx[1]] <- entry
  } else {
    lines <- c(lines, entry)
  }
  writeLines(lines, renv_path)
  tryCatch(Sys.chmod(renv_path, mode = "0600"), error = function(e) NULL)
  invisible(renv_path)
}

#' Resolve Active Genular API Key and Base URL
#'
#' @return `genular_api_key()` returns the resolved API key string or `NULL`;
#'   `genular_base_url()` returns the active base URL without trailing slash.
#' @keywords internal
#' @export
genular_api_key <- function() {
  if (!is.null(.genular_env$api_key) && nzchar(.genular_env$api_key)) {
    return(.genular_env$api_key)
  }
  env_key <- trimws(Sys.getenv("GENULAR_API_KEY", unset = ""))
  if (nzchar(env_key)) {
    return(env_key)
  }
  NULL
}

#' @rdname genular_api_key
#' @export
genular_base_url <- function() {
  if (!is.null(.genular_env$base_url) && nzchar(.genular_env$base_url)) {
    return(.genular_env$base_url)
  }
  env_url <- sub("/+$", "", trimws(Sys.getenv("GENULAR_BASE_URL", unset = "")))
  if (nzchar(env_url)) {
    return(env_url)
  }
  "https://genular.atomic-lab.org"
}

#' Verify Active API Key and Inspect Tier Quotas
#'
#' Queries `GET /api/v1/validate_key` via the `X-API-Key` header and returns a
#' tibble with account status, tier (`low`/`medium`/`high`), `rate_limit`,
#' `page_limit`, `extra_credits`, and Target Search quota status.
#'
#' @param api_key Optional explicit API key to validate without modifying
#'   session defaults.
#' @return A one-row [tibble::tibble()] describing credential validity and tier
#'   quotas.
#' @examples
#' \dontrun{
#' genular_whoami()
#' }
#' @export
genular_whoami <- function(api_key = NULL) {
  key <- if (!is.null(api_key)) trimws(as.character(api_key)[1]) else genular_api_key()
  extra_hdrs <- if (!is.null(key) && nzchar(key)) list(`X-API-Key` = key) else list()
  data <- .genular_request(
    method = "GET",
    path = "/api/v1/validate_key",
    headers = extra_hdrs,
    use_cache = FALSE
  )
  valid <- isTRUE(data$valid)
  det <- if (is.list(data$details)) data$details else list()
  tibble::tibble(
    valid = valid,
    api_key_masked = genular_mask_key(key),
    name = as.character(det$name %||% ""),
    username = as.character(det$username %||% ""),
    organization = as.character(det$organization %||% ""),
    tier = as.character(det$tier %||% if (valid) "low" else "guest"),
    active = isTRUE(det$active),
    rate_limit = as.integer(det$rate_limit %||% 0L),
    rate_limit_period = as.integer(det$rate_limit_period %||% 60L),
    page_limit = as.integer(det$page_limit %||% 100L),
    extra_credits = as.integer(det$extra_credits %||% 0L)
  )
}
