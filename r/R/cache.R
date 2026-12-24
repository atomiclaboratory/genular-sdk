.get_cache_dir <- function() {
  env_dir <- trimws(Sys.getenv("GENULAR_CACHE_DIR", unset = ""))
  if (nzchar(env_dir)) {
    return(path.expand(env_dir))
  }
  tools::R_user_dir("genular", which = "cache")
}

.is_cache_enabled <- function() {
  env_flag <- tolower(trimws(Sys.getenv("GENULAR_ENABLE_CACHE", unset = "")))
  if (env_flag %in% c("0", "false", "no", "off")) {
    return(FALSE)
  }
  isTRUE(.genular_env$enable_cache)
}

.fnv1a_hex_pair <- function(text) {
  bytes <- as.integer(charToRaw(as.character(text)))
  h1 <- 2166136261
  h2 <- 16777619
  for (b in bytes) {
    h1 <- (bitwXor(as.integer(h1 %% 2147483647), b) * 16777619) %% 2147483647
    h2 <- (bitwXor(as.integer(h2 %% 2147483647), b + 31L) * 65599) %% 2147483647
  }
  sprintf("%08x%08x", as.integer(h1), as.integer(h2))
}

.cache_auth_scope <- function(api_key = genular_api_key()) {
  k <- trimws(as.character(api_key %||% "")[1])
  if (!nzchar(k)) {
    return("anon")
  }
  paste0("key:", .fnv1a_hex_pair(k))
}

.make_cache_hash <- function(base_url, method, path, query, body, release_tag, auth_scope = "anon") {
  payload <- jsonlite::toJSON(
    list(
      u = base_url,
      m = toupper(method),
      p = path,
      q = query %||% list(),
      b = body %||% list(),
      r = release_tag %||% "active",
      a = auth_scope %||% "anon"
    ),
    auto_unbox = TRUE,
    null = "null"
  )
  # Deterministic FNV-1a 64-bit pair hash in pure R (no extra C dependency needed)
  sprintf("gn_%s_%d", .fnv1a_hex_pair(payload), nchar(as.character(payload), type = "bytes"))
}

.cache_file_path <- function(key) {
  file.path(.get_cache_dir(), paste0(key, ".rds"))
}

.cache_get <- function(key) {
  p <- .cache_file_path(key)
  if (!file.exists(p)) {
    return(NULL)
  }
  entry <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(entry) || !is.list(entry)) {
    return(NULL)
  }
  if (!is.null(entry$expires_at) && as.numeric(Sys.time()) > as.numeric(entry$expires_at)) {
    unlink(p, force = TRUE)
    return(NULL)
  }
  entry$data
}

.cache_set <- function(key, data, ttl = .genular_env$cache_ttl) {
  if (is.null(ttl) || ttl <= 0) {
    return(invisible(NULL))
  }
  cdir <- .get_cache_dir()
  if (!dir.exists(cdir)) {
    dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  }
  p <- .cache_file_path(key)
  tryCatch(
    saveRDS(
      list(
        expires_at = as.numeric(Sys.time()) + as.numeric(ttl),
        release_tag = .genular_env$release_tag,
        data = data
      ),
      file = p
    ),
    error = function(e) NULL
  )
  invisible(NULL)
}

#' Inspect or Clear the Release-Bound Local Genular Cache
#'
#' `genular_cache_info()` reports the cache directory path, number of cached
#' RDS entries, and disk footprint. `genular_cache_clear()` removes all cached
#' responses.
#'
#' @return `genular_cache_info()` returns a one-row [tibble::tibble()];
#'   `genular_cache_clear()` returns the integer count of deleted files.
#' @examples
#' genular_cache_info()
#' @export
genular_cache_info <- function() {
  cdir <- .get_cache_dir()
  files <- if (dir.exists(cdir)) list.files(cdir, pattern = "\\.rds$", full.names = TRUE) else character()
  sz <- if (length(files) > 0L) sum(file.info(files)$size, na.rm = TRUE) else 0
  tibble::tibble(
    cache_dir = cdir,
    enabled = .is_cache_enabled(),
    entries = length(files),
    size_bytes = as.numeric(sz)
  )
}

#' @rdname genular_cache_info
#' @export
genular_cache_clear <- function() {
  cdir <- .get_cache_dir()
  files <- if (dir.exists(cdir)) list.files(cdir, pattern = "\\.rds$", full.names = TRUE) else character()
  if (length(files) > 0L) {
    unlink(files, force = TRUE)
  }
  invisible(length(files))
}
