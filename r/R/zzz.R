#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"

.genular_env <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  .genular_env$api_key <- NULL
  .genular_env$base_url <- NULL
  .genular_env$timeout <- 60
  .genular_env$max_retries <- 3L
  .genular_env$enable_cache <- TRUE
  .genular_env$cache_ttl <- 3600
  .genular_env$auto_pace <- TRUE
  .genular_env$release_tag <- "active"
  .genular_env$rate_remaining <- NA_integer_
  .genular_env$rate_reset <- NA_real_
  .genular_env$gene_id_cache <- list()
  invisible(NULL)
}
