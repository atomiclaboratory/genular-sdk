## Resubmission

This is a resubmission of `genular` (v2.3.0), which was previously archived on
CRAN on 2024-12-04 (`v1.0.1`) due to an Internet access policy issue.

In this complete `v2.3.0` rewrite, all Internet-access requirements have been
addressed systematically:

* All HTTP requests use `httr2` with explicit timeouts (`timeout = 60` default),
  bounded transient retry limits, and `tryCatch()` wrappers so unreachable
  servers, DNS/TLS errors, timeouts, or non-JSON gateway responses fail
  gracefully with informative `genular_connection_error` /
  `genular_server_error` conditions rather than unhandled crashes.
* No network requests are ever performed during `R CMD build` or
  `R CMD check`:
  * All live API tests are explicitly gated with
    `skip_if_not(nzchar(Sys.getenv("GENULAR_API_KEY")))` /
    `skip_if(!nzchar(Sys.getenv("GENULAR_LIVE_BASE_URL")))`.
  * Offline unit tests verify identifier normalization, credential redaction,
    cache key isolation (inside `tempdir()` only), input validation, local
    pseudobulk summarization, and graceful offline error handling.
  * All remote API examples are wrapped in `\dontrun{}` (requiring a user API
    key), and all remote vignette chunks use `eval=FALSE`.
* Local disk caching defaults to `tools::R_user_dir("genular", which = "cache")`
  and is never written to during `R CMD check`. `~/.Renviron` is never modified
  unless a user explicitly passes `persist_renviron = TRUE` to `genular_auth()`.

## Test environments

* Local Debian GNU/Linux 13 (trixie), R 4.5.0
* GitHub Actions (`ubuntu-latest`, `macos-latest`), R release

## R CMD check results

0 errors | 0 warnings | 1 note

* The single NOTE is the expected `New submission` / `Package was archived on
  CRAN` incoming feasibility note for this resubmission.

## Downstream dependencies

There are currently no downstream dependencies for this package.
