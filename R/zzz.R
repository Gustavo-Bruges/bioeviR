# -------------------------------------------------------------------------
# bioeviR: package-level setup
# -------------------------------------------------------------------------

#' @keywords internal
"_PACKAGE"

# -------------------------------------------------------------------------
# Package options
# -------------------------------------------------------------------------

.bioeviR_default_options <- list(
  bioeviR.string_score  = 700L,    # STRING combined score threshold (0-1000)
  bioeviR.jaspar_score  = 85,      # JASPAR TFBS minimum relative score (%)
  bioeviR.pubmed_max    = 50L,     # Maximum PubMed abstracts per gene
  bioeviR.cache_dir     = NULL,    # Cache directory; NULL = in-memory only
  bioeviR.cache_enabled = TRUE,    # Enable memoisation cache
  bioeviR.verbose       = TRUE,    # Show progress messages
  bioeviR.species       = 9606L,   # NCBI taxonomy ID (default: Homo sapiens)
  # Ensembl BioMart host. Ensembl froze BioMart in the June 2026 archive;
  # www.ensembl.org no longer accepts BioMart queries. See .evi_ensembl_mart().
  bioeviR.ensembl_host  = "https://jun2026.archive.ensembl.org"
)

.onLoad <- function(libname, pkgname) {
  opts <- .bioeviR_default_options
  # Only set options that have not been set by the user already
  unset <- setdiff(names(opts), names(options()))
  if (length(unset) > 0) {
    do.call(options, opts[unset])
  }
  invisible()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "bioeviR ", utils::packageVersion("bioeviR"),
    " | Biological Evidence Integration for Gene Regulatory Networks\n",
    "Use evi_set_options() to configure defaults."
  )
}

# -------------------------------------------------------------------------
# Option accessors
# -------------------------------------------------------------------------

#' Get or set bioeviR package options
#'
#' `evi_set_options()` sets one or more package options for the current R
#' session. `evi_get_option()` retrieves a single option value.
#'
#' Available options:
#'
#' | Option | Default | Description |
#' |---|---|---|
#' | `string_score` | `700` | STRING combined score threshold |
#' | `jaspar_score` | `85` | JASPAR TFBS minimum relative score (%) |
#' | `pubmed_max` | `50` | Maximum PubMed abstracts per gene |
#' | `cache_dir` | `NULL` | Cache directory path (NULL = in-memory) |
#' | `cache_enabled` | `TRUE` | Enable function result caching |
#' | `verbose` | `TRUE` | Show progress messages |
#' | `species` | `9606` | NCBI taxonomy ID |
#' | `ensembl_host` | `"https://jun2026.archive.ensembl.org"` | Ensembl BioMart host. Ensembl froze BioMart in its June 2026 archive, which is the default |
#'
#' @param ... Named options to set (e.g., `string_score = 800`).
#' @return `evi_set_options()` returns `NULL` invisibly.
#' @export
#' @examples
#' evi_set_options(string_score = 800, verbose = FALSE)
#' evi_get_option("string_score")
evi_set_options <- function(...) {
  args  <- list(...)
  valid <- gsub("^bioeviR\\.", "", names(.bioeviR_default_options))

  unknown <- setdiff(names(args), valid)
  if (length(unknown) > 0) {
    cli::cli_warn("Unknown options ignored: {.val {unknown}}")
    args <- args[names(args) %in% valid]
  }

  if (length(args) == 0L) return(invisible(NULL))

  opts <- stats::setNames(
    args,
    paste0("bioeviR.", names(args))
  )
  do.call(options, opts)
  invisible(NULL)
}

#' @rdname evi_set_options
#' @param name Character. Option name without the `bioeviR.` prefix.
#' @export
evi_get_option <- function(name) {
  getOption(paste0("bioeviR.", name),
            default = .bioeviR_default_options[[paste0("bioeviR.", name)]])
}

#' @noRd
.evi_opt <- function(name, default = NULL) {
  getOption(paste0("bioeviR.", name), default = default)
}
