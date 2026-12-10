# -------------------------------------------------------------------------
# bioeviR: helpers internos compartidos
# -------------------------------------------------------------------------
# Estas funciones no se exportan. Son infraestructura usada por todos
# los módulos. Siguen la convención de prefijo punto: .evi_*
# -------------------------------------------------------------------------

#' Safe API call with retry and gene context
#'
#' Wraps an expression in tryCatch. On error, emits a cli warning that
#' identifies the failing gene (if provided) and returns NULL.
#'
#' @noRd
.evi_safe_call <- function(expr, gene = NULL, silent = FALSE,
                            call = rlang::caller_env()) {
  tryCatch(
    expr,
    error = function(e) {
      if (!silent) {
        if (!is.null(gene)) {
          cli::cli_warn(
            "Error processing {.val {gene}}: {conditionMessage(e)}",
            call = call
          )
        } else {
          cli::cli_warn(
            "API call failed: {conditionMessage(e)}",
            call = call
          )
        }
      }
      NULL
    }
  )
}

#' Connect to the Ensembl BioMart "genes" mart
#'
#' Ensembl moved its main site to a new platform and froze BioMart in the
#' June 2026 archive: www.ensembl.org redirects BioMart GET requests there
#' but answers the POST requests that `biomaRt::getBM()` sends with
#' HTTP 405. Two things are needed to reach the archive with biomaRt 2.68:
#'
#' 1. Pass `host` explicitly (the `ensembl_host` option). Without it,
#'    `useEnsembl()` also falls back to the asia and useast mirrors, which
#'    no longer exist.
#' 2. Point the Mart back at that host afterwards. The archive's registry
#'    still names www.ensembl.org, so `useEnsembl()` stores that host in the
#'    Mart and every query would go to www and get the 405.
#'
#' @param dataset Character. BioMart dataset, e.g. `"hsapiens_gene_ensembl"`.
#' @return A `Mart` object. Aborts with an informative error if the
#'   connection fails.
#' @noRd
.evi_ensembl_mart <- function(dataset, call = rlang::caller_env()) {
  host <- evi_get_option("ensembl_host")
  mart <- .evi_safe_call(
    biomaRt::useEnsembl(biomart = "genes", dataset = dataset, host = host),
    call = call
  )
  if (is.null(mart)) {
    cli::cli_abort(
      c("Could not connect to Ensembl BioMart at {.url {host}}.",
        "i" = "Try again later, or set another BioMart host with
               {.code evi_set_options(ensembl_host = ...)}."),
      call = call
    )
  }
  mart@host <- .evi_martservice_url(host)
  mart
}

#' Build the BioMart martservice URL for a host
#'
#' Same form biomaRt stores in `Mart@host`, e.g.
#' `"https://jun2026.archive.ensembl.org:443/biomart/martservice"`.
#'
#' @param host Character. Scheme and host name, with or without a port or a
#'   trailing slash.
#' @noRd
.evi_martservice_url <- function(host) {
  host <- sub("/+$", "", host)
  if (!grepl("^https?://", host)) host <- paste0("https://", host)
  if (!grepl(":[0-9]+$", host)) {
    port <- if (startsWith(host, "https://")) "443" else "80"
    host <- paste0(host, ":", port)
  }
  paste0(host, "/biomart/martservice")
}

#' Batch a vector into chunks of at most n elements
#' @noRd
.evi_batch <- function(x, n = 20L) {
  split(x, ceiling(seq_along(x) / n))
}

#' Check that required packages are installed
#'
#' @param pkgs Character vector of package names.
#' @param source Character. One of `"CRAN"` or `"Bioconductor"`.
#' @noRd
.evi_check_deps <- function(pkgs,
                             source = "Bioconductor",
                             call   = rlang::caller_env()) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0) return(invisible(TRUE))

  install_hint <- if (source == "Bioconductor") {
    paste0('BiocManager::install(c(',
           paste0('"', missing, '"', collapse = ', '), '))')
  } else {
    paste0('install.packages(c(',
           paste0('"', missing, '"', collapse = ', '), '))')
  }

  cli::cli_abort(
    c(
      "Required packages are not installed:",
      "i" = paste(missing, collapse = ", "),
      "i" = paste0("Install with: ", install_hint)
    ),
    call = call
  )
}

#' Normalize edge weights to `[0, 1]`
#' @noRd
.evi_normalize <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (rng[1] == rng[2]) return(rep(1, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

#' Sanitize a string for use as a GML attribute name
#' @noRd
.evi_clean_attr_name <- function(nm) {
  nm <- gsub("[^a-zA-Z0-9_]", "_", nm)
  nm <- gsub("^([0-9])", "a_\\1", nm)
  nm
}

#' Sanitize attribute vector for GML compatibility
#' @noRd
.evi_clean_attr_value <- function(x) {
  if (is.logical(x))   return(as.integer(x))
  if (is.factor(x))    return(as.character(x))
  if (is.character(x)) { x[is.na(x)] <- "";  return(x) }
  if (is.numeric(x))   { x[is.na(x)] <- 0;   return(x) }
  if (is.integer(x))   { x[is.na(x)] <- 0L;  return(x) }
  as.character(x)
}

#' Get cache directory, creating it if needed
#' @noRd
.evi_cache_dir <- function() {
  d <- .evi_opt("cache_dir")
  if (is.null(d)) return(NULL)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  d
}

#' Simple disk cache: read or compute and store
#'
#' If cache is enabled and a cached file exists, reads it.
#' Otherwise evaluates `expr`, writes the result, and returns it.
#'
#' @param key Character. Cache key (used as filename).
#' @param expr Expression to evaluate on cache miss.
#' @noRd
.evi_cache <- function(key, expr) {
  if (!isTRUE(.evi_opt("cache_enabled", TRUE))) {
    return(force(expr))
  }
  d <- .evi_cache_dir()
  if (is.null(d)) return(force(expr))

  path <- file.path(d, paste0(key, ".rds"))
  if (file.exists(path)) {
    cli::cli_inform("  [cache hit] {key}")
    return(readRDS(path))
  }
  result <- force(expr)
  if (!is.null(result)) saveRDS(result, path)
  result
}

#' Clear all cached results
#'
#' Deletes every `.rds` file in the cache directory set with
#' [evi_set_options()]. Does nothing if no cache directory is configured
#' or the cache is already empty.
#'
#' @return `NULL`, invisibly. Called for its side effect of deleting the
#'   cached files.
#' @export
#' @examples
#' evi_cache_clear()
evi_cache_clear <- function() {
  d <- .evi_cache_dir()
  if (is.null(d) || !dir.exists(d)) {
    cli::cli_inform("No cache directory configured.")
    return(invisible(NULL))
  }
  files <- list.files(d, pattern = "\\.rds$", full.names = TRUE)
  if (length(files) == 0) {
    cli::cli_inform("Cache is already empty.")
    return(invisible(NULL))
  }
  file.remove(files)
  cli::cli_inform("Removed {length(files)} cached file{?s} from {.path {d}}.")
  invisible(NULL)
}
