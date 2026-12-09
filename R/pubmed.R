# -------------------------------------------------------------------------
# bioeviR: módulo literatura
# PubMed abstract retrieval, gene co-occurrence, MeSH annotation
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Abstract retrieval
# -------------------------------------------------------------------------

#' Fetch PubMed abstracts for a gene list
#'
#' Queries PubMed for each gene symbol and retrieves titles and abstracts.
#' Optionally restricts the search with MeSH context terms. Results are
#' cached to disk when `evi_set_options(cache_enabled = TRUE, cache_dir =
#' "path")` is set, avoiding redundant NCBI API calls across sessions.
#'
#' The function fetches records in XML format (`retmode = "xml"`) and
#' extracts PubMed IDs, titles, and AbstractText nodes directly, which is
#' more robust than the plain-text `rettype = "abstract"` approach.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param max_results Integer. Maximum abstracts per gene. Default:
#'   `evi_get_option("pubmed_max")` (50).
#' @param mesh_terms Character vector. MeSH terms ANDed into each query.
#'   Example: `c("Inflammation", "NF-kappa B")`.
#' @param date_range Character vector of length 2. Optional date filter as
#'   `c("YYYY/MM/DD", "YYYY/MM/DD")` passed to `entrez_search` via
#'   `mindate`/`maxdate`. Default `NULL` (no filter).
#' @param verbose Logical. Show progress bar. Default:
#'   `evi_get_option("verbose")`.
#'
#' @return A [tibble::tibble()] with columns:
#'   \describe{
#'     \item{gene}{Gene symbol queried.}
#'     \item{pmid}{PubMed ID (character).}
#'     \item{title}{Article title.}
#'     \item{abstract}{Full abstract text. Empty string when unavailable.}
#'   }
#' @export
#'
#' @examples
#' \dontrun{
#' abs <- evi_pubmed_search(
#'   genes      = c("TNF", "IL6", "STAT3"),
#'   mesh_terms = "Inflammation"
#' )
#' }
evi_pubmed_search <- function(genes,
                               max_results = evi_get_option("pubmed_max"),
                               mesh_terms  = NULL,
                               date_range  = NULL,
                               verbose     = evi_get_option("verbose")) {
  genes <- .evi_validate_genes(genes)

  if (!is.null(date_range)) {
    if (length(date_range) != 2 || !is.character(date_range)) {
      cli::cli_abort(
        "{.arg date_range} must be a character vector of length 2: c('YYYY/MM/DD', 'YYYY/MM/DD')."
      )
    }
  }

  # The bar belongs to this frame, so the id must be passed explicitly:
  # updating from inside the map() callback cannot look it up by frame.
  pb <- NULL
  if (isTRUE(verbose)) {
    pb <- cli::cli_progress_bar(
      name  = "PubMed",
      total = length(genes),
      format = "{cli::pb_bar} {cli::pb_current}/{cli::pb_total} genes | ETA {cli::pb_eta}"
    )
  }

  results <- purrr::map_dfr(genes, function(gene) {
    if (!is.null(pb)) cli::cli_progress_update(id = pb)

    cache_key <- .evi_pubmed_cache_key(gene, mesh_terms, max_results, date_range)

    .evi_cache(cache_key, {
      .evi_fetch_one_gene(gene, max_results, mesh_terms, date_range)
    })
  })

  if (!is.null(pb)) cli::cli_progress_done(id = pb)

  if (is.null(results) || nrow(results) == 0) {
    cli::cli_warn("No abstracts found for the provided genes.")
    return(.empty_abstracts_tibble())
  }

  results
}

# -------------------------------------------------------------------------
# Co-occurrence matrix
# -------------------------------------------------------------------------

#' Compute gene co-occurrence matrix from PubMed abstracts
#'
#' Builds a symmetric square matrix where each cell counts how many
#' abstracts mention both genes simultaneously (word-boundary match,
#' case-insensitive). Optionally converts counts to Jaccard similarity.
#'
#' @param abstracts Tibble returned by [evi_pubmed_search()].
#' @param genes Character vector of gene symbols to track. If `NULL`,
#'   uses all unique values in `abstracts$gene`.
#' @param normalize Logical. If `TRUE`, returns Jaccard similarity
#'   (\eqn{|A \cap B| / |A \cup B|}{|A and B| / |A or B|}) instead of raw
#'   counts. Default `FALSE`.
#'
#' @return A named symmetric integer (or numeric, if normalized) matrix
#'   of dimensions `length(genes) x length(genes)`.
#' @export
#'
#' @examples
#' # Abstracts in the format returned by evi_pubmed_search()
#' abs <- tibble::tibble(
#'   gene     = c("TNF", "TNF", "IL6"),
#'   pmid     = c("101", "102", "103"),
#'   title    = c("Paper A", "Paper B", "Paper C"),
#'   abstract = c("TNF induces IL6 expression via NF-kB.",
#'                "TNF and STAT3 cooperate in inflammation.",
#'                "IL6 activates STAT3 signalling.")
#' )
#' mat <- evi_cooccurrence(abs, genes = c("TNF", "IL6", "STAT3"))
#' mat
#' evi_cooccurrence(abs, genes = c("TNF", "IL6", "STAT3"), normalize = TRUE)
evi_cooccurrence <- function(abstracts, genes = NULL, normalize = FALSE) {
  if (is.null(genes)) genes <- unique(abstracts$gene)
  genes <- .evi_validate_genes(genes)

  n   <- length(genes)
  mat <- matrix(0L, nrow = n, ncol = n, dimnames = list(genes, genes))

  # Pre-compile regex patterns once (word-boundary, case-insensitive)
  patterns <- stats::setNames(
    paste0("(?i)\\b", genes, "\\b"),
    genes
  )

  unique_pmids <- unique(abstracts$pmid)

  for (pmid_i in unique_pmids) {
    text <- paste(
      abstracts$abstract[abstracts$pmid == pmid_i],
      collapse = " "
    )
    # Vectorized detection across all genes
    present <- genes[vapply(
      patterns,
      function(p) grepl(p, text, perl = TRUE),
      logical(1)
    )]
    if (length(present) < 2L) next

    pairs       <- utils::combn(present, 2L)
    idx_from    <- match(pairs[1L, ], genes)
    idx_to      <- match(pairs[2L, ], genes)
    # Update both triangles with a single vectorized assignment
    for (k in seq_len(ncol(pairs))) {
      mat[idx_from[k], idx_to[k]] <- mat[idx_from[k], idx_to[k]] + 1L
      mat[idx_to[k], idx_from[k]] <- mat[idx_to[k], idx_from[k]] + 1L
    }
  }

  if (normalize) {
    mat <- .evi_jaccard(mat)
  }

  mat
}

#' Convert co-occurrence matrix to an edge tibble
#'
#' Extracts the upper triangle of a co-occurrence matrix and returns
#' gene pairs with their co-occurrence weight.
#'
#' @param cooc_mat Matrix returned by [evi_cooccurrence()].
#' @param min_cooc Numeric. Minimum co-occurrence value to include a pair.
#'   Default 1.
#'
#' @return A [tibble::tibble()] with columns `from`, `to`, `weight`.
#' @export
#'
#' @examples
#' demo  <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                              package = "bioeviR"))
#' edges <- evi_cooc_to_edges(demo$cooc, min_cooc = 20)
#' head(edges[order(-edges$weight), ])
evi_cooc_to_edges <- function(cooc_mat, min_cooc = 1) {
  genes <- rownames(cooc_mat)
  n     <- length(genes)

  if (n < 2L) {
    return(tibble::tibble(from = character(), to = character(),
                          weight = numeric()))
  }

  # Extract upper triangle indices vectorially
  idx   <- which(upper.tri(cooc_mat) & cooc_mat >= min_cooc, arr.ind = TRUE)

  if (nrow(idx) == 0L) {
    return(tibble::tibble(from = character(), to = character(),
                          weight = numeric()))
  }

  tibble::tibble(
    from   = genes[idx[, 1L]],
    to     = genes[idx[, 2L]],
    weight = cooc_mat[idx]
  )
}

# -------------------------------------------------------------------------
# MeSH annotation via NCBI Gene
# -------------------------------------------------------------------------

#' Fetch MeSH terms associated with genes via NCBI Gene
#'
#' Queries the NCBI Gene database for each gene symbol and extracts
#' associated aliases and designations that function as MeSH-adjacent
#' annotations. Results are cached when the cache is enabled.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param organism Character. Scientific name for the organism filter.
#'   Default `"Homo sapiens"`.
#'
#' @return A [tibble::tibble()] with columns `gene` and `mesh_term`.
#' @export
#'
#' @examples
#' \dontrun{
#' mesh <- evi_mesh_terms(c("TNF", "IL6", "STAT3"))
#' }
evi_mesh_terms <- function(genes, organism = "Homo sapiens") {
  genes <- .evi_validate_genes(genes)

  # The bar belongs to this frame, so the id must be passed explicitly:
  # updating from inside the map() callback cannot look it up by frame.
  pb <- cli::cli_progress_bar(
    name  = "MeSH (NCBI Gene)",
    total = length(genes)
  )

  results <- purrr::map_dfr(genes, function(g) {
    cli::cli_progress_update(id = pb)

    cache_key <- paste0("mesh_", tolower(g), "_", gsub(" ", "_", organism))

    .evi_cache(cache_key, {
      query  <- paste0(g, "[Gene Name] AND ", organism, "[Organism]")
      search <- .evi_safe_call(
        rentrez::entrez_search(db = "gene", term = query, retmax = 1L),
        gene = g
      )
      if (is.null(search) || length(search$ids) == 0L) return(NULL)

      smry <- .evi_safe_call(
        rentrez::entrez_summary(db = "gene", id = search$ids[[1L]]),
        gene = g
      )
      if (is.null(smry)) return(NULL)

      aliases <- tryCatch(smry$otheraliases,      error = function(e) "")
      desig   <- tryCatch(smry$otherdesignations, error = function(e) "")
      terms   <- unique(trimws(unlist(strsplit(c(aliases, desig), "[|,;]"))))
      terms   <- terms[nzchar(terms)]

      if (length(terms) == 0L) return(NULL)
      tibble::tibble(gene = g, mesh_term = terms)
    })
  })

  cli::cli_progress_done(id = pb)
  if (is.null(results)) return(tibble::tibble(gene = character(),
                                               mesh_term = character()))
  results
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' Build a deterministic cache key for a PubMed query
#' @noRd
.evi_pubmed_cache_key <- function(gene, mesh_terms, max_results, date_range) {
  parts <- c(
    tolower(gene),
    if (!is.null(mesh_terms)) paste(sort(tolower(mesh_terms)), collapse = "_"),
    as.character(max_results),
    if (!is.null(date_range)) paste(date_range, collapse = "_")
  )
  paste0("pubmed_", paste(parts[!is.null(parts)], collapse = "_"))
}

#' Fetch and parse PubMed records for a single gene via XML
#'
#' Uses `retmode = "xml"` which provides structured access to PMID,
#' ArticleTitle, and AbstractText nodes, avoiding the positional alignment
#' issues of the plain-text format.
#'
#' @noRd
.evi_fetch_one_gene <- function(gene, max_results, mesh_terms, date_range) {
  # Build query string.
  # "[Gene Name]" is not a valid PubMed field tag: PubMed silently drops it
  # and falls back to an unrestricted [All Fields] search. "[tiab]"
  # (Title/Abstract) is the valid equivalent. The symbol must also be quoted,
  # or PubMed's tokenizer splits it on punctuation and matches the fragments.
  gene_term <- paste0('"', gene, '"[tiab]')
  if (!is.null(mesh_terms) && length(mesh_terms) > 0L) {
    mesh_str <- paste0('"', mesh_terms, '"[MeSH Terms]', collapse = " OR ")
    query    <- paste0(gene_term, " AND (", mesh_str, ")")
  } else {
    query <- gene_term
  }

  # Build optional date args
  extra_args <- list(db = "pubmed", term = query, retmax = max_results)
  if (!is.null(date_range)) {
    extra_args$mindate  <- date_range[1L]
    extra_args$maxdate  <- date_range[2L]
    extra_args$datetype <- "pdat"
  }

  search <- .evi_safe_call(
    do.call(rentrez::entrez_search, extra_args),
    gene = gene
  )
  if (is.null(search) || length(search$ids) == 0L) return(NULL)

  # Fetch in batches of 20 to avoid NCBI timeouts
  batches <- .evi_batch(search$ids, n = 20L)

  purrr::map_dfr(batches, function(batch) {
    xml_raw <- .evi_safe_call(
      rentrez::entrez_fetch(
        db      = "pubmed",
        id      = batch,
        rettype = "xml",
        retmode = "xml"
      ),
      gene   = gene,
      silent = TRUE
    )
    if (is.null(xml_raw)) return(NULL)

    .evi_parse_pubmed_xml(xml_raw, gene)
  })
}

#' Parse PubMed XML response into a tibble
#'
#' Extracts PMID, ArticleTitle, and AbstractText from an XML string
#' returned by `rentrez::entrez_fetch(..., retmode = "xml")`.
#'
#' @noRd
.evi_parse_pubmed_xml <- function(xml_raw, gene) {
  # rentrez returns a character string of XML; parse it
  doc <- .evi_safe_call(
    xml2::read_xml(xml_raw),
    gene   = gene,
    silent = TRUE
  )
  if (is.null(doc)) return(NULL)

  articles <- xml2::xml_find_all(doc, ".//PubmedArticle")
  if (length(articles) == 0L) return(NULL)

  purrr::map_dfr(articles, function(article) {
    pmid <- xml2::xml_text(
      xml2::xml_find_first(article, ".//PMID")
    )
    title <- xml2::xml_text(
      xml2::xml_find_first(article, ".//ArticleTitle")
    )
    # AbstractText may contain multiple sections (structured abstracts)
    abstract_nodes <- xml2::xml_find_all(article, ".//AbstractText")
    abstract <- if (length(abstract_nodes) == 0L) {
      ""
    } else {
      paste(xml2::xml_text(abstract_nodes), collapse = " ")
    }

    tibble::tibble(
      gene     = gene,
      pmid     = pmid,
      title    = title,
      abstract = abstract
    )
  })
}

#' Compute Jaccard similarity from a raw co-occurrence integer matrix
#'
#' `Jaccard(i,j) = cooc[i,j] / (diag[i] + diag[j] - cooc[i,j])`
#' where `diag[i]` is the number of abstracts mentioning gene i alone
#' (i.e., `mat[i,i]`, which is always 0 in the current implementation).
#'
#' Note: because the diagonal is not populated in evi_cooccurrence(),
#' self-mention counts are derived from the row sums as a proxy.
#'
#' @noRd
.evi_jaccard <- function(mat) {
  n          <- nrow(mat)
  # Use row sums as proxy for individual mention frequency
  # (sum of co-occurrences with all other genes)
  mention    <- rowSums(mat)
  result     <- matrix(0, nrow = n, ncol = n, dimnames = dimnames(mat))

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) next
      union_ij       <- mention[i] + mention[j] - mat[i, j]
      result[i, j]   <- if (union_ij > 0) mat[i, j] / union_ij else 0
    }
  }
  result
}

#' Empty abstracts tibble with correct schema
#' @noRd
.empty_abstracts_tibble <- function() {
  tibble::tibble(
    gene     = character(),
    pmid     = character(),
    title    = character(),
    abstract = character()
  )
}
