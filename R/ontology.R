# -------------------------------------------------------------------------
# bioeviR: módulo anotación funcional
# Gene Ontology (Ensembl BioMart) + UniProt Swiss-Prot (rbioapi)
# -------------------------------------------------------------------------
# MeSH annotation lives in pubmed.R (evi_mesh_terms()).
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Gene Ontology
# -------------------------------------------------------------------------

#' Annotate genes with Gene Ontology terms
#'
#' Retrieves GO annotations for a gene list using Ensembl BioMart.
#' Large gene lists are queried in batches of `batch_size` to reduce
#' the risk of BioMart timeout errors; partial failures are warned but
#' do not abort the full run.
#'
#' Results are cached when `evi_set_options(cache_enabled = TRUE,
#' cache_dir = "path")` is configured.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param organism Character. Ensembl dataset name.
#'   Default `"hsapiens_gene_ensembl"`.
#' @param namespace Character vector. GO namespaces to return. Any subset
#'   of `c("biological_process", "molecular_function",
#'   "cellular_component")`. Default: all three.
#' @param evidence_codes Character vector. GO evidence code filter.
#'   Pass `NULL` to return all codes (default). Common values:
#'   `c("EXP", "IDA", "IPI", "IMP", "IGI", "IEP")` for experimental
#'   evidence only.
#' @param batch_size Integer. Number of genes per BioMart query.
#'   Default 50. Reduce if you experience frequent timeouts.
#'
#' @return A [tibble::tibble()] with columns:
#'   \describe{
#'     \item{gene}{HGNC gene symbol.}
#'     \item{go_id}{GO term accession (e.g. `"GO:0006954"`).}
#'     \item{go_name}{GO term description.}
#'     \item{namespace}{One of `"biological_process"`,
#'       `"molecular_function"`, `"cellular_component"`.}
#'     \item{evidence_code}{GO evidence code (e.g. `"IDA"`, `"IEA"`).}
#'   }
#' @export
#'
#' @examples
#' \dontrun{
#' go <- evi_annotate_go(
#'   genes          = c("TNF", "IL6", "STAT3"),
#'   namespace      = "biological_process",
#'   evidence_codes = c("EXP", "IDA", "IMP")
#' )
#' }
evi_annotate_go <- function(genes,
                              organism       = "hsapiens_gene_ensembl",
                              namespace      = c("biological_process",
                                                 "molecular_function",
                                                 "cellular_component"),
                              evidence_codes = NULL,
                              batch_size     = 50L) {
  genes <- .evi_validate_genes(genes)

  valid_ns <- c("biological_process", "molecular_function",
                "cellular_component")
  namespace <- match.arg(namespace, valid_ns, several.ok = TRUE)

  cache_key <- paste0(
    "go_",
    paste(sort(tolower(genes)), collapse = "_"),
    "_",
    paste(sort(namespace), collapse = "_"),
    "_",
    organism
  )
  # Cache key length can exceed filesystem limits for large gene sets;
  # use a hash digest when it does
  if (nchar(cache_key) > 200L) {
    cache_key <- paste0("go_", digest::digest(cache_key, algo = "md5"))
  }

  .evi_cache(cache_key, {
    mart <- .evi_safe_call(
      biomaRt::useEnsembl(biomart = "genes", dataset = organism)
    )
    if (is.null(mart)) {
      cli::cli_abort("Could not connect to Ensembl BioMart.")
    }

    batches <- .evi_batch(genes, n = batch_size)
    cli::cli_inform(
      "Querying GO annotations ({length(genes)} genes, {length(batches)} batch{?es})..."
    )

    results <- purrr::map_dfr(seq_along(batches), function(i) {
      batch <- batches[[i]]
      cli::cli_inform("  Batch {i}/{length(batches)}: {length(batch)} genes")

      res <- .evi_safe_call(
        biomaRt::getBM(
          attributes = c(
            "hgnc_symbol",
            "go_id",
            "name_1006",
            "namespace_1003",
            "go_linkage_type"
          ),
          filters = "hgnc_symbol",
          values  = batch,
          mart    = mart
        )
      )
      if (is.null(res) || nrow(res) == 0L) return(NULL)
      tibble::as_tibble(res)
    })

    if (is.null(results) || nrow(results) == 0L) {
      cli::cli_warn("No GO annotations retrieved.")
      return(.empty_go_tibble())
    }

    out <- results |>
      dplyr::rename(
        gene          = "hgnc_symbol",
        go_id         = "go_id",
        go_name       = "name_1006",
        namespace     = "namespace_1003",
        evidence_code = "go_linkage_type"
      ) |>
      dplyr::filter(
        .data$go_id   != "",
        .data$namespace %in% namespace
      ) |>
      dplyr::distinct()

    if (!is.null(evidence_codes)) {
      out <- dplyr::filter(out, .data$evidence_code %in% evidence_codes)
    }

    cli::cli_inform(
      "GO annotation complete: {nrow(out)} terms across {length(unique(out$gene))} genes."
    )
    out
  })
}

#' Summarise GO term enrichment counts for a gene set
#'
#' Returns a frequency table of GO term names within a given namespace,
#' sorted by descending count. Useful for a quick overview of the
#' most represented biological processes before formal enrichment analysis.
#'
#' @param go_ann Tibble returned by [evi_annotate_go()].
#' @param namespace Character. One namespace to summarise.
#'   Default `"biological_process"`.
#' @param top_n Integer. Number of top terms to return. Default 20.
#'
#' @return A [tibble::tibble()] with columns `go_name`, `go_id`, `n_genes`,
#'   `namespace`.
#' @export
#'
#' @examples
#' \dontrun{
#' go  <- evi_annotate_go(c("TNF", "IL6", "STAT3", "NFKB1"))
#' top <- evi_go_summary(go, namespace = "biological_process", top_n = 15)
#' }
evi_go_summary <- function(go_ann,
                             namespace = "biological_process",
                             top_n     = 20L) {
  go_ann |>
    dplyr::filter(.data$namespace == !!namespace) |>
    dplyr::group_by(.data$go_id, .data$go_name) |>
    dplyr::summarise(
      n_genes   = dplyr::n_distinct(.data$gene),
      namespace = dplyr::first(.data$namespace),
      .groups   = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data$n_genes)) |>
    utils::head(top_n)
}

# -------------------------------------------------------------------------
# UniProt
# -------------------------------------------------------------------------

#' Annotate genes with UniProt Swiss-Prot data
#'
#' Queries UniProt for each gene symbol (Homo sapiens, reviewed entries
#' only) and returns a tibble with protein identifiers and functional
#' metadata. Fields align with the `evi_node()` schema so results can
#' be merged directly with node tables.
#'
#' Results are cached when the cache is enabled.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param organism Integer. NCBI taxonomy ID. Default `9606`
#'   (Homo sapiens).
#' @param reviewed Logical. If `TRUE` (default), returns only Swiss-Prot
#'   reviewed entries.
#' @param fields Character vector. UniProt fields to retrieve. Default
#'   returns the most relevant fields for network annotation. See
#'   <https://www.uniprot.org/help/return_fields> for all options.
#'
#' @return A [tibble::tibble()] with columns:
#'   \describe{
#'     \item{gene}{HGNC gene symbol (input).}
#'     \item{uniprot_id}{Primary UniProt accession.}
#'     \item{entry_name}{UniProt entry name (e.g. `"TNFA_HUMAN"`).}
#'     \item{protein_name}{Recommended full protein name.}
#'     \item{gene_names}{All gene names from UniProt (semicolon-separated).}
#'     \item{organism}{Organism name.}
#'     \item{reviewed}{Logical. `TRUE` for Swiss-Prot entries.}
#'     \item{length}{Integer. Protein sequence length (aa).}
#'     \item{function_cc}{Functional comment from UniProt CC field.
#'       `NA` when absent.}
#'   }
#' @export
#'
#' @examples
#' \dontrun{
#' up <- evi_annotate_uniprot(c("TNF", "IL6", "STAT3"))
#' up[, c("gene", "uniprot_id", "protein_name", "length")]
#' }
evi_annotate_uniprot <- function(genes,
                                  organism = 9606L,
                                  reviewed = TRUE,
                                  fields   = c("accession", "id",
                                               "protein_name", "gene_names",
                                               "organism_name", "reviewed",
                                               "length", "cc_function")) {
  genes <- .evi_validate_genes(genes)

  cli::cli_progress_bar(
    name   = "UniProt",
    total  = length(genes),
    format = "{cli::pb_bar} {cli::pb_current}/{cli::pb_total} | ETA {cli::pb_eta}"
  )

  results <- purrr::map_dfr(genes, function(g) {
    cli::cli_progress_update()

    cache_key <- paste0("uniprot_", tolower(g), "_", organism,
                        "_", as.integer(reviewed))

    .evi_cache(cache_key, {
      res <- .evi_safe_call(
        rbioapi::rba_uniprot_search(
          gene_exact = g,
          reviewed   = reviewed,
          organism   = organism
        ),
        gene = g
      )
      if (is.null(res) || nrow(res) == 0L) return(NULL)

      # Take the first (highest-scoring) hit
      row <- res[1L, ]

      tibble::tibble(
        gene         = g,
        uniprot_id   = .evi_uniprot_field(row, "primaryAccession"),
        entry_name   = .evi_uniprot_field(row, "uniProtkbId"),
        protein_name = .evi_uniprot_field(
          row,
          "proteinDescription.recommendedName.fullName.value"
        ),
        gene_names   = .evi_uniprot_field(row, "genes"),
        organism     = .evi_uniprot_field(row, "organism.scientificName"),
        reviewed     = isTRUE(reviewed),
        length       = .evi_uniprot_length(row),
        function_cc  = .evi_uniprot_function(row)
      )
    })
  })

  cli::cli_progress_done()

  if (is.null(results) || nrow(results) == 0L) {
    return(.empty_uniprot_tibble())
  }
  results
}

#' Merge UniProt annotations into a node tibble
#'
#' Joins the output of [evi_annotate_uniprot()] with an existing node
#' tibble (following the `evi_node()` schema) on the `symbol` column.
#' Adds `uniprot_id`, `protein_name`, and `function_cc` columns.
#'
#' @param nodes Tibble following the [evi_node()] schema (must have a
#'   `symbol` column).
#' @param uniprot_ann Tibble returned by [evi_annotate_uniprot()].
#'
#' @return The `nodes` tibble with UniProt columns appended. Genes
#'   without a UniProt match receive `NA` in the new columns.
#' @export
#'
#' @examples
#' \dontrun{
#' nodes <- evi_node(symbol = c("TNF", "IL6", "STAT3"))
#' up    <- evi_annotate_uniprot(nodes$symbol)
#' nodes <- evi_merge_uniprot(nodes, up)
#' }
evi_merge_uniprot <- function(nodes, uniprot_ann) {
  if (!"symbol" %in% names(nodes)) {
    cli::cli_abort("{.arg nodes} must have a {.field symbol} column.")
  }
  ann <- uniprot_ann[, c("gene", "uniprot_id", "protein_name",
                         "length", "function_cc")]
  # Drop placeholder columns already present in `nodes` so the join does
  # not produce .x/.y suffixes; the annotation is authoritative.
  collide <- intersect(setdiff(names(ann), "gene"), names(nodes))
  if (length(collide) > 0L) nodes <- nodes[, setdiff(names(nodes), collide)]

  dplyr::left_join(nodes, ann, by = c("symbol" = "gene"))
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' Safe field extractor for rbioapi UniProt response rows
#' @noRd
.evi_uniprot_field <- function(row, field) {
  tryCatch(
    {
      val <- row[[field]]
      if (is.null(val) || length(val) == 0L) return(NA_character_)
      if (is.list(val)) val <- val[[1L]]
      as.character(val[[1L]])
    },
    error = function(e) NA_character_
  )
}

#' Extract sequence length from UniProt response row
#' @noRd
.evi_uniprot_length <- function(row) {
  tryCatch(
    {
      val <- row[["sequence.length"]]
      if (is.null(val)) return(NA_integer_)
      as.integer(val[[1L]])
    },
    error = function(e) NA_integer_
  )
}

#' Extract function comment from UniProt CC field
#'
#' UniProt 'cc_function' comes as a nested list in the rbioapi response.
#' This helper flattens it to a single string.
#' @noRd
.evi_uniprot_function <- function(row) {
  tryCatch(
    {
      cc <- row[["comments"]]
      if (is.null(cc) || length(cc) == 0L) return(NA_character_)
      # Find the FUNCTION comment block
      if (is.list(cc[[1L]])) {
        blocks <- cc[[1L]]
        func   <- Filter(function(b) identical(b$commentType, "FUNCTION"), blocks)
        if (length(func) == 0L) return(NA_character_)
        texts <- vapply(func, function(b) {
          tryCatch(b$texts[[1L]]$value, error = function(e) "")
        }, character(1L))
        paste(texts[nzchar(texts)], collapse = " ")
      } else {
        NA_character_
      }
    },
    error = function(e) NA_character_
  )
}

#' Empty GO tibble with correct schema
#' @noRd
.empty_go_tibble <- function() {
  tibble::tibble(
    gene          = character(),
    go_id         = character(),
    go_name       = character(),
    namespace     = character(),
    evidence_code = character()
  )
}

#' Empty UniProt tibble with correct schema
#' @noRd
.empty_uniprot_tibble <- function() {
  tibble::tibble(
    gene         = character(),
    uniprot_id   = character(),
    entry_name   = character(),
    protein_name = character(),
    gene_names   = character(),
    organism     = character(),
    reviewed     = logical(),
    length       = integer(),
    function_cc  = character()
  )
}
