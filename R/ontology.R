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
#' @param verbose Logical. Show per-batch progress messages. Default:
#'   `evi_get_option("verbose")`.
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
#' @examplesIf interactive()
#' go <- evi_annotate_go(
#'   genes          = c("TNF", "IL6", "STAT3"),
#'   namespace      = "biological_process",
#'   evidence_codes = c("EXP", "IDA", "IMP")
#' )
evi_annotate_go <- function(genes,
                              organism       = "hsapiens_gene_ensembl",
                              namespace      = c("biological_process",
                                                 "molecular_function",
                                                 "cellular_component"),
                              evidence_codes = NULL,
                              batch_size     = 50L,
                              verbose        = evi_get_option("verbose")) {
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
    mart <- .evi_ensembl_mart(organism)

    batches <- .evi_batch(genes, n = batch_size)
    if (isTRUE(verbose)) {
      cli::cli_inform(
        "Querying GO annotations ({length(genes)} genes, {length(batches)} batch{?es})..."
      )
    }

    n_failed <- 0L
    results <- purrr::map_dfr(seq_along(batches), function(i) {
      batch <- batches[[i]]
      if (isTRUE(verbose)) {
        cli::cli_inform("  Batch {i}/{length(batches)}: {length(batch)} genes")
      }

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
      if (is.null(res)) {
        n_failed <<- n_failed + 1L
        return(NULL)
      }
      if (nrow(res) == 0L) return(NULL)
      tibble::as_tibble(res)
    })

    # An empty result because every query failed is an error, not "no
    # annotations": returning an empty table here hid a broken BioMart
    # connection from users.
    if (n_failed == length(batches)) {
      cli::cli_abort(
        "Every BioMart query for GO annotations failed; see the warnings above."
      )
    }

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
        # Unquoted, `namespace` would resolve to the column under data
        # masking, making the condition vacuously true.
        .data$namespace %in% !!namespace
      ) |>
      dplyr::distinct()

    if (!is.null(evidence_codes)) {
      out <- dplyr::filter(out, .data$evidence_code %in% evidence_codes)
    }

    if (isTRUE(verbose)) cli::cli_inform(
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
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' evi_go_summary(demo$go, namespace = "biological_process", top_n = 10)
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
#' @examplesIf interactive()
#' up <- evi_annotate_uniprot(c("TNF", "IL6", "STAT3"))
#' up[, c("gene", "uniprot_id", "protein_name", "length")]
evi_annotate_uniprot <- function(genes,
                                  organism = 9606L,
                                  reviewed = TRUE,
                                  fields   = c("accession", "id",
                                               "protein_name", "gene_names",
                                               "organism_name", "reviewed",
                                               "length", "cc_function")) {
  genes <- .evi_validate_genes(genes)

  # The bar belongs to this frame, so the id must be passed explicitly:
  # updating from inside the map() callback cannot look it up by frame.
  pb <- cli::cli_progress_bar(
    name   = "UniProt",
    total  = length(genes),
    format = "{cli::pb_bar} {cli::pb_current}/{cli::pb_total} | ETA {cli::pb_eta}"
  )

  results <- purrr::map_dfr(genes, function(g) {
    cli::cli_progress_update(id = pb)

    cache_key <- paste0("uniprot_", tolower(g), "_", organism,
                        "_", as.integer(reviewed))

    .evi_cache(cache_key, {
      res <- .evi_safe_call(
        # `organism` is an NCBI taxonomy ID, which rbioapi takes as `taxid`
        # (its `organism` argument is the scientific name). It validates the
        # class strictly, so the ID must be a double, not an integer.
        rbioapi::rba_uniprot_proteins_search(
          exact_gene = g,
          reviewed   = reviewed,
          taxid      = as.numeric(organism)
        ),
        gene = g
      )
      # The proteins endpoint returns an unnamed list of entries, not a
      # data frame, so length() is the count.
      if (is.null(res) || length(res) == 0L) return(NULL)

      entry <- .evi_uniprot_canonical(res)

      tibble::tibble(
        gene         = g,
        uniprot_id   = .evi_uniprot_field(entry, "accession"),
        entry_name   = .evi_uniprot_field(entry, "id"),
        protein_name = .evi_uniprot_protein_name(entry),
        gene_names   = .evi_uniprot_gene_names(entry),
        organism     = .evi_uniprot_organism(entry),
        reviewed     = isTRUE(reviewed),
        length       = .evi_uniprot_length(entry),
        function_cc  = .evi_uniprot_function(entry)
      )
    })
  })

  cli::cli_progress_done(id = pb)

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
#' demo  <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                              package = "bioeviR"))
#' nodes <- evi_node(symbol = c("TNF", "IL6", "STAT3"))
#' nodes <- evi_merge_uniprot(nodes, demo$uniprot)
#' nodes[, c("symbol", "uniprot_id", "protein_name")]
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

# The rbioapi proteins endpoint returns the UniProt "proteins API" schema,
# which nests differently from the UniProtKB search API: `accession`/`id`
# rather than `primaryAccession`/`uniProtkbId`, `protein$recommendedName`,
# `organism$names` as a list of typed entries, `gene` as a list, and
# comment blocks keyed by `type` (not `commentType`) holding `text`
# (not `texts`).

#' Pick the canonical entry from a UniProt proteins search
#'
#' The proteins endpoint returns isoforms as separate entries, and often
#' lists them first: STAT3 comes back as P40763-2, P40763-3, P40763.
#' Isoform accessions carry a `-n` suffix; the canonical entry's accession
#' does not. Falls back to the first entry when no canonical one is listed.
#'
#' @param entries List of entries returned by
#'   `rbioapi::rba_uniprot_proteins_search()`.
#' @noRd
.evi_uniprot_canonical <- function(entries) {
  acc <- vapply(entries, .evi_uniprot_field, character(1L),
                field = "accession")
  canonical <- which(!is.na(acc) & !grepl("-", acc, fixed = TRUE))
  entries[[if (length(canonical) > 0L) canonical[1L] else 1L]]
}

#' Safe top-level field extractor for a UniProt entry
#' @noRd
.evi_uniprot_field <- function(entry, field) {
  tryCatch(
    {
      val <- entry[[field]]
      if (is.null(val) || length(val) == 0L) return(NA_character_)
      if (is.list(val)) val <- val[[1L]]
      as.character(val)[1L]
    },
    error = function(e) NA_character_
  )
}

#' Extract the recommended protein name
#' @noRd
.evi_uniprot_protein_name <- function(entry) {
  tryCatch(
    {
      val <- entry$protein$recommendedName$fullName$value
      if (is.null(val) || length(val) == 0L) return(NA_character_)
      as.character(val)[1L]
    },
    error = function(e) NA_character_
  )
}

#' Extract gene symbol plus synonyms as a comma-separated string
#' @noRd
.evi_uniprot_gene_names <- function(entry) {
  tryCatch(
    {
      g <- entry$gene
      if (is.null(g) || length(g) == 0L) return(NA_character_)
      nms <- unlist(lapply(g, function(b) {
        c(b$name$value, vapply(b$synonyms %||% list(),
                               function(s) s$value %||% "",
                               character(1L)))
      }))
      nms <- unique(nms[nzchar(nms)])
      if (length(nms) == 0L) return(NA_character_)
      paste(nms, collapse = ", ")
    },
    error = function(e) NA_character_
  )
}

#' Extract the scientific organism name
#' @noRd
.evi_uniprot_organism <- function(entry) {
  tryCatch(
    {
      nms <- entry$organism$names
      if (is.null(nms) || length(nms) == 0L) return(NA_character_)
      sci <- Filter(function(n) identical(n$type, "scientific"), nms)
      val <- if (length(sci) > 0L) sci[[1L]]$value else nms[[1L]]$value
      if (is.null(val)) return(NA_character_)
      as.character(val)[1L]
    },
    error = function(e) NA_character_
  )
}

#' Extract sequence length from a UniProt entry
#' @noRd
.evi_uniprot_length <- function(entry) {
  tryCatch(
    {
      val <- entry$sequence$length
      if (is.null(val) || length(val) == 0L) return(NA_integer_)
      as.integer(val)[1L]
    },
    error = function(e) NA_integer_
  )
}

#' Extract function comment from UniProt CC field
#'
#' UniProt 'cc_function' comes as a nested list in the rbioapi response.
#' This helper flattens it to a single string.
#' @noRd
.evi_uniprot_function <- function(entry) {
  tryCatch(
    {
      cc <- entry$comments
      if (is.null(cc) || length(cc) == 0L) return(NA_character_)
      func <- Filter(function(b) identical(b$type, "FUNCTION"), cc)
      if (length(func) == 0L) return(NA_character_)
      texts <- vapply(func, function(b) {
        tryCatch(as.character(b$text[[1L]]$value)[1L], error = function(e) "")
      }, character(1L))
      texts <- texts[nzchar(texts) & !is.na(texts)]
      if (length(texts) == 0L) return(NA_character_)
      paste(texts, collapse = " ")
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
