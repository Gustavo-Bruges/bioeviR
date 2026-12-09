# -------------------------------------------------------------------------
# bioeviR: clase central evi_network
# -------------------------------------------------------------------------
# El objeto evi_network es el contrato de interfaz entre todos los módulos.
# Cada capa de evidencia se almacena en $layers con un tibble estandarizado.
# Cada arista que entra a $graph tiene una fila correspondiente en
# $evidence_log, que garantiza trazabilidad completa de provenance.
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Constructores de estructuras de datos estándar
# -------------------------------------------------------------------------

#' Standard edge tibble constructor
#'
#' Todas las funciones que producen aristas deben devolver un tibble con
#' esta estructura. El campo `evidence_source` identifica la base de datos
#' de origen; `confidence_score` es un valor normalizado entre 0 y 1.
#'
#' @param source Character vector. Source node (gene symbol or identifier).
#' @param target Character vector. Target node.
#' @param relationship Character vector. Relationship type (e.g., `"PPI"`,
#'   `"TF_target"`, `"cooccurrence"`, `"drug_target"`).
#' @param evidence_type Character vector. Broad evidence category
#'   (`"literature"`, `"regulatory"`, `"ppi"`, `"functional"`,
#'   `"pharmacological"`).
#' @param evidence_source Character vector. Database of origin
#'   (e.g., `"STRING_v12"`, `"JASPAR2024"`, `"PubMed"`).
#' @param confidence_score Numeric vector in \[0, 1\]. Edge confidence.
#' @param ... Additional named columns appended to the tibble.
#'
#' @return A [tibble::tibble()] with standardized edge schema.
#' @export
#' @examples
#' evi_edge(
#'   source           = "TNF",
#'   target           = "IL6",
#'   relationship     = "cooccurrence",
#'   evidence_type    = "literature",
#'   evidence_source  = "PubMed",
#'   confidence_score = 0.65
#' )
evi_edge <- function(source,
                     target,
                     relationship,
                     evidence_type,
                     evidence_source,
                     confidence_score,
                     ...) {
  tibble::tibble(
    source           = as.character(source),
    target           = as.character(target),
    relationship     = as.character(relationship),
    evidence_type    = as.character(evidence_type),
    evidence_source  = as.character(evidence_source),
    confidence_score = as.numeric(confidence_score),
    timestamp        = Sys.time(),
    ...
  )
}

#' Standard node tibble constructor
#'
#' @param symbol Character vector. HGNC gene symbol.
#' @param entrez_id Character vector. NCBI Entrez gene ID.
#' @param uniprot_id Character vector. UniProt accession.
#' @param node_type Character vector. One of `"gene"`, `"TF"`,
#'   `"drug_target"`, `"drug"`, `"disease"`.
#' @param functional_class Character vector. Broad functional category.
#' @param ... Additional named columns.
#'
#' @return A [tibble::tibble()] with standardized node schema.
#' @export
#' @examples
#' evi_node(
#'   symbol           = "TNF",
#'   entrez_id        = "7124",
#'   uniprot_id       = "P01375",
#'   node_type        = "gene",
#'   functional_class = "cytokine"
#' )
evi_node <- function(symbol,
                     entrez_id        = NA_character_,
                     uniprot_id       = NA_character_,
                     node_type        = "gene",
                     functional_class = NA_character_,
                     ...) {
  tibble::tibble(
    symbol           = as.character(symbol),
    entrez_id        = as.character(entrez_id),
    uniprot_id       = as.character(uniprot_id),
    node_type        = as.character(node_type),
    functional_class = as.character(functional_class),
    ...
  )
}

# -------------------------------------------------------------------------
# Constructor principal: evi_network
# -------------------------------------------------------------------------

#' Create a new evi_network object
#'
#' `evi_network()` constructs the central data structure of bioeviR.
#' All pipeline modules read from and write to this object. Every layer
#' is a tibble or igraph with a documented schema. The `evidence_log`
#' tibble records the provenance of every edge that enters the integrated
#' graph.
#'
#' @param genes Character vector of HGNC gene symbols (input gene set).
#' @param id Character. Optional analysis identifier. If `NULL`, a
#'   timestamp-based UUID is generated.
#'
#' @return An object of class `evi_network` (a named list) with slots:
#'   \describe{
#'     \item{id}{Character. Analysis identifier.}
#'     \item{created_at}{POSIXct. Creation timestamp.}
#'     \item{genes}{Character vector. Input genes.}
#'     \item{layers}{Named list of evidence layers (initially all `NULL`):
#'       `literature`, `regulatory`, `ppi`, `functional`, `pharmacological`.
#'       Each layer stores a tibble or igraph produced by the corresponding
#'       module.}
#'     \item{graph}{`igraph` or `NULL`. Integrated multilayer network.}
#'     \item{topology}{List or `NULL`. Output of [evi_topology()].}
#'     \item{evidence_log}{Tibble. One row per edge in `$graph`, with
#'       columns: `source`, `target`, `relationship`, `evidence_type`,
#'       `evidence_source`, `confidence_score`, `timestamp`.}
#'   }
#' @export
#' @examples
#' net <- evi_network(genes = c("TNF", "IL6", "STAT3"))
#' print(net)
evi_network <- function(genes, id = NULL) {
  genes <- .evi_validate_genes(genes)

  if (is.null(id)) {
    id <- paste0("evi_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  }

  structure(
    list(
      id         = id,
      created_at = Sys.time(),
      genes      = genes,
      layers     = list(
        literature      = NULL,
        regulatory      = NULL,
        ppi             = NULL,
        functional      = NULL,
        pharmacological = NULL
      ),
      graph        = NULL,
      topology     = NULL,
      evidence_log = .empty_evidence_log()
    ),
    class = "evi_network"
  )
}

# -------------------------------------------------------------------------
# Validador
# -------------------------------------------------------------------------

#' Validate an evi_network object
#'
#' Checks that the object has the correct class and required slots.
#' Called internally by pipeline functions before processing.
#'
#' @param x Object to validate.
#' @param call Internal. Used for error context.
#' @return `x` invisibly if valid; otherwise throws an error.
#' @export
evi_validate <- function(x, call = rlang::caller_env()) {
  if (!inherits(x, "evi_network")) {
    cli::cli_abort(
      "{.arg x} must be an {.cls evi_network} object, not {.cls {class(x)[1]}}.",
      call = call
    )
  }

  required <- c("id", "created_at", "genes", "layers",
                 "graph", "topology", "evidence_log")
  missing  <- setdiff(required, names(x))
  if (length(missing) > 0) {
    cli::cli_abort(
      "Malformed {.cls evi_network}: missing slots {.val {missing}}.",
      call = call
    )
  }

  layer_names <- c("literature", "regulatory", "ppi",
                   "functional", "pharmacological")
  missing_layers <- setdiff(layer_names, names(x$layers))
  if (length(missing_layers) > 0) {
    cli::cli_abort(
      "Malformed {.cls evi_network}: missing layers {.val {missing_layers}}.",
      call = call
    )
  }

  invisible(x)
}

# -------------------------------------------------------------------------
# Métodos S3
# -------------------------------------------------------------------------

#' @method print evi_network
#' @export
print.evi_network <- function(x, ...) {
  # cli emits through the condition system, which never reaches stdout.
  # cli_fmt() captures the styled output so print() can write it to stdout,
  # as a print method must.
  out <- cli::cli_fmt({
    cli::cli_rule("bioeviR :: evi_network")
    cli::cli_bullets(c(
      "ID:         {x$id}",
      "Created:    {format(x$created_at, '%Y-%m-%d %H:%M:%S')}",
      "Genes:      {length(x$genes)} ({paste(utils::head(x$genes, 5), collapse = ', ')}{if (length(x$genes) > 5) ', ...' else ''})"
    ))

    cli::cli_h3("Evidence layers")
    layer_status <- vapply(names(x$layers), function(nm) {
      l <- x$layers[[nm]]
      if (is.null(l)) return("  [empty]")
      if (inherits(l, "igraph")) {
        return(sprintf("  igraph  | %d nodes, %d edges",
                       igraph::vcount(l), igraph::ecount(l)))
      }
      if (is.data.frame(l)) {
        return(sprintf("  tibble  | %d rows x %d cols", nrow(l), ncol(l)))
      }
      "  [present]"
    }, character(1))

    for (nm in names(layer_status)) {
      cli::cli_text("  {nm}: {layer_status[[nm]]}")
    }

    if (!is.null(x$graph)) {
      cli::cli_h3("Integrated network")
      cli::cli_bullets(c(
        "  Nodes:  {igraph::vcount(x$graph)}",
        "  Edges:  {igraph::ecount(x$graph)}",
        "  Evidence log: {nrow(x$evidence_log)} records"
      ))
    }

    if (!is.null(x$topology)) {
      cli::cli_h3("Topology")
      cli::cli_text("  Hubs: {paste(x$topology$hubs, collapse = ', ')}")
    }
  })

  cat(out, sep = "\n")
  cat("\n")
  invisible(x)
}

#' @method summary evi_network
#' @export
summary.evi_network <- function(object, ...) {
  cat("=== bioeviR :: evi_network summary ===\n\n")
  cat(sprintf("ID:      %s\n", object$id))
  cat(sprintf("Genes:   %d\n", length(object$genes)))
  cat(paste(object$genes, collapse = ", "), "\n\n")

  cat("Evidence layers:\n")
  for (nm in names(object$layers)) {
    l <- object$layers[[nm]]
    status <- if (is.null(l)) "empty" else "present"
    cat(sprintf("  %-20s %s\n", nm, status))
  }
  cat("\n")

  if (!is.null(object$graph)) {
    cat(sprintf("Integrated network: %d nodes, %d edges\n",
                igraph::vcount(object$graph),
                igraph::ecount(object$graph)))
    cat(sprintf("Evidence log:       %d records\n\n",
                nrow(object$evidence_log)))
  }

  if (!is.null(object$topology)) {
    cat("Global network metrics:\n")
    g <- object$topology$global
    df <- data.frame(
      Metric = names(g),
      Value  = round(as.numeric(g), 4),
      stringsAsFactors = FALSE
    )
    print(df, row.names = FALSE)
    cat("\n")
    cat("Hub genes:", paste(object$topology$hubs, collapse = ", "), "\n")
  }

  invisible(object)
}

#' Add an evidence layer to an evi_network
#'
#' Stores a layer result and appends corresponding rows to `evidence_log`.
#' This is the canonical way to populate an `evi_network` object from
#' individual module functions.
#'
#' @param net An `evi_network` object.
#' @param layer Character. One of `"literature"`, `"regulatory"`, `"ppi"`,
#'   `"functional"`, `"pharmacological"`.
#' @param data The layer data (tibble or igraph).
#' @param edges Tibble. Optional edge table following [evi_edge()] schema.
#'   If provided, rows are appended to `net$evidence_log`.
#'
#' @return The updated `evi_network` object.
#' @export
#' @examples
#' net <- evi_network(genes = c("TNF", "IL6", "STAT3"))
#' lit <- evi_edge(
#'   source           = c("TNF", "IL6"),
#'   target           = c("IL6", "STAT3"),
#'   relationship     = "cooccurrence",
#'   evidence_type    = "literature",
#'   evidence_source  = "PubMed",
#'   confidence_score = c(0.8, 0.6)
#' )
#' net <- evi_add_layer(net, "literature", data = lit, edges = lit)
#' net$evidence_log
evi_add_layer <- function(net, layer, data, edges = NULL) {
  evi_validate(net)

  valid_layers <- c("literature", "regulatory", "ppi",
                    "functional", "pharmacological")
  layer <- match.arg(layer, valid_layers)

  net$layers[[layer]] <- data

  if (!is.null(edges)) {
    required_cols <- c("source", "target", "relationship",
                       "evidence_type", "evidence_source", "confidence_score")
    missing_cols <- setdiff(required_cols, names(edges))
    if (length(missing_cols) > 0) {
      cli::cli_warn(
        "edges tibble is missing columns {.val {missing_cols}}. Skipping log append."
      )
    } else {
      if (!"timestamp" %in% names(edges)) {
        edges$timestamp <- Sys.time()
      }
      net$evidence_log <- dplyr::bind_rows(
        net$evidence_log,
        edges[, c(required_cols, "timestamp")]
      )
    }
  }

  net
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' @noRd
.empty_evidence_log <- function() {
  tibble::tibble(
    source           = character(),
    target           = character(),
    relationship     = character(),
    evidence_type    = character(),
    evidence_source  = character(),
    confidence_score = numeric(),
    timestamp        = as.POSIXct(character())
  )
}

#' @noRd
.evi_validate_genes <- function(genes, call = rlang::caller_env()) {
  if (!is.character(genes)) {
    cli::cli_abort("{.arg genes} must be a character vector.", call = call)
  }
  if (length(genes) == 0) {
    cli::cli_abort("{.arg genes} is empty.", call = call)
  }
  genes_clean <- unique(toupper(trimws(genes)))
  n_removed   <- length(genes) - length(genes_clean)
  if (n_removed > 0) {
    cli::cli_warn(
      "{n_removed} duplicate gene{?s} removed.",
      call = call
    )
  }
  genes_clean
}
