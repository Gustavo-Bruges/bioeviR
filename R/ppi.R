# -------------------------------------------------------------------------
# bioeviR: módulo PPI
# Protein-protein interaction network via STRINGdb v12
# Drug-target pharmacological bridge edges
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# STRING network
# -------------------------------------------------------------------------

#' Build a PPI network from STRING v12
#'
#' Maps HGNC gene symbols to STRING identifiers, retrieves interactions
#' above a combined score threshold, and returns a weighted undirected
#' `igraph` object. Individual STRING subscores (experimental, database,
#' textmining, coexpression, neighborhood) are retained as edge attributes
#' so the caller can apply secondary filters without rebuilding the graph.
#'
#' Results are cached when `evi_set_options(cache_enabled = TRUE,
#' cache_dir = "path")` is configured.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param score_threshold Integer. Minimum STRING combined score (0-1000).
#'   Default: `evi_get_option("string_score")` (700).
#' @param species Integer. NCBI taxonomy ID. Default `9606` (Homo sapiens).
#' @param version Character. STRING database version. Default `"12.0"`.
#' @param network_type Character. `"full"` (all channels) or
#'   `"physical"` (physical interactions only). Default `"full"`.
#' @param node_attrs Named list of additional vertex attributes to attach.
#'   Each element must be a named vector with gene symbols as names.
#'   Example: `list(module = c(TNF = "M1", IL6 = "M1", STAT3 = "M2"))`.
#'
#' @return An undirected `igraph` object with:
#'   \describe{
#'     \item{Vertex attributes}{`name` (gene symbol), `string_id`,
#'       `node_type` (always `"gene"` here; updated by
#'       [evi_drug_targets()]).}
#'     \item{Edge attributes}{`weight` (combined_score / 1000),
#'       `combined_score` (raw integer), `escore` (experimental),
#'       `dscore` (database), `tscore` (textmining), `ascore`
#'       (coexpression), `nscore` (neighborhood), `edge_type`
#'       (`"PPI"`).}
#'   }
#' @export
#'
#' @examplesIf interactive()
#' g <- evi_string_network(
#'   genes           = c("TNF", "IL6", "STAT3", "NFKB1"),
#'   score_threshold = 700
#' )
#' igraph::vcount(g)
#' igraph::ecount(g)
#' # Subset to experimental evidence only
#' igraph::subgraph_from_edges(g, which(igraph::E(g)$escore >= 0.4))
evi_string_network <- function(genes,
                                score_threshold = evi_get_option("string_score"),
                                species         = 9606L,
                                version         = "12.0",
                                network_type    = "full",
                                node_attrs      = NULL) {
  genes <- .evi_validate_genes(genes)

  cache_key <- paste0(
    "string_",
    paste(sort(tolower(genes)), collapse = "_"),
    "_sc", score_threshold,
    "_sp", species,
    "_v",  gsub("\\.", "", version),
    "_",   network_type
  )
  if (nchar(cache_key) > 200L) {
    cache_key <- paste0("string_", digest::digest(cache_key, algo = "md5"))
  }

  .evi_cache(cache_key, {
    cli::cli_inform(
      "Connecting to STRINGdb v{version} (score >= {score_threshold}, {network_type})..."
    )

    sdb <- .evi_safe_call(
      STRINGdb::STRINGdb$new(
        version         = version,
        species         = species,
        score_threshold = score_threshold,
        network_type    = network_type
      )
    )
    if (is.null(sdb)) {
      cli::cli_abort("Could not initialise STRINGdb.")
    }

    gene_df <- data.frame(gene = genes, stringsAsFactors = FALSE)
    mapped  <- .evi_safe_call(
      sdb$map(gene_df, "gene", removeUnmappedRows = TRUE)
    )

    if (is.null(mapped) || nrow(mapped) == 0L) {
      cli::cli_warn("No genes mapped in STRINGdb.")
      return(.evi_empty_ppi())
    }

    n_unmapped <- length(genes) - nrow(mapped)
    if (n_unmapped > 0L) {
      unmapped_genes <- setdiff(genes, mapped$gene)
      cli::cli_warn(
        "{n_unmapped} gene{?s} not found in STRINGdb: {.val {unmapped_genes}}"
      )
    }

    interactions <- .evi_safe_call(
      sdb$get_interactions(mapped$STRING_id)
    )

    if (is.null(interactions) || nrow(interactions) == 0L) {
      cli::cli_warn("No interactions found above score threshold {score_threshold}.")
      return(.evi_empty_ppi())
    }

    .evi_build_ppi_graph(interactions, mapped, node_attrs)
  })
}

#' Add drug-target pharmacological edges to a PPI graph
#'
#' Inserts bridge edges between a set of drug target genes and any genes
#' already present in the network. Unlike rbiopatterns' `bpg_add_drug_edges()`,
#' this function is agnostic to the drug: it accepts any target vector and
#' any interaction tibble as inputs.
#'
#' The function does not hardcode gene-gene bridges. Instead, it looks for
#' target genes already present in the graph (direct targets) and optionally
#' uses a `bridges` tibble to define indirect connections.
#'
#' @param graph An `igraph` object, typically from [evi_string_network()].
#' @param drug_targets Character vector of drug target gene symbols.
#' @param interaction_score Numeric in \[0, 1\]. Confidence weight assigned
#'   to pharmacological edges. Default `0.9`.
#' @param bridges Tibble with columns `target` and `gene`, defining
#'   known functional connections between drug targets and network genes.
#'   If `NULL` (default), only direct target-gene edges are added (i.e.,
#'   targets already present in the graph get `node_type = "drug_target"`
#'   with no new edges).
#'
#' @return The input `igraph` with:
#'   \itemize{
#'     \item New drug target nodes (if not already in graph) with
#'       `node_type = "drug_target"`.
#'     \item New edges with `edge_type = "pharmacological"` and the
#'       specified `interaction_score` as `weight`.
#'   }
#' @export
#'
#' @examples
#' demo  <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                              package = "bioeviR"))
#' g_ppi <- demo$net$graph
#'
#' # Targets already in the network: just update node_type
#' g_drug <- evi_drug_targets(g_ppi, drug_targets = "PTGS2")
#' table(igraph::V(g_drug)$node_type)
#'
#' # Targets outside the network with explicit bridge table
#' bridges <- tibble::tibble(
#'   target = c("SIGMAR1", "SIGMAR1"),
#'   gene   = c("TNF",     "TGFB1")
#' )
#' g_drug <- evi_drug_targets(
#'   g_ppi,
#'   drug_targets      = "SIGMAR1",
#'   interaction_score = 0.85,
#'   bridges           = bridges
#' )
#' "SIGMAR1" %in% igraph::V(g_drug)$name
evi_drug_targets <- function(graph,
                              drug_targets,
                              interaction_score = 0.9,
                              bridges           = NULL) {
  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.")
  }
  drug_targets <- .evi_validate_genes(drug_targets)

  existing_nodes <- igraph::V(graph)$name

  # --- Mark targets already in the graph ---------------------------------
  targets_present <- intersect(drug_targets, existing_nodes)
  if (length(targets_present) > 0L) {
    igraph::V(graph)$node_type[
      igraph::V(graph)$name %in% targets_present
    ] <- "drug_target"
    cli::cli_inform(
      "{length(targets_present)} target{?s} already in graph, marked as drug_target: {.val {targets_present}}"
    )
  }

  # --- Add new target nodes ----------------------------------------------
  targets_new <- setdiff(drug_targets, existing_nodes)
  if (length(targets_new) > 0L) {
    graph <- igraph::add_vertices(
      graph,
      nv    = length(targets_new),
      name  = targets_new,
      node_type = rep("drug_target", length(targets_new))
    )
    cli::cli_inform(
      "Added {length(targets_new)} new drug target node{?s}: {.val {targets_new}}"
    )
  }

  # --- Add bridge edges from tibble ------------------------------------
  if (!is.null(bridges)) {
    if (!all(c("target", "gene") %in% names(bridges))) {
      cli::cli_abort(
        "{.arg bridges} must have columns {.field target} and {.field gene}."
      )
    }

    # Only keep bridges where the gene is in the graph
    all_nodes   <- igraph::V(graph)$name
    valid_bridges <- bridges[
      bridges$target %in% drug_targets &
      bridges$gene   %in% all_nodes, ,
      drop = FALSE
    ]

    if (nrow(valid_bridges) > 0L) {
      # Build complete edge table: existing + new pharmacological
      existing_el <- igraph::as_data_frame(graph, what = "edges")

      new_el <- tibble::tibble(
        from            = valid_bridges$target,
        to              = valid_bridges$gene,
        weight          = interaction_score,
        combined_score  = as.integer(interaction_score * 1000L),
        escore          = NA_real_,
        dscore          = NA_real_,
        tscore          = NA_real_,
        ascore          = NA_real_,
        nscore          = NA_real_,
        edge_type       = "pharmacological"
      )

      # Align columns
      for (col in setdiff(names(existing_el), names(new_el))) {
        new_el[[col]] <- NA
      }
      for (col in setdiff(names(new_el), names(existing_el))) {
        existing_el[[col]] <- NA
      }

      all_edges <- dplyr::bind_rows(existing_el, new_el)

      node_df <- igraph::as_data_frame(graph, what = "vertices")

      graph <- igraph::graph_from_data_frame(
        d        = all_edges,
        directed = FALSE,
        vertices = node_df
      )
      graph <- igraph::simplify(
        graph,
        remove.multiple = TRUE,
        remove.loops    = TRUE,
        edge.attr.comb  = list(weight = "max", edge_type = "first",
                               combined_score = "max", .default = "first")
      )

      cli::cli_inform(
        "Added {nrow(valid_bridges)} pharmacological edge{?s}."
      )
    } else {
      cli::cli_warn(
        "No valid bridge edges: check that target and gene symbols match nodes in graph."
      )
    }
  }

  graph
}

#' Compute network proximity between drug targets and disease genes
#'
#' Calculates the mean shortest path distance between a set of drug
#' target nodes and a set of disease gene nodes in the network, following
#' the proximity measure of Guney et al. (2016). Returns both the raw
#' distance and a z-score relative to a null distribution of random
#' node sets of the same sizes.
#'
#' Distances are topological: each edge counts as one step. Edge `weight`
#' in bioeviR graphs is a confidence score (higher is better evidence), so
#' it is not used as a path length.
#'
#' @param graph An `igraph` object (typically from [evi_string_network()]).
#' @param drug_targets Character vector of drug target gene symbols.
#' @param disease_genes Character vector of disease gene symbols.
#' @param n_permutations Integer. Number of random permutations for
#'   z-score calculation. Default `1000L`.
#' @param seed Integer. Random seed for reproducibility. Default `42L`.
#'   The seed applies only inside this call: the caller's random number
#'   stream is restored on exit.
#'
#' @return A named list with:
#'   \describe{
#'     \item{distance}{Mean shortest path from targets to disease genes.}
#'     \item{z_score}{Z-score relative to permutation null.}
#'     \item{p_value}{Empirical p-value (proportion of permutations
#'       with distance <= observed).}
#'     \item{null_mean}{Mean of null distribution.}
#'     \item{null_sd}{SD of null distribution.}
#'   }
#' @export
#'
#' @references
#' Guney E, et al. (2016). Network-based in silico drug efficacy screening.
#' *Nature Communications*, 7, 10331. \doi{10.1038/ncomms10331}
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' # Proximity of a JAK2 inhibitor's target to an inflammatory gene module
#' prox <- evi_network_proximity(
#'   graph          = demo$net$graph,
#'   drug_targets   = "JAK2",
#'   disease_genes  = c("TNF", "IL6", "IL1B", "NFKB1"),
#'   n_permutations = 200L
#' )
#' prox$distance
#' prox$z_score
evi_network_proximity <- function(graph,
                                   drug_targets,
                                   disease_genes,
                                   n_permutations = 1000L,
                                   seed           = 42L) {
  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.")
  }

  g_und     <- igraph::as_undirected(graph, mode = "collapse")
  all_nodes <- igraph::V(g_und)$name

  targets_in  <- intersect(drug_targets,  all_nodes)
  disease_in  <- intersect(disease_genes, all_nodes)

  if (length(targets_in) == 0L) {
    cli::cli_abort("None of {.arg drug_targets} are present in the graph.")
  }
  if (length(disease_in) == 0L) {
    cli::cli_abort("None of {.arg disease_genes} are present in the graph.")
  }

  observed <- .evi_mean_proximity(g_und, targets_in, disease_in)

  withr::local_seed(seed)
  n_nodes <- igraph::vcount(g_und)
  nt      <- length(targets_in)
  nd      <- length(disease_in)

  null_dist <- vapply(seq_len(n_permutations), function(i) {
    rand_t <- sample(all_nodes, nt)
    rand_d <- sample(all_nodes, nd)
    .evi_mean_proximity(g_und, rand_t, rand_d)
  }, numeric(1L))

  null_dist <- null_dist[is.finite(null_dist)]
  mu        <- mean(null_dist)
  sigma     <- stats::sd(null_dist)
  z         <- if (sigma > 0) (observed - mu) / sigma else NA_real_
  p_val     <- mean(null_dist <= observed)

  list(
    distance  = observed,
    z_score   = z,
    p_value   = p_val,
    null_mean = mu,
    null_sd   = sigma
  )
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' Build igraph from STRINGdb interactions and mapped gene table
#' @noRd
.evi_build_ppi_graph <- function(interactions, mapped, node_attrs = NULL) {
  id_to_gene <- stats::setNames(mapped$gene, mapped$STRING_id)

  interactions$from_gene <- id_to_gene[interactions$from]
  interactions$to_gene   <- id_to_gene[interactions$to]
  interactions <- interactions[
    !is.na(interactions$from_gene) & !is.na(interactions$to_gene), ,
    drop = FALSE
  ]

  if (nrow(interactions) == 0L) {
    cli::cli_warn("No inter-gene interactions remain after symbol mapping.")
    return(.evi_empty_ppi())
  }

  # Build edge tibble with all available STRING subscores
  subscore_cols <- c("escore", "dscore", "tscore", "ascore", "nscore")
  edge_df <- tibble::tibble(
    from           = interactions$from_gene,
    to             = interactions$to_gene,
    weight         = interactions$combined_score / 1000,
    combined_score = as.integer(interactions$combined_score),
    edge_type      = "PPI"
  )
  for (col in subscore_cols) {
    edge_df[[col]] <- if (col %in% names(interactions)) {
      interactions[[col]] / 1000
    } else {
      NA_real_
    }
  }

  # Build vertex tibble
  node_df <- tibble::tibble(
    name      = mapped$gene,
    string_id = mapped$STRING_id,
    node_type = "gene"
  )

  # Attach optional extra vertex attributes
  if (!is.null(node_attrs)) {
    for (attr_name in names(node_attrs)) {
      attr_vec <- node_attrs[[attr_name]]
      node_df[[attr_name]] <- attr_vec[node_df$name]
    }
  }

  g <- igraph::graph_from_data_frame(
    d        = edge_df,
    directed = FALSE,
    vertices = node_df
  )

  g <- igraph::simplify(
    g,
    remove.multiple = TRUE,
    remove.loops    = TRUE,
    edge.attr.comb  = list(
      weight         = "max",
      combined_score = "max",
      edge_type      = "first",
      .default       = "first"
    )
  )
  g <- .evi_repair_edge_attrs(g)

  cli::cli_inform(
    "PPI network: {igraph::vcount(g)} nodes, {igraph::ecount(g)} edges."
  )
  g
}

#' Restore edge attributes that `simplify()` collapsed to NULL
#'
#' `igraph::simplify()` drops the *value* of an edge attribute that is
#' entirely `NA` while leaving its *name* registered. The result is a
#' malformed graph: `as_data_frame()` reports the column in `names()` but
#' `[[` returns `NULL`, which breaks `dplyr::bind_rows()` downstream.
#' STRING leaves the subscores empty whenever it does not return them, so
#' this is the common case, not an edge case.
#' @noRd
.evi_repair_edge_attrs <- function(g) {
  n <- igraph::ecount(g)
  for (a in igraph::edge_attr_names(g)) {
    v <- igraph::edge_attr(g, a)
    if (length(v) != n) {
      g <- igraph::set_edge_attr(g, a, value = rep(NA_real_, n))
    }
  }
  g
}

#' Compute mean shortest path proximity between two node sets
#' @noRd
.evi_mean_proximity <- function(graph, set_a, set_b) {
  # For each node in set_a, find minimum distance to any node in set_b.
  # weights = NA: edge `weight` is a confidence score, not a length, and
  # igraph would otherwise use it as one, making well-supported edges
  # count as longer paths.
  dists <- igraph::distances(graph, v = set_a, to = set_b, weights = NA)
  min_dists <- apply(dists, 1L, min)
  mean(min_dists[is.finite(min_dists)])
}

#' Empty PPI igraph with correct attribute schema
#' @noRd
.evi_empty_ppi <- function() {
  g <- igraph::make_empty_graph(n = 0L, directed = FALSE)
  g
}
