# -------------------------------------------------------------------------
# bioeviR: módulo red
# Network integration, topology analysis, export
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Network integration
# -------------------------------------------------------------------------

#' Build an integrated multilayer biological network
#'
#' Combines up to three evidence layers into a single `igraph` object:
#' PPI (STRING), TF-target (JASPAR), and gene co-occurrence (PubMed).
#' Each edge retains its `edge_type` attribute. When the same gene pair
#' appears in multiple layers, edges are kept distinct (not collapsed)
#' unless `simplify_multi = TRUE`, in which case the maximum-weight edge
#' is retained and `edge_type` records the highest-confidence source.
#'
#' @param ppi_graph `igraph` from [evi_string_network()]. Can be `NULL`.
#' @param grn_table Tibble from [evi_scan_jaspar()]. Can be `NULL`. Binding
#'   sites of the same TF on the same gene become a single edge, with the
#'   best site's `rel_score` as `weight` and the number of sites as edge
#'   attribute `n_sites`.
#' @param cooc_mat Matrix from [evi_cooccurrence()]. Can be `NULL`.
#' @param cooc_min Numeric. Minimum co-occurrence count for edge inclusion.
#'   Default `2`.
#' @param directed Logical. If `TRUE`, the integrated graph is directed
#'   (PPI edges become bidirectional arcs). Default `FALSE`.
#' @param simplify_multi Logical. If `TRUE`, collapses parallel edges
#'   between the same node pair, keeping `weight = max` and
#'   `edge_type = first`. If `FALSE` (default), parallel edges from
#'   different layers are preserved.
#' @param tf_scope Character. Which TFs from `grn_table` enter the network.
#'   `"gene_set"` (default) keeps only TFs that are themselves among the
#'   scanned genes, so the regulatory layer links genes of the set.
#'   `"all"` keeps every JASPAR TF: motif matches are so common that about
#'   800 TFs reach each promoter, and they then dominate the network and
#'   its topology. Use `"all"` to explore candidate external regulators;
#'   [evi_tf_summary()] on the `evi_scan_jaspar()` result ranks them without
#'   adding them to the graph. TF names are upper-cased so that
#'   mouse-derived matrix names (`"Irf1"`) match gene symbols; heterodimer
#'   matrices (`"FOS::JUN"`) are only kept with `"all"`.
#'
#' @return An `igraph` with vertex attributes `name`, `node_type` and
#'   edge attributes `weight`, `edge_type`, `evidence_source`.
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' # Literature layer only: gene pairs co-mentioned in at least 20 abstracts
#' g_net <- evi_build_network(cooc_mat = demo$cooc, cooc_min = 20L)
#' igraph::vcount(g_net)
#' table(igraph::E(g_net)$edge_type)
evi_build_network <- function(ppi_graph      = NULL,
                               grn_table      = NULL,
                               cooc_mat       = NULL,
                               cooc_min       = 2L,
                               directed       = FALSE,
                               simplify_multi = FALSE,
                               tf_scope       = c("gene_set", "all")) {
  tf_scope   <- match.arg(tf_scope)
  edge_list  <- list()
  all_nodes  <- character()
  node_types <- character()

  # --- PPI layer ----------------------------------------------------------
  if (!is.null(ppi_graph) && igraph::ecount(ppi_graph) > 0L) {
    el <- igraph::as_data_frame(ppi_graph, what = "edges")
    el <- el[, intersect(names(el), c("from", "to", "weight",
                                       "edge_type", "combined_score",
                                       "escore", "dscore", "tscore",
                                       "ascore", "nscore"))]
    # A graph whose edge attribute was collapsed to NULL by simplify()
    # yields a data frame with the column named but absent, which makes
    # bind_rows() abort. Keep only columns that actually hold values.
    el <- el[, vapply(el, function(x) length(x) == nrow(el), logical(1L)),
             drop = FALSE]
    if (!"edge_type" %in% names(el)) el$edge_type <- "PPI"
    if (!"weight"    %in% names(el)) el$weight    <- 1.0
    el$evidence_source <- "STRING_v12"
    edge_list[["ppi"]] <- el

    vdf <- igraph::as_data_frame(ppi_graph, what = "vertices")
    all_nodes  <- union(all_nodes, vdf$name)
    nt         <- stats::setNames(
      vdf$node_type %||% rep("gene", nrow(vdf)),
      vdf$name
    )
    node_types <- .evi_update_node_types(node_types, nt)
  }

  # --- GRN layer (TF-target) ---------------------------------------------
  # Which TFs enter the network: see .evi_scope_grn()
  grn_table <- .evi_scope_grn(grn_table, tf_scope)
  if (!is.null(grn_table) && nrow(grn_table) > 0L) {
    # One edge per TF-gene pair, not per binding site: see .evi_grn_pairs()
    pairs  <- .evi_grn_pairs(grn_table)
    grn_el <- tibble::tibble(
      from            = pairs$tf,
      to              = pairs$target_gene,
      weight          = pairs$rel_score,   # already in [0,1]
      edge_type       = "TF_target",
      evidence_source = "JASPAR2024",
      n_sites         = pairs$n_sites
    )

    edge_list[["grn"]] <- grn_el
    all_nodes <- union(all_nodes, c(grn_el$from, grn_el$to))

    tf_nodes <- unique(grn_el$from)
    nt_grn   <- stats::setNames(
      dplyr::if_else(
        union(grn_el$from, grn_el$to) %in% tf_nodes, "TF", "gene"
      ),
      union(grn_el$from, grn_el$to)
    )
    node_types <- .evi_update_node_types(node_types, nt_grn)
  }

  # --- Co-occurrence layer -----------------------------------------------
  if (!is.null(cooc_mat)) {
    cooc_edges <- evi_cooc_to_edges(cooc_mat, min_cooc = cooc_min)
    if (nrow(cooc_edges) > 0L) {
      max_w <- max(cooc_edges$weight, na.rm = TRUE)
      cooc_el <- tibble::tibble(
        from            = cooc_edges$from,
        to              = cooc_edges$to,
        weight          = cooc_edges$weight / max_w,
        edge_type       = "cooccurrence",
        evidence_source = "PubMed"
      )
      edge_list[["cooc"]] <- cooc_el
      all_nodes <- union(all_nodes, c(cooc_el$from, cooc_el$to))
    }
  }

  if (length(edge_list) == 0L) {
    cli::cli_warn("No edges available to build a network.")
    return(igraph::make_empty_graph(n = 0L, directed = directed))
  }

  all_edges <- dplyr::bind_rows(edge_list)

  # Build node table with type precedence: drug_target > TF > gene
  node_df <- tibble::tibble(name = all_nodes) |>
    dplyr::mutate(
      node_type = dplyr::coalesce(node_types[.data$name], "gene")
    )

  g <- igraph::graph_from_data_frame(
    d        = all_edges,
    directed = directed,
    vertices = node_df
  )

  if (simplify_multi) {
    g <- igraph::simplify(
      g,
      remove.multiple = TRUE,
      remove.loops    = TRUE,
      edge.attr.comb  = list(
        weight          = "max",
        edge_type       = "first",
        evidence_source = "concat",
        .default        = "first"
      )
    ) |> igraph::simplify(remove.loops = TRUE)
  } else {
    g <- igraph::simplify(g, remove.multiple = FALSE, remove.loops = TRUE)
  }

  cli::cli_inform(
    "Integrated network: {igraph::vcount(g)} nodes, {igraph::ecount(g)} edges."
  )
  cli::cli_inform(
    "  Edge types: {paste(names(table(igraph::E(g)$edge_type)), collapse = ', ')}"
  )
  g
}

# -------------------------------------------------------------------------
# Topology
# -------------------------------------------------------------------------

#' Compute per-node centrality metrics
#'
#' Calculates degree, betweenness, closeness, eigenvector centrality and
#' local clustering coefficient for all nodes. The graph is treated as
#' undirected and simple: parallel edges from different evidence layers
#' between the same pair count once, so `degree` never exceeds the number
#' of distinct neighbours.
#'
#' Distance-based metrics (betweenness, closeness) are topological, i.e.
#' unweighted. Edge `weight` in bioeviR is a confidence score, where higher
#' means stronger evidence; feeding it to igraph as a distance would make
#' well-supported edges count as longer paths.
#'
#' @param graph An `igraph` object.
#' @param normalize Logical. Normalize betweenness and closeness to
#'   \[0, 1\]. Default `TRUE`.
#'
#' @return A [tibble::tibble()] with columns: `name`, `degree`,
#'   `betweenness`, `closeness`, `eigenvector`, `clustering_coef`,
#'   sorted by descending `degree`. Vertex attributes `node_type` and
#'   `module` are included when present.
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' head(evi_centrality(demo$net$graph))
evi_centrality <- function(graph, normalize = TRUE) {
  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.")
  }
  if (igraph::vcount(graph) == 0L) {
    cli::cli_warn("Graph is empty.")
    return(.evi_empty_centrality_tibble())
  }

  g_und <- .evi_simple_undirected(graph)

  deg     <- igraph::degree(g_und)
  btw     <- igraph::betweenness(g_und, normalized = normalize, weights = NA)
  cls     <- igraph::closeness(g_und,   normalized = normalize, weights = NA)
  eig     <- tryCatch(
    igraph::eigen_centrality(g_und)$vector,
    error = function(e) rep(NA_real_, igraph::vcount(g_und))
  )
  clust_c <- igraph::transitivity(g_und, type = "local")

  out <- tibble::tibble(
    name            = igraph::V(g_und)$name,
    degree          = as.integer(deg),
    betweenness     = btw,
    closeness       = cls,
    eigenvector     = eig,
    clustering_coef = clust_c
  )

  if (!is.null(igraph::V(g_und)$node_type)) {
    out$node_type <- igraph::V(g_und)$node_type
  }
  if (!is.null(igraph::V(g_und)$module)) {
    out$module <- igraph::V(g_und)$module
  }

  dplyr::arrange(out, dplyr::desc(.data$degree))
}

#' Detect communities in a network
#'
#' Runs a community detection algorithm on the undirected version of the
#' graph and returns the membership vector and modularity score.
#'
#' @param graph An `igraph` object.
#' @param method Character. Algorithm to use. One of `"louvain"`,
#'   `"walktrap"`, `"leiden"`. Default `"louvain"`. `"leiden"` requires
#'   the `leiden` package; falls back to `"louvain"` if unavailable.
#' @param seed Integer. Random seed for reproducible Louvain/Leiden runs.
#'   Default `42L`. The seed applies only inside this call: the caller's
#'   random number stream is restored on exit.
#'
#' @return A named list with:
#'   \describe{
#'     \item{membership}{Named integer vector: community ID per node.}
#'     \item{n_communities}{Integer. Number of communities detected.}
#'     \item{modularity}{Numeric. Modularity score Q.}
#'     \item{method}{Character. Algorithm used.}
#'   }
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' comm <- evi_communities(demo$net$graph, method = "louvain")
#' comm$n_communities
#' comm$modularity
evi_communities <- function(graph,
                              method = c("louvain", "walktrap", "leiden"),
                              seed   = 42L) {
  method <- match.arg(method)

  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.")
  }
  if (igraph::vcount(graph) == 0L) {
    cli::cli_warn("Graph is empty.")
    return(list(membership = integer(), n_communities = 0L,
                modularity = NA_real_, method = method))
  }

  g_und <- .evi_simple_undirected(graph)

  withr::local_seed(seed)
  comm <- switch(method,
    louvain  = igraph::cluster_louvain(g_und),
    walktrap = igraph::cluster_walktrap(g_und),
    # cluster_leiden() ships with igraph itself; the standalone {leiden}
    # package is unrelated and not needed here.
    leiden   = igraph::cluster_leiden(g_und)
  )

  mem <- igraph::membership(comm)
  list(
    membership    = mem,
    n_communities = max(mem),
    modularity    = igraph::modularity(comm),
    method        = method
  )
}

#' Compute full network topology
#'
#' Orchestrates [evi_centrality()], [evi_communities()], global metrics,
#' hub detection and scale-free test into a single topology report.
#'
#' @param graph An `igraph` object.
#' @param community_method Character. Passed to [evi_communities()].
#'   Default `"louvain"`.
#' @param normalize Logical. Passed to [evi_centrality()]. Default `TRUE`.
#' @param hub_sd_factor Numeric. Nodes with degree > mean + `hub_sd_factor`
#'   * SD are classified as hubs. Default `2`.
#' @param seed Integer. Passed to [evi_communities()]. Default `42L`.
#'
#' @return A named list with:
#'   \describe{
#'     \item{nodes}{Tibble from [evi_centrality()] with community column
#'       appended.}
#'     \item{global}{Named numeric vector of global metrics.}
#'     \item{communities}{Output of [evi_communities()].}
#'     \item{hubs}{Character vector of hub gene names.}
#'     \item{scale_free}{Output of [evi_scale_free_test()].}
#'   }
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' top <- evi_topology(demo$net$graph)
#' top$hubs
#' top$global
#' top$communities$modularity
evi_topology <- function(graph,
                          community_method = "louvain",
                          normalize        = TRUE,
                          hub_sd_factor    = 2,
                          seed             = 42L) {
  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.")
  }
  if (igraph::vcount(graph) == 0L) {
    cli::cli_warn("Graph is empty.")
    return(NULL)
  }

  g_und <- .evi_simple_undirected(graph)
  deg   <- igraph::degree(g_und)

  # --- Node metrics -------------------------------------------------------
  nodes <- evi_centrality(graph, normalize = normalize)

  # --- Communities --------------------------------------------------------
  comm  <- evi_communities(graph, method = community_method, seed = seed)
  nodes$module <- comm$membership[nodes$name]

  # --- Global metrics -----------------------------------------------------
  global <- c(
    nodes           = igraph::vcount(g_und),
    edges           = igraph::ecount(g_und),
    density         = igraph::edge_density(g_und),
    avg_degree      = mean(deg),
    avg_clustering  = igraph::transitivity(g_und, type = "average"),
    diameter        = igraph::diameter(g_und, unconnected = TRUE,
                                       weights = NA),
    avg_path_length = igraph::mean_distance(g_und, unconnected = TRUE,
                                            weights = NA),
    n_components    = igraph::count_components(g_und),
    modularity      = comm$modularity,
    n_communities   = comm$n_communities
  )

  # --- Hubs ---------------------------------------------------------------
  hub_threshold <- mean(deg) + hub_sd_factor * stats::sd(deg)
  hubs          <- names(deg[deg > hub_threshold])

  # --- Scale-free ---------------------------------------------------------
  sf <- evi_scale_free_test(graph)

  cli::cli_inform(c(
    "Topology computed:",
    "  Nodes: {global['nodes']} | Edges: {global['edges']}",
    "  Density: {round(global['density'], 4)}",
    "  Communities ({community_method}): {comm$n_communities} (Q={round(comm$modularity, 3)})",
    "  Hub genes ({length(hubs)}): {paste(hubs, collapse = ', ')}",
    "  Scale-free (R\u00b2={round(sf$R_squared, 3)}, threshold 0.85): {sf$is_scale_free}"
  ))

  list(
    nodes       = nodes,
    global      = global,
    communities = comm,
    hubs        = hubs,
    scale_free  = sf
  )
}

#' Test for scale-free topology via power-law degree distribution
#'
#' Fits a linear model to the log-log degree distribution. Networks with
#' \eqn{R^2 > 0.85}{R^2 > 0.85} and a negative exponent
#' \eqn{\gamma}{gamma} in the range \[2, 3\] are
#' consistent with scale-free topology.
#'
#' @param graph An `igraph` object OR a numeric degree vector.
#' @param plot Logical. If `TRUE`, prints a log-log degree distribution
#'   plot. Default `FALSE`.
#'
#' @return A list with `R_squared`, `gamma` (power-law exponent, positive),
#'   and `is_scale_free` (logical, \eqn{R^2 > 0.85}{R^2 > 0.85}).
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' # A 22-gene panel is far too small to be scale-free
#' sf <- evi_scale_free_test(demo$net$graph)
#' sf$R_squared
#' sf$gamma
#'
#' # A numeric degree vector works too
#' evi_scale_free_test(igraph::degree(igraph::sample_pa(500, m = 2)))$gamma
evi_scale_free_test <- function(graph, plot = FALSE) {
  deg <- if (inherits(graph, "igraph")) {
    igraph::degree(.evi_simple_undirected(graph))
  } else {
    as.numeric(graph)
  }

  deg    <- deg[deg > 0L]
  t_deg  <- table(deg)
  x      <- log10(as.numeric(names(t_deg)))
  y      <- log10(as.numeric(t_deg))

  if (length(x) < 3L) {
    return(list(R_squared = NA_real_, gamma = NA_real_,
                is_scale_free = FALSE))
  }

  fit   <- stats::lm(y ~ x)
  r2    <- summary(fit)$r.squared
  gamma <- -stats::coef(fit)[["x"]]
  is_sf <- r2 > 0.85

  if (isTRUE(plot)) {
    graphics::plot(x, y,
      xlab = "log10(degree)",
      ylab = "log10(frequency)",
      main = sprintf("Scale-free test (R\u00b2=%.3f, \u03b3=%.2f)", r2, gamma)
    )
    graphics::abline(fit, col = "firebrick", lwd = 2)
  }

  list(R_squared = r2, gamma = gamma, is_scale_free = is_sf)
}

# -------------------------------------------------------------------------
# Export
# -------------------------------------------------------------------------

#' Export a network to GML format
#'
#' Writes an `igraph` object to GML (Graph Modelling Language), compatible
#' with Cytoscape, Gephi, and yEd. Vertex and edge attribute names are
#' sanitized for GML compliance. Optionally appends topology metrics and
#' community membership as vertex attributes before writing.
#'
#' The function returns the sanitized graph invisibly, enabling piping:
#' `evi_export_gml(g, "net.gml") |> evi_topology()`.
#'
#' @param graph An `igraph` object.
#' @param file Character. Output path. If `NULL`, a timestamped filename
#'   is generated in the working directory.
#' @param add_topology Logical. Append `degree`, `betweenness`, and
#'   `closeness` as vertex attributes. Default `TRUE`.
#' @param community_method Character or `NULL`. Append community membership
#'   as a `community` vertex attribute. `NULL` skips this step. Default
#'   `"louvain"`.
#' @param overwrite Logical. If `FALSE`, errors when `file` exists.
#'   Default `TRUE`.
#'
#' @return Invisibly returns the sanitized `igraph` written to disk.
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' out <- tempfile(fileext = ".gml")
#' evi_export_gml(demo$net$graph, file = out)
#' file.exists(out)
evi_export_gml <- function(graph,
                             file             = NULL,
                             add_topology     = TRUE,
                             community_method = "louvain",
                             overwrite        = TRUE) {
  .evi_check_igraph(graph)

  if (is.null(file)) {
    ts   <- format(Sys.time(), "%Y%m%d_%H%M%S")
    file <- paste0("bioeviR_network_", igraph::vcount(graph),
                   "n_", ts, ".gml")
    cli::cli_inform("Output file: {.file {file}}")
  }
  if (!overwrite && file.exists(file)) {
    cli::cli_abort(
      "File {.file {file}} already exists. Use {.code overwrite = TRUE}."
    )
  }

  g <- .evi_attach_topology_attrs(graph, add_topology, community_method)
  g <- .evi_sanitize_gml_attrs(g)

  igraph::write_graph(
    g, file = file, format = "gml",
    id = seq_len(igraph::vcount(g))
  )
  if (!file.exists(file)) cli::cli_abort("Failed to write {.file {file}}.")

  cli::cli_inform(c(
    "GML exported:",
    "  File:   {.file {file}} ({round(file.info(file)$size/1024, 1)} KB)",
    "  Nodes:  {igraph::vcount(g)}",
    "  Edges:  {igraph::ecount(g)}"
  ))
  invisible(g)
}

#' Export a network to GraphML format
#'
#' Writes an `igraph` to GraphML (XML-based), the preferred format for
#' Cytoscape workflows that need typed attributes. All attributes are
#' preserved without sanitization (GraphML supports typed values natively).
#'
#' @param graph An `igraph` object.
#' @param file Character. Output path. If `NULL`, a timestamped filename
#'   is generated.
#' @param overwrite Logical. Default `TRUE`.
#'
#' @return Invisibly returns `graph`.
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' out <- tempfile(fileext = ".graphml")
#' evi_export_graphml(demo$net$graph, file = out)
#' file.exists(out)
evi_export_graphml <- function(graph, file = NULL, overwrite = TRUE) {
  .evi_check_igraph(graph)

  if (is.null(file)) {
    ts   <- format(Sys.time(), "%Y%m%d_%H%M%S")
    file <- paste0("bioeviR_network_", igraph::vcount(graph),
                   "n_", ts, ".graphml")
  }
  if (!overwrite && file.exists(file)) {
    cli::cli_abort("File {.file {file}} already exists.")
  }

  igraph::write_graph(graph, file = file, format = "graphml")
  cli::cli_inform(
    "GraphML exported: {.file {file}} ({igraph::vcount(graph)} nodes, {igraph::ecount(graph)} edges)"
  )
  invisible(graph)
}

#' Export evi_network result tables as named list of tibbles
#'
#' Extracts selected data layers from an `evi_network` object into a
#' named list of tibbles. Each element can be written to CSV with
#' `lapply(out, write.csv, row.names = FALSE)`.
#'
#' @param net An [evi_network()] object.
#' @param include Character vector. Layers to export. Any subset of:
#'   `c("go", "uniprot", "grn", "topology_nodes", "topology_global",
#'   "evidence_log")`. Default: all.
#'
#' @return Named list of tibbles. Missing or `NULL` layers are silently
#'   omitted.
#' @export
#'
#' @examples
#' demo <- readRDS(system.file("extdata", "inflammation_demo.rds",
#'                             package = "bioeviR"))
#' tables <- evi_export_tables(demo$net,
#'   include = c("go", "uniprot", "topology_nodes"))
#' vapply(tables, nrow, integer(1))
#'
#' # Write each table to CSV, e.g. for a manuscript supplement
#' out_dir <- tempdir()
#' for (nm in names(tables)) {
#'   utils::write.csv(tables[[nm]],
#'                    file = file.path(out_dir, paste0("bioeviR_", nm, ".csv")),
#'                    row.names = FALSE)
#' }
evi_export_tables <- function(net,
                               include = c("go", "uniprot", "grn",
                                           "topology_nodes",
                                           "topology_global",
                                           "evidence_log")) {
  evi_validate(net)
  out <- list()

  if ("go" %in% include && !is.null(net$layers$functional$go)) {
    out$go <- net$layers$functional$go
  }
  if ("uniprot" %in% include && !is.null(net$layers$functional$uniprot)) {
    out$uniprot <- net$layers$functional$uniprot
  }
  if ("grn" %in% include && !is.null(net$layers$regulatory)) {
    out$grn <- net$layers$regulatory
  }
  if ("topology_nodes" %in% include && !is.null(net$topology)) {
    out$topology_nodes <- net$topology$nodes
  }
  if ("topology_global" %in% include && !is.null(net$topology)) {
    g <- net$topology$global
    out$topology_global <- tibble::tibble(
      metric = names(g),
      value  = as.numeric(g)
    )
  }
  if ("evidence_log" %in% include && nrow(net$evidence_log) > 0L) {
    out$evidence_log <- net$evidence_log
  }

  cli::cli_inform(
    "Exported {length(out)} table{?s}: {paste(names(out), collapse = ', ')}"
  )
  out
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' Null-coalescing operator
#' @noRd
`%||%` <- function(a, b) if (!is.null(a)) a else b

#' Update node type vector with precedence: drug_target > TF > gene
#' @noRd
.evi_update_node_types <- function(existing, new_types) {
  precedence <- c(drug_target = 3L, TF = 2L, gene = 1L)
  for (nm in names(new_types)) {
    if (!nm %in% names(existing)) {
      existing[nm] <- new_types[nm]
    } else {
      old_p <- precedence[existing[nm]] %||% 0L
      new_p <- precedence[new_types[nm]] %||% 0L
      if (new_p > old_p) existing[nm] <- new_types[nm]
    }
  }
  existing
}

#' Validate igraph input
#' @noRd
.evi_check_igraph <- function(graph, call = rlang::caller_env()) {
  if (!inherits(graph, "igraph")) {
    cli::cli_abort("{.arg graph} must be an igraph object.", call = call)
  }
  if (igraph::vcount(graph) == 0L) {
    cli::cli_abort("Graph is empty.", call = call)
  }
  invisible(graph)
}

#' Attach degree/betweenness/closeness and community as vertex attributes
#' @noRd
.evi_attach_topology_attrs <- function(graph, add_topology,
                                        community_method) {
  g     <- graph
  g_und <- .evi_simple_undirected(g)

  if (isTRUE(add_topology)) {
    igraph::V(g)$degree      <- igraph::degree(g_und)
    igraph::V(g)$betweenness <- round(
      igraph::betweenness(g_und, normalized = TRUE, weights = NA), 6L
    )
    igraph::V(g)$closeness <- round(
      igraph::closeness(g_und, normalized = TRUE, weights = NA), 6L
    )
  }

  if (!is.null(community_method)) {
    community_method <- match.arg(community_method, c("louvain", "walktrap"))
    comm <- switch(community_method,
      louvain  = igraph::cluster_louvain(g_und),
      walktrap = igraph::cluster_walktrap(g_und)
    )
    igraph::V(g)$community <- as.integer(igraph::membership(comm))
  }
  g
}

#' Sanitize igraph attributes for GML spec compliance
#'
#' GML requires: attribute names alphanumeric+underscore (no leading digit),
#' attribute values character/integer/double (no NA, logical, list, factor).
#'
#' @noRd
.evi_sanitize_gml_attrs <- function(g) {
  for (a in igraph::vertex_attr_names(g)) {
    clean <- .evi_clean_attr_name(a)
    val   <- .evi_clean_attr_value(igraph::vertex_attr(g, a))
    if (clean != a) g <- igraph::delete_vertex_attr(g, a)
    g <- igraph::set_vertex_attr(g, clean, value = val)
  }
  if ("id" %in% igraph::vertex_attr_names(g)) {
    g <- igraph::set_vertex_attr(
      g, "id",
      value = as.integer(igraph::vertex_attr(g, "id"))
    )
  }
  for (a in igraph::edge_attr_names(g)) {
    clean <- .evi_clean_attr_name(a)
    val   <- .evi_clean_attr_value(igraph::edge_attr(g, a))
    if (clean != a) g <- igraph::delete_edge_attr(g, a)
    g <- igraph::set_edge_attr(g, clean, value = val)
  }
  g
}

#' Collapse a graph to a simple undirected graph for structural metrics
#'
#' `as_undirected(mode = "collapse")` only merges the two arcs of a directed
#' pair; on a graph that is already undirected it leaves parallel edges in
#' place. `evi_build_network()` returns exactly such a multigraph by default
#' (one edge per evidence layer for the same gene pair), so degree, density,
#' transitivity and path lengths must be computed on a simplified copy or
#' they count the same relationship several times -- yielding, for instance,
#' a density above 1.
#' @noRd
.evi_simple_undirected <- function(graph) {
  g <- igraph::as_undirected(graph, mode = "collapse")
  igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE,
                   edge.attr.comb = list(weight = "max", .default = "first"))
}

#' Empty centrality tibble with correct schema
#' @noRd
.evi_empty_centrality_tibble <- function() {
  tibble::tibble(
    name            = character(),
    degree          = integer(),
    betweenness     = numeric(),
    closeness       = numeric(),
    eigenvector     = numeric(),
    clustering_coef = numeric()
  )
}
