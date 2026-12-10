# -------------------------------------------------------------------------
# bioeviR: orquestador principal evi_pipeline()
# -------------------------------------------------------------------------

#' Run the full bioeviR evidence integration pipeline
#'
#' Executes one or more evidence integration steps and returns a populated
#' [evi_network()] object. Each step can be activated independently;
#' the output of each step is stored in the corresponding layer slot and
#' logged in `$evidence_log`.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param id Character. Optional analysis identifier passed to
#'   [evi_network()]. If `NULL`, a timestamp-based ID is generated.
#' @param mesh_terms Character vector. MeSH terms for PubMed query context.
#'   Example: `c("Inflammation", "NF-kappa B")`.
#' @param string_score Integer. STRING combined score threshold (0-1000).
#'   Default: `evi_get_option("string_score")` (700).
#' @param jaspar_score Numeric. JASPAR TFBS minimum relative score (%).
#'   Default: `evi_get_option("jaspar_score")` (85).
#' @param cooc_min Integer. Minimum co-occurrence count for edge inclusion.
#'   Default: 2.
#' @param community_method Character. Community detection algorithm passed
#'   to [evi_topology()]. One of `"louvain"`, `"walktrap"`. Default:
#'   `"louvain"`.
#' @param tf_scope Character. Which JASPAR TFs enter the network and the
#'   evidence log: `"gene_set"` (default, only TFs among `genes`) or
#'   `"all"`. See [evi_build_network()]. The regulatory layer always keeps
#'   every binding site found.
#' @param steps Character vector. Pipeline steps to execute. Any subset of:
#'   `c("literature", "functional", "ppi", "regulatory", "network")`.
#'   Default: all five steps.
#'
#' @return An [evi_network()] object with populated layers, integrated
#'   graph, topology metrics, and a complete `evidence_log`.
#' @export
#'
#' @examplesIf interactive()
#' genes <- c(
#'   "TNF", "IL6", "IL1B", "IL10", "IFNG",
#'   "STAT3", "STAT1", "NFKB1", "RELA", "IRF1",
#'   "PTGS2", "NOS2", "MMP9", "CCL2", "SOCS3"
#' )
#'
#' # PPI + topology only (fastest run)
#' net <- evi_pipeline(genes, steps = c("ppi", "network"))
#' print(net)
#' summary(net)
#'
#' # Full pipeline
#' net <- evi_pipeline(
#'   genes        = genes,
#'   mesh_terms   = c("Inflammation", "NF-kappa B"),
#'   string_score = 700,
#'   jaspar_score = 85
#' )
evi_pipeline <- function(genes,
                          id               = NULL,
                          mesh_terms       = NULL,
                          string_score     = evi_get_option("string_score"),
                          jaspar_score     = evi_get_option("jaspar_score"),
                          cooc_min         = 2L,
                          community_method = "louvain",
                          tf_scope         = c("gene_set", "all"),
                          steps            = c("literature", "functional",
                                               "ppi", "regulatory",
                                               "network")) {
  tf_scope <- match.arg(tf_scope)

  valid_steps <- c("literature", "functional", "ppi", "regulatory", "network")
  unknown     <- setdiff(steps, valid_steps)
  if (length(unknown) > 0) {
    cli::cli_abort(
      "Unknown steps: {.val {unknown}}. Valid: {.val {valid_steps}}"
    )
  }

  net <- evi_network(genes = genes, id = id)

  cli::cli_rule("bioeviR pipeline :: {net$id}")
  cli::cli_inform(
    "Genes: {length(net$genes)} | Steps: {paste(steps, collapse = ' -> ')}"
  )

  # ---- Step 1: Literature ------------------------------------------------
  if ("literature" %in% steps) {
    cli::cli_h2("[1/5] Literature mining (PubMed)")
    abstracts <- evi_pubmed_search(
      genes      = net$genes,
      mesh_terms = mesh_terms
    )
    cooc_mat  <- evi_cooccurrence(abstracts, genes = net$genes)
    cooc_edges <- evi_cooc_to_edges(cooc_mat, min_cooc = cooc_min)

    evidence_edges <- NULL
    if (nrow(cooc_edges) > 0) {
      evidence_edges <- evi_edge(
        source           = cooc_edges$from,
        target           = cooc_edges$to,
        relationship     = "cooccurrence",
        evidence_type    = "literature",
        evidence_source  = "PubMed",
        confidence_score = .evi_normalize(cooc_edges$weight)
      )
    }

    net <- evi_add_layer(
      net, "literature",
      data  = list(abstracts = abstracts, cooc_mat = cooc_mat),
      edges = evidence_edges
    )
    cli::cli_inform("  Abstracts: {nrow(abstracts)} | Co-occurrence edges: {nrow(cooc_edges)}")
  }

  # ---- Step 2: Functional annotation ------------------------------------
  if ("functional" %in% steps) {
    cli::cli_h2("[2/5] Functional annotation (GO + UniProt)")
    go_ann      <- evi_annotate_go(net$genes)
    uniprot_ann <- evi_annotate_uniprot(net$genes)

    net <- evi_add_layer(
      net, "functional",
      data = list(go = go_ann, uniprot = uniprot_ann)
    )
    cli::cli_inform(
      "  GO terms: {nrow(go_ann)} | UniProt entries: {nrow(uniprot_ann)}"
    )
  }

  # ---- Step 3: PPI -------------------------------------------------------
  if ("ppi" %in% steps) {
    cli::cli_h2("[3/5] Protein-protein interactions (STRING v12)")
    g_ppi <- evi_string_network(net$genes, score_threshold = string_score)

    ppi_edges <- NULL
    if (!is.null(g_ppi) && igraph::ecount(g_ppi) > 0) {
      el <- igraph::as_data_frame(g_ppi, what = "edges")
      ppi_edges <- evi_edge(
        source           = el$from,
        target           = el$to,
        relationship     = "PPI",
        evidence_type    = "ppi",
        evidence_source  = "STRING_v12",
        confidence_score = el$weight
      )
    }

    net <- evi_add_layer(net, "ppi", data = g_ppi, edges = ppi_edges)
    cli::cli_inform(
      "  Nodes: {igraph::vcount(g_ppi)} | Edges: {igraph::ecount(g_ppi)}"
    )
  }

  # ---- Step 4: Regulatory (JASPAR2024) -----------------------------------
  if ("regulatory" %in% steps) {
    cli::cli_h2("[4/5] TF-target regulatory layer (JASPAR2024)")
    grn <- evi_scan_jaspar(net$genes, min_score = jaspar_score)

    # One evidence record per TF-gene pair, matching the network edges.
    # rel_score is already a proportion in [0, 1].
    reg_edges <- NULL
    n_pairs   <- 0L
    scoped <- .evi_scope_grn(grn, tf_scope, genes = net$genes)
    if (!is.null(scoped) && nrow(scoped) > 0) {
      pairs     <- .evi_grn_pairs(scoped)
      n_pairs   <- nrow(pairs)
      reg_edges <- evi_edge(
        source           = pairs$tf,
        target           = pairs$target_gene,
        relationship     = "TF_target",
        evidence_type    = "regulatory",
        evidence_source  = "JASPAR2024",
        confidence_score = pairs$rel_score
      )
    }

    net <- evi_add_layer(net, "regulatory", data = grn, edges = reg_edges)
    cli::cli_inform(
      "  Binding sites: {nrow(grn)} | Unique TFs: {length(unique(grn$tf))} | TF-target pairs in the network ({tf_scope}): {n_pairs}"
    )
  }

  # ---- Step 5: Network integration + topology ----------------------------
  if ("network" %in% steps) {
    cli::cli_h2("[5/5] Network integration + topology")

    cooc_mat <- if (!is.null(net$layers$literature)) {
      net$layers$literature$cooc_mat
    } else {
      NULL
    }

    net$graph <- evi_build_network(
      ppi_graph = net$layers$ppi,
      # Scope against net$genes here, as for the evidence log above, so the
      # graph and the log hold the same TF-target pairs even if some
      # promoters could not be retrieved; "all" then adds no filter.
      grn_table = .evi_scope_grn(net$layers$regulatory, tf_scope,
                                 genes = net$genes),
      cooc_mat  = cooc_mat,
      cooc_min  = cooc_min,
      tf_scope  = "all"
    )

    net$topology <- evi_topology(
      net$graph,
      community_method = community_method
    )

    cli::cli_inform(c(
      "  Nodes: {igraph::vcount(net$graph)}",
      "  Edges: {igraph::ecount(net$graph)}",
      "  Evidence log: {nrow(net$evidence_log)} records",
      "  Hubs: {paste(net$topology$hubs, collapse = ', ')}"
    ))
  }

  cli::cli_rule("Pipeline complete")
  net
}
