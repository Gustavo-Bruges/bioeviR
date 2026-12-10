# -------------------------------------------------------------------------
# tests/testthat/test-network.R
# -------------------------------------------------------------------------

# ---- Helpers -----------------------------------------------------------

.make_ppi <- function() {
  igraph::graph_from_data_frame(
    d = tibble::tibble(
      from           = c("TNF",  "TNF",  "IL6",  "STAT3"),
      to             = c("IL6",  "STAT3","STAT3","NFKB1"),
      weight         = c(0.9,    0.8,    0.85,   0.75),
      combined_score = c(900L,   800L,   850L,   750L),
      edge_type      = rep("PPI", 4)
    ),
    directed = FALSE,
    vertices = tibble::tibble(
      name      = c("TNF", "IL6", "STAT3", "NFKB1"),
      string_id = paste0("9606.ENSP0000", 1:4),
      node_type = rep("gene", 4)
    )
  )
}

.make_grn_tbl <- function() {
  tibble::tibble(
    tf          = c("RELA", "RELA",  "SP1"),
    tf_id       = c("MA001","MA001", "MA002"),
    target_gene = c("TNF",  "IL6",   "IL6"),
    score       = c(12.0,   11.5,    10.8),
    rel_score   = c(0.92,   0.88,    0.86),
    strand      = c("+",    "-",     "+"),
    start       = c(150L,   200L,    100L),
    end         = c(165L,   215L,    115L)
  )
}

.make_cooc <- function() {
  m <- matrix(
    c(0L, 3L, 2L, 3L, 0L, 1L, 2L, 1L, 0L),
    nrow = 3,
    dimnames = list(c("TNF","IL6","STAT3"), c("TNF","IL6","STAT3"))
  )
  m
}

# ---- evi_build_network() -----------------------------------------------

test_that("evi_build_network() builds from PPI only", {
  g <- evi_build_network(ppi_graph = .make_ppi())
  expect_true(inherits(g, "igraph"))
  expect_equal(igraph::vcount(g), 4L)
  expect_true(all(igraph::E(g)$edge_type == "PPI"))
})

test_that("evi_build_network() adds GRN layer with TF nodes", {
  g <- evi_build_network(ppi_graph = .make_ppi(), grn_table = .make_grn_tbl(),
                         tf_scope = "all")
  nodes <- igraph::V(g)$name
  expect_true("RELA" %in% nodes)
  expect_true("SP1"  %in% nodes)
  tf_types <- igraph::V(g)$node_type[igraph::V(g)$name %in% c("RELA","SP1")]
  expect_true(all(tf_types == "TF"))
})

test_that("evi_build_network() adds co-occurrence layer", {
  g <- evi_build_network(
    ppi_graph = .make_ppi(),
    cooc_mat  = .make_cooc(),
    cooc_min  = 1L
  )
  edge_types <- unique(igraph::E(g)$edge_type)
  expect_true("cooccurrence" %in% edge_types)
})

test_that("evi_build_network() normalizes cooc weights to [0,1]", {
  g <- evi_build_network(
    cooc_mat = .make_cooc(),
    cooc_min = 1L
  )
  cooc_w <- igraph::E(g)$weight[igraph::E(g)$edge_type == "cooccurrence"]
  expect_true(all(cooc_w >= 0 & cooc_w <= 1))
})

test_that("evi_build_network() GRN rel_score not divided by 100", {
  g <- evi_build_network(grn_table = .make_grn_tbl(), tf_scope = "all")
  grn_w <- igraph::E(g)$weight[igraph::E(g)$edge_type == "TF_target"]
  # rel_score in grn is already in [0,1]; should stay there
  expect_true(all(grn_w >= 0 & grn_w <= 1))
  expect_true(all(grn_w > 0.5))  # values are 0.92, 0.88, 0.86
})

test_that("evi_build_network() makes one GRN edge per TF-gene pair", {
  # Three RELA sites on TNF, one on IL6: two edges, not four
  grn <- tibble::tibble(
    tf          = c("RELA", "RELA", "RELA", "RELA"),
    tf_id       = c("MA001", "MA001", "MA002", "MA001"),
    target_gene = c("TNF", "TNF", "TNF", "IL6"),
    score       = c(10, 12, 11, 9),
    rel_score   = c(0.86, 0.95, 0.90, 0.88),
    strand      = c("+", "-", "+", "+"),
    start       = c(10L, 50L, 90L, 30L),
    end         = c(20L, 60L, 100L, 40L)
  )
  g  <- evi_build_network(grn_table = grn, tf_scope = "all")
  el <- igraph::as_data_frame(g, what = "edges")
  el <- el[order(el$to), ]

  expect_equal(nrow(el), 2L)
  expect_equal(el$to, c("IL6", "TNF"))
  expect_equal(el$weight, c(0.88, 0.95))   # best site per pair
  expect_equal(el$n_sites, c(1L, 3L))
})

test_that("evi_pipeline() logs regulatory evidence on the [0, 1] scale", {
  # rel_score is a proportion; the pipeline used to divide it by 100.
  grn <- tibble::tibble(
    tf = c("RELA", "RELA", "SP1"), tf_id = c("MA001", "MA001", "MA002"),
    target_gene = c("TNF", "TNF", "IL6"), score = c(12, 10, 11),
    rel_score = c(0.95, 0.86, 0.90), strand = c("+", "-", "+"),
    start = c(10L, 50L, 30L), end = c(20L, 60L, 40L)
  )
  local_mocked_bindings(evi_scan_jaspar = function(...) grn)

  net <- suppressMessages(
    evi_pipeline(c("TNF", "IL6"), steps = c("regulatory", "network"),
                 tf_scope = "all")
  )
  log <- net$evidence_log[net$evidence_log$evidence_type == "regulatory", ]

  expect_equal(nrow(log), 2L)                       # one per TF-gene pair
  expect_equal(sort(log$confidence_score), c(0.90, 0.95))
  expect_equal(nrow(net$layers$regulatory), 3L)     # sites kept in the layer
})

# ---- tf_scope ------------------------------------------------------------

# Scanned genes (targets): SOCS3, IL6, STAT3, IRF1. STAT3 and Irf1
# (mouse-case matrix name) are among them; SP1 and the FOS::JUN
# heterodimer are not.
.make_scoped_grn <- function() {
  tibble::tibble(
    tf          = c("STAT3", "STAT3", "Irf1", "SP1", "FOS::JUN", "SP1"),
    tf_id       = c("MA0144.2", "MA0144.2", "MA0050.2", "MA0079.3",
                    "MA0099.3", "MA0079.3"),
    target_gene = c("SOCS3", "IL6", "STAT3", "IL6", "SOCS3", "IRF1"),
    score       = c(12, 11, 10, 11, 9, 10),
    rel_score   = c(0.97, 0.90, 0.91, 0.93, 0.88, 0.89),
    strand      = c("+", "-", "+", "+", "-", "+"),
    start       = c(10L, 40L, 70L, 30L, 90L, 15L),
    end         = c(20L, 50L, 80L, 40L, 100L, 25L)
  )
}

test_that("evi_build_network() keeps only gene-set TFs by default", {
  g  <- evi_build_network(grn_table = .make_scoped_grn())
  el <- igraph::as_data_frame(g, what = "edges")

  expect_setequal(paste(el$from, el$to),
                  c("STAT3 SOCS3", "STAT3 IL6", "IRF1 STAT3"))
  expect_false(any(c("SP1", "FOS::JUN") %in% igraph::V(g)$name))
})

test_that("evi_build_network() merges mouse-case TF names with the gene", {
  # Irf1 the TF must be the same node as a gene called IRF1, not a new one
  grn <- .make_scoped_grn()
  grn <- rbind(grn, transform(grn[1, ], tf = "STAT3", target_gene = "IRF1"))
  g   <- evi_build_network(grn_table = grn)

  expect_true("IRF1" %in% igraph::V(g)$name)
  expect_false("Irf1" %in% igraph::V(g)$name)
  expect_equal(igraph::degree(g, "IRF1")[[1]], 2)   # IRF1 -> STAT3, STAT3 -> IRF1
})

test_that("evi_build_network() keeps every TF with tf_scope = 'all'", {
  g <- evi_build_network(grn_table = .make_scoped_grn(), tf_scope = "all")
  expect_true(all(c("SP1", "FOS::JUN", "IRF1") %in% igraph::V(g)$name))
  expect_equal(igraph::ecount(g), 6L)
})

test_that("evi_pipeline() applies tf_scope to the graph and the log alike", {
  grn <- .make_scoped_grn()
  local_mocked_bindings(evi_scan_jaspar = function(...) grn)

  net <- suppressMessages(
    evi_pipeline(c("STAT3", "IRF1", "SOCS3", "IL6"),
                 steps = c("regulatory", "network"))
  )
  log <- net$evidence_log[net$evidence_log$evidence_type == "regulatory", ]
  el  <- igraph::as_data_frame(net$graph, what = "edges")

  expect_setequal(paste(log$source, log$target),
                  c("STAT3 SOCS3", "STAT3 IL6", "IRF1 STAT3"))
  expect_setequal(paste(el$from, el$to), paste(log$source, log$target))
  expect_equal(nrow(net$layers$regulatory), 6L)     # all sites kept
})

test_that("evi_build_network() returns empty graph when no layers", {
  g <- suppressWarnings(evi_build_network())
  expect_equal(igraph::vcount(g), 0L)
})

test_that("evi_build_network() node_type precedence: drug_target > TF > gene", {
  ppi <- .make_ppi()
  # Mark TNF as drug_target in the PPI graph
  igraph::V(ppi)$node_type[igraph::V(ppi)$name == "TNF"] <- "drug_target"

  # GRN has TNF as a target (gene role) and RELA as TF
  g <- evi_build_network(ppi_graph = ppi, grn_table = .make_grn_tbl(),
                          tf_scope = "all")

  tnf_type <- igraph::V(g)$node_type[igraph::V(g)$name == "TNF"]
  expect_equal(tnf_type, "drug_target")  # drug_target wins
})

# ---- evi_centrality() --------------------------------------------------

test_that("evi_centrality() returns correct schema", {
  g <- .make_ppi()
  c <- evi_centrality(g)

  expect_s3_class(c, "tbl_df")
  expect_true(all(c("name","degree","betweenness","closeness",
                    "eigenvector","clustering_coef") %in% names(c)))
  expect_equal(nrow(c), igraph::vcount(g))
})

test_that("evi_centrality() sorts by descending degree", {
  g <- .make_ppi()
  c <- evi_centrality(g)
  expect_true(all(diff(c$degree) <= 0L))
})

test_that("evi_centrality() returns empty tibble for empty graph", {
  g <- igraph::make_empty_graph(n = 0L)
  expect_warning(out <- evi_centrality(g))
  expect_equal(nrow(out), 0L)
})

test_that("evi_centrality() betweenness in [0,1] when normalized", {
  g <- .make_ppi()
  c <- evi_centrality(g, normalize = TRUE)
  expect_true(all(c$betweenness >= 0 & c$betweenness <= 1))
})

# ---- evi_communities() -------------------------------------------------

test_that("evi_communities() returns correct structure", {
  g <- .make_ppi()
  cm <- evi_communities(g, method = "louvain", seed = 42L)

  expect_type(cm, "list")
  expect_named(cm, c("membership", "n_communities", "modularity", "method"))
  expect_equal(length(cm$membership), igraph::vcount(g))
  expect_true(cm$modularity >= 0 & cm$modularity <= 1)
  expect_true(cm$n_communities >= 1L)
})

test_that("evi_communities() leaves the caller's RNG state untouched", {
  g <- .make_ppi()
  set.seed(1)
  before <- get(".Random.seed", envir = globalenv())
  evi_communities(g, method = "louvain", seed = 42L)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("evi_communities() is reproducible for a given seed", {
  g  <- .make_ppi()
  m1 <- evi_communities(g, method = "louvain", seed = 7L)$membership
  m2 <- evi_communities(g, method = "louvain", seed = 7L)$membership
  expect_identical(m1, m2)
})

test_that("evi_communities() walktrap runs without error", {
  g  <- .make_ppi()
  cm <- evi_communities(g, method = "walktrap")
  expect_true(cm$n_communities >= 1L)
})

test_that("evi_communities() membership names match vertex names", {
  g  <- .make_ppi()
  cm <- evi_communities(g)
  expect_true(all(names(cm$membership) %in% igraph::V(g)$name))
})

# ---- evi_topology() ----------------------------------------------------

test_that("evi_topology() returns correct structure", {
  g   <- .make_ppi()
  top <- evi_topology(g)

  expect_type(top, "list")
  expect_named(top, c("nodes", "global", "communities", "hubs",
                       "scale_free"))
  expect_s3_class(top$nodes, "tbl_df")
  expect_true(is.numeric(top$global))
  expect_true("nodes" %in% names(top$global))
  expect_true("modularity" %in% names(top$global))
})

test_that("evi_topology() community column in nodes tibble", {
  g   <- .make_ppi()
  top <- evi_topology(g)
  expect_true("module" %in% names(top$nodes))
})

test_that("evi_topology() hubs are a subset of node names", {
  g   <- .make_ppi()
  top <- evi_topology(g)
  expect_true(all(top$hubs %in% igraph::V(g)$name))
})

test_that("evi_topology() returns NULL for empty graph", {
  g <- igraph::make_empty_graph(n = 0L)
  expect_warning(out <- evi_topology(g))
  expect_null(out)
})

# ---- evi_scale_free_test() ---------------------------------------------

test_that("evi_scale_free_test() returns correct structure", {
  g  <- .make_ppi()
  sf <- evi_scale_free_test(g)

  expect_named(sf, c("R_squared", "gamma", "is_scale_free"))
  expect_type(sf$is_scale_free, "logical")
})

test_that("evi_scale_free_test() accepts degree vector", {
  deg <- c(1, 1, 2, 2, 3, 5, 8)
  sf  <- evi_scale_free_test(deg)
  expect_type(sf$R_squared, "double")
})

test_that("evi_scale_free_test() handles too-small vector gracefully", {
  sf <- evi_scale_free_test(c(1, 1))
  expect_false(sf$is_scale_free)
  expect_true(is.na(sf$R_squared))
})

# ---- evi_export_gml() --------------------------------------------------

test_that("evi_export_gml() writes a file and returns igraph", {
  g    <- .make_ppi()
  path <- tempfile(fileext = ".gml")
  out  <- evi_export_gml(g, file = path)

  expect_true(file.exists(path))
  expect_true(inherits(out, "igraph"))
  expect_gt(file.info(path)$size, 0L)
  unlink(path)
})

test_that("evi_export_gml() adds topology attributes by default", {
  g    <- .make_ppi()
  path <- tempfile(fileext = ".gml")
  out  <- evi_export_gml(g, file = path)
  expect_true("degree"      %in% igraph::vertex_attr_names(out))
  expect_true("betweenness" %in% igraph::vertex_attr_names(out))
  unlink(path)
})

test_that("evi_export_gml() errors when overwrite = FALSE and file exists", {
  g    <- .make_ppi()
  path <- tempfile(fileext = ".gml")
  evi_export_gml(g, file = path)
  expect_error(
    evi_export_gml(g, file = path, overwrite = FALSE),
    class = "rlang_error"
  )
  unlink(path)
})

# ---- evi_export_graphml() ----------------------------------------------

test_that("evi_export_graphml() writes a valid file", {
  g    <- .make_ppi()
  path <- tempfile(fileext = ".graphml")
  out  <- evi_export_graphml(g, file = path)

  expect_true(file.exists(path))
  content <- readLines(path, n = 3)
  expect_true(any(grepl("graphml", content, ignore.case = TRUE)))
  unlink(path)
})

# ---- evi_export_tables() -----------------------------------------------

test_that("evi_export_tables() returns named list of tibbles", {
  net <- evi_network(genes = c("TNF", "IL6", "STAT3"))

  # Populate topology manually
  g_ppi          <- .make_ppi()
  net$graph      <- g_ppi
  net$topology   <- evi_topology(g_ppi)

  tables <- evi_export_tables(
    net,
    include = c("topology_nodes", "topology_global")
  )

  expect_type(tables, "list")
  expect_true("topology_nodes"  %in% names(tables))
  expect_true("topology_global" %in% names(tables))
  expect_s3_class(tables$topology_nodes,  "tbl_df")
  expect_s3_class(tables$topology_global, "tbl_df")
  expect_named(tables$topology_global, c("metric", "value"))
})

test_that("evi_export_tables() silently omits NULL layers", {
  net    <- evi_network(genes = "TNF")
  tables <- evi_export_tables(net, include = c("go", "uniprot"))
  expect_equal(length(tables), 0L)
})

# ---- Internal helpers --------------------------------------------------

test_that(".evi_update_node_types() respects precedence", {
  existing <- c(TNF = "gene", RELA = "TF")
  new_t    <- c(TNF = "drug_target", RELA = "gene", IL6 = "gene")
  result   <- bioeviR:::.evi_update_node_types(existing, new_t)

  expect_equal(result[["TNF"]],  "drug_target")  # drug_target > gene
  expect_equal(result[["RELA"]], "TF")            # TF > gene
  expect_equal(result[["IL6"]],  "gene")          # new node added
})

test_that(".evi_sanitize_gml_attrs() cleans NA and special chars", {
  g <- .make_ppi()
  igraph::V(g)$test_attr <- c(NA, "ok", NA, "fine")
  g2 <- bioeviR:::.evi_sanitize_gml_attrs(g)
  vals <- igraph::V(g2)$test_attr
  expect_false(any(is.na(vals)))
  expect_true(all(vals %in% c("", "ok", "fine")))
})
