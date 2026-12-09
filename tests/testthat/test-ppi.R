# -------------------------------------------------------------------------
# tests/testthat/test-ppi.R
# -------------------------------------------------------------------------
# Tests de lógica interna usan grafos sintéticos (sin red).
# Tests de API están marcados con skip_if_offline() + skip_on_cran().
# -------------------------------------------------------------------------

# ---- Helpers: synthetic igraph for offline tests -----------------------

.make_test_graph <- function() {
  igraph::graph_from_data_frame(
    d = tibble::tibble(
      from           = c("TNF",  "TNF",  "IL6",  "IL6",   "STAT3"),
      to             = c("IL6",  "STAT3","STAT3","NFKB1", "NFKB1"),
      weight         = c(0.9,    0.8,    0.85,   0.7,     0.75),
      combined_score = c(900L,   800L,   850L,   700L,    750L),
      edge_type      = rep("PPI", 5)
    ),
    directed = FALSE,
    vertices = tibble::tibble(
      name      = c("TNF", "IL6", "STAT3", "NFKB1"),
      string_id = paste0("9606.ENSP0000000000", 1:4),
      node_type = rep("gene", 4)
    )
  )
}

# ---- evi_drug_targets() ------------------------------------------------

test_that("evi_drug_targets() marks existing node as drug_target", {
  g    <- .make_test_graph()
  g2   <- evi_drug_targets(g, drug_targets = "TNF")
  type <- igraph::V(g2)$node_type[igraph::V(g2)$name == "TNF"]
  expect_equal(type, "drug_target")
})

test_that("evi_drug_targets() adds new node for external target", {
  g  <- .make_test_graph()
  g2 <- evi_drug_targets(g, drug_targets = "SIGMAR1")
  expect_true("SIGMAR1" %in% igraph::V(g2)$name)
  type <- igraph::V(g2)$node_type[igraph::V(g2)$name == "SIGMAR1"]
  expect_equal(type, "drug_target")
})

test_that("evi_drug_targets() adds bridge edges from tibble", {
  g <- .make_test_graph()
  bridges <- tibble::tibble(
    target = c("SIGMAR1", "SIGMAR1"),
    gene   = c("TNF",     "IL6")
  )
  g2 <- evi_drug_targets(
    g,
    drug_targets      = "SIGMAR1",
    interaction_score = 0.85,
    bridges           = bridges
  )

  # Node added
  expect_true("SIGMAR1" %in% igraph::V(g2)$name)

  # Edges added
  el     <- igraph::as_data_frame(g2, what = "edges")
  pharma <- el[el$edge_type == "pharmacological", ]
  expect_equal(nrow(pharma), 2L)
  expect_true(all(pharma$weight == 0.85))
})

test_that("evi_drug_targets() warns when bridge genes not in graph", {
  g <- .make_test_graph()
  bridges <- tibble::tibble(
    target = "SIGMAR1",
    gene   = "NONEXISTENT_GENE"
  )
  expect_warning(
    evi_drug_targets(g, drug_targets = "SIGMAR1", bridges = bridges)
  )
})

test_that("evi_drug_targets() errors on malformed bridges tibble", {
  g <- .make_test_graph()
  bad_bridges <- tibble::tibble(from = "SIGMAR1", to = "TNF")  # wrong cols
  expect_error(
    evi_drug_targets(g, drug_targets = "SIGMAR1", bridges = bad_bridges),
    class = "rlang_error"
  )
})

test_that("evi_drug_targets() errors on non-igraph input", {
  expect_error(
    evi_drug_targets(list(), drug_targets = "TNF"),
    class = "rlang_error"
  )
})

test_that("evi_drug_targets() does not duplicate edges for existing targets", {
  g  <- .make_test_graph()
  n_edges_before <- igraph::ecount(g)
  g2 <- evi_drug_targets(g, drug_targets = "TNF")
  expect_equal(igraph::ecount(g2), n_edges_before)
})

# ---- evi_network_proximity() -------------------------------------------

test_that("evi_network_proximity() returns correct structure", {
  g <- .make_test_graph()
  result <- evi_network_proximity(
    graph         = g,
    drug_targets  = "STAT3",
    disease_genes = c("TNF", "IL6"),
    n_permutations = 100L,
    seed           = 42L
  )

  expect_type(result, "list")
  expect_named(result, c("distance", "z_score", "p_value",
                         "null_mean", "null_sd"))
  expect_true(is.numeric(result$distance))
  expect_true(result$distance >= 0)
  expect_true(result$p_value >= 0 & result$p_value <= 1)
})

test_that("evi_network_proximity() counts edges, not confidence weights", {
  # Path A - B - C - D - E with confidence weights well below 1. Treating
  # weight as a length would give A -> D = 0.3 instead of 3 steps.
  g <- igraph::graph_from_data_frame(
    d = data.frame(from   = c("A", "B", "C", "D"),
                   to     = c("B", "C", "D", "E"),
                   weight = c(0.1, 0.1, 0.1, 0.1)),
    directed = FALSE
  )
  result <- evi_network_proximity(g, drug_targets = "A",
                                  disease_genes = "D",
                                  n_permutations = 20L)
  expect_identical(result$distance, 3)
})

test_that("evi_network_proximity() leaves the caller's RNG state untouched", {
  g <- .make_test_graph()
  set.seed(1)
  before <- get(".Random.seed", envir = globalenv())
  evi_network_proximity(g, drug_targets = "STAT3",
                        disease_genes = c("TNF", "IL6"),
                        n_permutations = 50L, seed = 42L)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("evi_network_proximity() is reproducible for a given seed", {
  g   <- .make_test_graph()
  run <- function() {
    evi_network_proximity(g, drug_targets = "STAT3",
                          disease_genes = c("TNF", "IL6"),
                          n_permutations = 50L, seed = 7L)
  }
  expect_identical(run(), run())
})

test_that("evi_network_proximity() errors when targets not in graph", {
  g <- .make_test_graph()
  expect_error(
    evi_network_proximity(
      graph         = g,
      drug_targets  = "NONEXISTENT",
      disease_genes = "TNF"
    ),
    class = "rlang_error"
  )
})

test_that("evi_network_proximity() errors when disease genes not in graph", {
  g <- .make_test_graph()
  expect_error(
    evi_network_proximity(
      graph         = g,
      drug_targets  = "TNF",
      disease_genes = "NONEXISTENT"
    ),
    class = "rlang_error"
  )
})

test_that(".evi_mean_proximity() returns finite value for connected nodes", {
  g <- .make_test_graph()
  d <- bioeviR:::.evi_mean_proximity(g, c("TNF"), c("NFKB1"))
  expect_true(is.finite(d))
  expect_true(d >= 1)
})

# ---- Internal graph builder -------------------------------------------

test_that(".evi_empty_ppi() returns an igraph", {
  g <- bioeviR:::.evi_empty_ppi()
  expect_true(inherits(g, "igraph"))
  expect_equal(igraph::vcount(g), 0L)
  expect_equal(igraph::ecount(g), 0L)
})

# ---- API tests (require internet) -------------------------------------

test_that("evi_string_network() returns correct structure for known genes", {
  skip_if_offline()
  skip_on_cran()

  g <- evi_string_network(
    genes           = c("TNF", "IL6", "STAT3", "NFKB1"),
    score_threshold = 700L
  )

  expect_true(inherits(g, "igraph"))
  expect_true(igraph::vcount(g) > 0L)
  expect_true(igraph::ecount(g) > 0L)

  # Vertex attributes
  expect_true("name"      %in% igraph::vertex_attr_names(g))
  expect_true("string_id" %in% igraph::vertex_attr_names(g))
  expect_true("node_type" %in% igraph::vertex_attr_names(g))

  # Edge attributes
  expect_true("weight"         %in% igraph::edge_attr_names(g))
  expect_true("combined_score" %in% igraph::edge_attr_names(g))
  expect_true("edge_type"      %in% igraph::edge_attr_names(g))

  # Weights normalized to [0, 1]
  expect_true(all(igraph::E(g)$weight >= 0 & igraph::E(g)$weight <= 1))

  # All edge_type are "PPI"
  expect_true(all(igraph::E(g)$edge_type == "PPI"))
})

test_that("evi_string_network() warns and returns empty graph for unknown genes", {
  skip_if_offline()
  skip_on_cran()

  g <- suppressWarnings(
    evi_string_network(
      genes           = "XYZXYZXYZ_NOTREAL",
      score_threshold = 400L
    )
  )

  expect_true(inherits(g, "igraph"))
  expect_equal(igraph::vcount(g), 0L)
})

test_that("evi_string_network() node_attrs attaches correctly", {
  skip_if_offline()
  skip_on_cran()

  g <- evi_string_network(
    genes      = c("TNF", "IL6", "STAT3"),
    node_attrs = list(module = c(TNF = "M1", IL6 = "M1", STAT3 = "M2"))
  )

  expect_true("module" %in% igraph::vertex_attr_names(g))
  m <- igraph::V(g)$module[igraph::V(g)$name == "TNF"]
  expect_equal(m, "M1")
})
