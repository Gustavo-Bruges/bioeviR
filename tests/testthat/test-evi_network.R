# -------------------------------------------------------------------------
# tests/testthat/test-evi_network.R
# -------------------------------------------------------------------------

test_that("evi_network() creates a valid object", {
  net <- evi_network(genes = c("TNF", "IL6", "STAT3"))

  expect_s3_class(net, "evi_network")
  expect_equal(net$genes, c("TNF", "IL6", "STAT3"))
  expect_true(grepl("^evi_", net$id))
  expect_s3_class(net$created_at, "POSIXct")
  expect_named(net$layers,
               c("literature", "regulatory", "ppi", "functional", "pharmacological"))
  expect_true(all(vapply(net$layers, is.null, logical(1))))
  expect_null(net$graph)
  expect_null(net$topology)
  expect_equal(nrow(net$evidence_log), 0)
})

test_that("evi_network() normalizes gene input", {
  net <- evi_network(genes = c("tnf", "  il6  ", "TNF"))  # lowercase + duplicate
  expect_equal(net$genes, c("TNF", "IL6"))
})

test_that("evi_network() rejects non-character input", {
  expect_error(evi_network(genes = 1:5), class = "rlang_error")
})

test_that("evi_network() rejects empty gene vector", {
  expect_error(evi_network(genes = character(0)), class = "rlang_error")
})

test_that("evi_network() accepts a custom id", {
  net <- evi_network(genes = "TNF", id = "my_analysis_01")
  expect_equal(net$id, "my_analysis_01")
})

test_that("evi_validate() passes on valid object", {
  net <- evi_network(genes = "TNF")
  expect_invisible(evi_validate(net))
})

test_that("evi_validate() fails on non-evi_network", {
  expect_error(evi_validate(list(a = 1)), class = "rlang_error")
})

test_that("evi_validate() fails on malformed object (missing slot)", {
  net <- evi_network(genes = "TNF")
  net$layers <- NULL
  expect_error(evi_validate(net), class = "rlang_error")
})

test_that("evi_edge() produces correct tibble structure", {
  e <- evi_edge(
    source           = "TNF",
    target           = "IL6",
    relationship     = "cooccurrence",
    evidence_type    = "literature",
    evidence_source  = "PubMed",
    confidence_score = 0.7
  )
  expect_s3_class(e, "tbl_df")
  expect_named(e, c("source", "target", "relationship",
                    "evidence_type", "evidence_source",
                    "confidence_score", "timestamp"))
  expect_equal(e$source, "TNF")
  expect_equal(e$confidence_score, 0.7)
})

test_that("evi_node() produces correct tibble structure", {
  n <- evi_node(symbol = "TNF", uniprot_id = "P01375", node_type = "gene")
  expect_s3_class(n, "tbl_df")
  expect_equal(n$symbol, "TNF")
  expect_equal(n$node_type, "gene")
})

test_that("evi_add_layer() stores data and appends evidence_log", {
  net <- evi_network(genes = c("TNF", "IL6"))
  fake_data  <- tibble::tibble(a = 1:3)
  fake_edges <- evi_edge(
    source           = c("TNF", "IL6"),
    target           = c("IL6", "TNF"),
    relationship     = "cooccurrence",
    evidence_type    = "literature",
    evidence_source  = "PubMed",
    confidence_score = c(0.6, 0.6)
  )

  net2 <- evi_add_layer(net, "literature", data = fake_data, edges = fake_edges)

  expect_equal(net2$layers$literature, fake_data)
  expect_equal(nrow(net2$evidence_log), 2)
  expect_equal(net2$evidence_log$source, c("TNF", "IL6"))
})

test_that("evi_add_layer() rejects invalid layer name", {
  net <- evi_network(genes = "TNF")
  expect_error(evi_add_layer(net, "invalid_layer", data = NULL))
})

test_that("evi_add_layer() warns on malformed edges tibble", {
  net <- evi_network(genes = "TNF")
  bad_edges <- tibble::tibble(source = "TNF", target = "IL6")  # missing cols
  expect_warning(
    evi_add_layer(net, "literature", data = NULL, edges = bad_edges)
  )
})

test_that("print.evi_network() runs without error", {
  net <- evi_network(genes = c("TNF", "IL6", "STAT3"))
  expect_output(print(net), "bioeviR")
})

test_that("summary.evi_network() runs without error", {
  net <- evi_network(genes = c("TNF", "IL6", "STAT3"))
  expect_output(summary(net), "bioeviR")
})

# -------------------------------------------------------------------------
# tests/testthat/test-utils.R
# -------------------------------------------------------------------------

test_that(".evi_validate_genes() normalizes and deduplicates", {
  result <- bioeviR:::.evi_validate_genes(c("tnf", "IL6", "tnf"))
  expect_equal(result, c("TNF", "IL6"))
})

test_that(".evi_normalize() maps to [0, 1]", {
  x <- c(2, 4, 6, 8, 10)
  n <- bioeviR:::.evi_normalize(x)
  expect_equal(min(n), 0)
  expect_equal(max(n), 1)
})

test_that(".evi_normalize() handles constant vector", {
  x <- c(5, 5, 5)
  expect_equal(bioeviR:::.evi_normalize(x), c(1, 1, 1))
})

test_that(".evi_batch() splits correctly", {
  x      <- 1:45
  batches <- bioeviR:::.evi_batch(x, n = 20)
  expect_equal(length(batches), 3)
  expect_equal(unname(lengths(batches)), c(20, 20, 5))
})

test_that("evi_set_options() sets and evi_get_option() retrieves", {
  original <- evi_get_option("string_score")
  evi_set_options(string_score = 800)
  expect_equal(evi_get_option("string_score"), 800)
  # Restore
  evi_set_options(string_score = original)
})

test_that("evi_set_options() warns on unknown option", {
  expect_warning(evi_set_options(unknown_opt = TRUE))
})
