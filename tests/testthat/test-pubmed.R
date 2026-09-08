# -------------------------------------------------------------------------
# tests/testthat/test-pubmed.R
# -------------------------------------------------------------------------
# Los tests que requieren red están marcados con skip_if_offline().
# Los tests de lógica interna usan datos sintéticos y no requieren red.
# -------------------------------------------------------------------------

# ---- evi_cooccurrence() -------------------------------------------------

test_that("evi_cooccurrence() returns a symmetric matrix", {
  abs <- tibble::tibble(
    gene     = c("TNF", "IL6", "TNF",  "STAT3"),
    pmid     = c("1",   "1",   "2",    "2"),
    title    = rep("", 4),
    abstract = c(
      "TNF and IL6 are both present",   # pmid 1: TNF + IL6
      "TNF and IL6 are both present",
      "TNF and STAT3 interact",          # pmid 2: TNF + STAT3
      "TNF and STAT3 interact"
    )
  )

  mat <- evi_cooccurrence(abs, genes = c("TNF", "IL6", "STAT3"))

  expect_true(is.matrix(mat))
  expect_equal(dim(mat), c(3L, 3L))
  expect_equal(rownames(mat), c("TNF", "IL6", "STAT3"))

  # Symmetry
  expect_equal(mat["TNF", "IL6"],   mat["IL6",   "TNF"])
  expect_equal(mat["TNF", "STAT3"], mat["STAT3", "TNF"])

  # Diagonal must be 0
  expect_true(all(diag(mat) == 0L))
})

test_that("evi_cooccurrence() counts co-occurrences correctly", {
  # pmid 1 and pmid 2 both mention TNF + IL6 -> count should be 2
  abs <- tibble::tibble(
    gene     = c("TNF", "IL6", "TNF",  "IL6"),
    pmid     = c("1",   "1",   "2",    "2"),
    title    = rep("", 4),
    abstract = c(
      "TNF and IL6 signaling",
      "TNF and IL6 signaling",
      "IL6 activates TNF pathway",
      "IL6 activates TNF pathway"
    )
  )

  mat <- evi_cooccurrence(abs, genes = c("TNF", "IL6"))
  expect_equal(mat["TNF", "IL6"], 2L)
})

test_that("evi_cooccurrence() returns 0 when genes never co-occur", {
  abs <- tibble::tibble(
    gene     = c("TNF",            "IL6"),
    pmid     = c("1",              "2"),   # different abstracts
    title    = rep("", 2),
    abstract = c("TNF only here",  "IL6 only here")
  )
  mat <- evi_cooccurrence(abs, genes = c("TNF", "IL6"))
  expect_equal(mat["TNF", "IL6"], 0L)
})

test_that("evi_cooccurrence() with normalize = TRUE returns values in [0, 1]", {
  abs <- tibble::tibble(
    gene     = c("TNF", "IL6", "TNF",  "IL6"),
    pmid     = c("1",   "1",   "2",    "2"),
    title    = rep("", 4),
    abstract = c(rep("TNF and IL6 co-occur", 4))
  )
  mat <- evi_cooccurrence(abs, genes = c("TNF", "IL6"), normalize = TRUE)
  expect_true(all(mat >= 0 & mat <= 1))
  expect_equal(unname(diag(mat)), c(0, 0))
})

# ---- evi_cooc_to_edges() ------------------------------------------------

test_that("evi_cooc_to_edges() returns correct tibble structure", {
  mat <- matrix(
    c(0L, 3L, 1L,
      3L, 0L, 0L,
      1L, 0L, 0L),
    nrow = 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C"))
  )

  edges <- evi_cooc_to_edges(mat, min_cooc = 1)

  expect_s3_class(edges, "tbl_df")
  expect_named(edges, c("from", "to", "weight"))
  expect_equal(nrow(edges), 2L)   # A-B and A-C
})

test_that("evi_cooc_to_edges() respects min_cooc threshold", {
  mat <- matrix(
    c(0L, 5L, 1L,
      5L, 0L, 0L,
      1L, 0L, 0L),
    nrow = 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C"))
  )

  edges_high <- evi_cooc_to_edges(mat, min_cooc = 3)
  expect_equal(nrow(edges_high), 1L)   # only A-B passes

  edges_none <- evi_cooc_to_edges(mat, min_cooc = 10)
  expect_equal(nrow(edges_none), 0L)
})

test_that("evi_cooc_to_edges() handles matrix with fewer than 2 genes", {
  mat <- matrix(0L, nrow = 1, dimnames = list("A", "A"))
  edges <- evi_cooc_to_edges(mat)
  expect_equal(nrow(edges), 0L)
})

test_that("evi_cooc_to_edges() returns no duplicate pairs", {
  mat <- matrix(
    c(0L, 2L, 2L, 0L),
    nrow = 2, dimnames = list(c("A", "B"), c("A", "B"))
  )
  edges <- evi_cooc_to_edges(mat)
  expect_equal(nrow(edges), 1L)  # only upper triangle
})

# ---- Internal helpers ---------------------------------------------------

test_that(".evi_pubmed_cache_key() produces different keys for different inputs", {
  k1 <- bioeviR:::.evi_pubmed_cache_key("TNF", NULL, 50, NULL)
  k2 <- bioeviR:::.evi_pubmed_cache_key("IL6", NULL, 50, NULL)
  k3 <- bioeviR:::.evi_pubmed_cache_key("TNF", "Inflammation", 50, NULL)

  expect_false(k1 == k2)
  expect_false(k1 == k3)
  expect_true(grepl("^pubmed_", k1))
})

test_that(".evi_jaccard() values are in [0, 1]", {
  mat <- matrix(
    c(0L, 4L, 2L,
      4L, 0L, 1L,
      2L, 1L, 0L),
    nrow = 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C"))
  )
  j <- bioeviR:::.evi_jaccard(mat)
  off_diag <- j[upper.tri(j) | lower.tri(j)]
  expect_true(all(off_diag >= 0 & off_diag <= 1))
})

# ---- Network integration (evi_pipeline uses pubmed output) --------------

test_that("evi_cooc_to_edges() output integrates with evi_edge()", {
  mat <- matrix(
    c(0L, 3L, 3L, 0L),
    nrow = 2, dimnames = list(c("TNF", "IL6"), c("TNF", "IL6"))
  )
  edges_raw <- evi_cooc_to_edges(mat, min_cooc = 1)

  evi_edges <- evi_edge(
    source           = edges_raw$from,
    target           = edges_raw$to,
    relationship     = "cooccurrence",
    evidence_type    = "literature",
    evidence_source  = "PubMed",
    confidence_score = bioeviR:::.evi_normalize(edges_raw$weight)
  )

  expect_s3_class(evi_edges, "tbl_df")
  expect_equal(nrow(evi_edges), 1L)
  expect_true(evi_edges$confidence_score >= 0 &&
              evi_edges$confidence_score <= 1)
})

# ---- Network call tests (require internet) ------------------------------

test_that("evi_pubmed_search() returns correct schema for known genes", {
  skip_if_offline()
  skip_on_cran()

  result <- evi_skip_if_service_down(
    evi_pubmed_search(
      genes       = c("TNF", "IL6"),
      max_results = 5L,
      verbose     = FALSE
    ),
    service = "PubMed"
  )

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("gene", "pmid", "title", "abstract"))
  expect_true(nrow(result) > 0)
  expect_true(all(result$gene %in% c("TNF", "IL6")))
  expect_true(all(nchar(result$pmid) > 0))
})

test_that("evi_pubmed_search() returns empty tibble for nonsense gene", {
  skip_if_offline()
  skip_on_cran()

  result <- suppressWarnings(
    evi_pubmed_search(
      genes       = "XYZXYZXYZ_NOTREAL",
      max_results = 5L,
      verbose     = FALSE
    )
  )

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 0L)
})

test_that("evi_pubmed_search() accepts date_range filter", {
  skip_if_offline()
  skip_on_cran()

  result <- evi_pubmed_search(
    genes       = "TNF",
    max_results = 5L,
    date_range  = c("2023/01/01", "2023/12/31"),
    verbose     = FALSE
  )

  expect_s3_class(result, "tbl_df")
  # At minimum, schema is correct even if no results in range
  expect_named(result, c("gene", "pmid", "title", "abstract"))
})

test_that("evi_pubmed_search() rejects malformed date_range", {
  expect_error(
    evi_pubmed_search(
      genes      = "TNF",
      date_range = "2023-01-01",   # not length-2
      verbose    = FALSE
    ),
    class = "rlang_error"
  )
})

test_that("evi_mesh_terms() returns correct schema", {
  skip_if_offline()
  skip_on_cran()

  result <- evi_skip_if_service_down(
    evi_mesh_terms(c("TNF", "IL6")),
    service = "PubMed"
  )

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("gene", "mesh_term"))
  expect_true(nrow(result) > 0)
})
