# -------------------------------------------------------------------------
# tests/testthat/test-regulatory.R
# -------------------------------------------------------------------------
# Tests de lógica interna usan datos sintéticos (sin red ni Bioconductor).
# Tests de API están marcados con skip_if_offline() + skip_on_cran().
# -------------------------------------------------------------------------

# ---- Helper: synthetic GRN tibble --------------------------------------

.make_grn <- function() {
  tibble::tibble(
    tf          = c("RELA", "RELA", "SP1",  "SP1",  "IRF1",  "STAT3"),
    tf_id       = c("MA001", "MA001", "MA002", "MA002", "MA003", "MA004"),
    target_gene = c("TNF",  "IL6",  "TNF",  "IL6",  "IL6",   "SOCS3"),
    score       = c(12.1,   11.5,   10.8,   9.9,    10.2,    13.0),
    rel_score   = c(0.92,   0.88,   0.85,   0.86,   0.87,    0.95),
    strand      = c("+",    "-",    "+",    "+",    "+",     "-"),
    start       = c(150L,   200L,   100L,   300L,   250L,    180L),
    end         = c(165L,   215L,   115L,   315L,   265L,    195L)
  )
}

# ---- evi_shared_tfs() --------------------------------------------------

test_that("evi_shared_tfs() returns TFs shared between two genes", {
  grn    <- .make_grn()
  shared <- evi_shared_tfs(grn, "TNF", "IL6")

  expect_s3_class(shared, "tbl_df")
  # RELA and SP1 both target TNF and IL6
  shared_tf_names <- unique(shared$tf)
  expect_true("RELA" %in% shared_tf_names)
  expect_true("SP1"  %in% shared_tf_names)
  # IRF1 targets only IL6, STAT3 only SOCS3
  expect_false("IRF1"  %in% shared_tf_names)
  expect_false("STAT3" %in% shared_tf_names)
})

test_that("evi_shared_tfs() is case-insensitive", {
  grn    <- .make_grn()
  shared <- evi_shared_tfs(grn, "tnf", "il6")
  expect_true(nrow(shared) > 0L)
})

test_that("evi_shared_tfs() returns empty tibble when no overlap", {
  grn    <- .make_grn()
  shared <- evi_shared_tfs(grn, "SOCS3", "TNF")
  expect_equal(nrow(shared), 0L)
  expect_named(shared, c("tf", "tf_id", "target_gene", "score",
                          "rel_score", "strand", "start", "end"))
})

test_that("evi_shared_tfs() returns results sorted by rel_score desc", {
  grn    <- .make_grn()
  shared <- evi_shared_tfs(grn, "TNF", "IL6")
  expect_true(all(diff(shared$rel_score) <= 0))
})

# ---- evi_tf_summary() --------------------------------------------------

test_that("evi_tf_summary() returns correct structure", {
  grn <- .make_grn()
  s   <- evi_tf_summary(grn)

  expect_s3_class(s, "tbl_df")
  expect_named(s, c("tf", "tf_id", "n_targets", "mean_rel_score"))
  # RELA and SP1 each target 2 genes; IRF1/STAT3 each target 1
  expect_equal(s$n_targets[s$tf == "RELA"], 2L)
  expect_equal(s$n_targets[s$tf == "SP1"],  2L)
})

test_that("evi_tf_summary() respects top_n", {
  grn <- .make_grn()
  s   <- evi_tf_summary(grn, top_n = 2L)
  expect_lte(nrow(s), 2L)
})

test_that("evi_tf_summary() respects min_rel_score filter", {
  grn <- .make_grn()
  # Only STAT3 has rel_score >= 0.94
  s   <- evi_tf_summary(grn, min_rel_score = 0.94)
  expect_equal(nrow(s), 1L)
  expect_equal(s$tf, "STAT3")
})

# ---- evi_grn_to_graph() ------------------------------------------------

test_that("evi_grn_to_graph() returns a directed igraph", {
  grn <- .make_grn()
  g   <- evi_grn_to_graph(grn)

  expect_true(inherits(g, "igraph"))
  expect_true(igraph::is_directed(g))
  expect_true(igraph::vcount(g) > 0L)
  expect_true(igraph::ecount(g) > 0L)
})

test_that("evi_grn_to_graph() assigns node_type correctly", {
  grn <- .make_grn()
  g   <- evi_grn_to_graph(grn)

  tf_nodes <- igraph::V(g)$name[igraph::V(g)$node_type == "TF"]
  expect_true("RELA"  %in% tf_nodes)
  expect_true("SP1"   %in% tf_nodes)
  expect_true("IRF1"  %in% tf_nodes)
  expect_true("STAT3" %in% tf_nodes)

  gene_nodes <- igraph::V(g)$name[igraph::V(g)$node_type == "gene"]
  # TNF, IL6, SOCS3 are pure targets
  expect_true("TNF"   %in% gene_nodes)
  expect_true("IL6"   %in% gene_nodes)
  expect_true("SOCS3" %in% gene_nodes)
})

test_that("evi_grn_to_graph() TF node_type takes precedence when TF also appears as target", {
  # Add a row where RELA is a target of SP1
  grn_extra <- dplyr::bind_rows(
    .make_grn(),
    tibble::tibble(
      tf          = "SP1",
      tf_id       = "MA002",
      target_gene = "RELA",   # RELA appears as both TF and target
      score       = 10.0,
      rel_score   = 0.86,
      strand      = "+",
      start       = 120L,
      end         = 135L
    )
  )

  g <- evi_grn_to_graph(grn_extra)
  rela_type <- igraph::V(g)$node_type[igraph::V(g)$name == "RELA"]
  # TF role must take precedence
  expect_equal(rela_type, "TF")
})

test_that("evi_grn_to_graph() edge attributes are correct", {
  grn <- .make_grn()
  g   <- evi_grn_to_graph(grn)
  el  <- igraph::as_data_frame(g, what = "edges")

  expect_true("weight"    %in% names(el))
  expect_true("edge_type" %in% names(el))
  expect_true("tf_id"     %in% names(el))
  expect_true(all(el$edge_type == "TF_target"))
  expect_true(all(el$weight >= 0 & el$weight <= 1))
})

test_that("evi_grn_to_graph() respects min_rel_score filter", {
  grn <- .make_grn()
  g   <- evi_grn_to_graph(grn, min_rel_score = 0.94)
  # Only STAT3 -> SOCS3 has rel_score >= 0.94
  expect_equal(igraph::ecount(g), 1L)
})

test_that("evi_grn_to_graph() returns empty directed graph for empty input", {
  grn <- .evi_empty_grn_tibble()
  g   <- evi_grn_to_graph(grn)
  expect_true(igraph::is_directed(g))
  expect_equal(igraph::vcount(g), 0L)
})

# ---- Internal helpers --------------------------------------------------

test_that(".evi_empty_grn_tibble() has correct schema", {
  t <- bioeviR:::.evi_empty_grn_tibble()
  expect_named(t, c("tf", "tf_id", "target_gene", "score",
                    "rel_score", "strand", "start", "end"))
  expect_equal(nrow(t), 0L)
  expect_type(t$rel_score, "double")
  expect_type(t$start,     "integer")
})

test_that(".evi_hits_to_tibble() flattens a real searchSeq() result", {
  # Offline: JASPAR2024 is a local SQLite database. searchSeq() on a
  # PWMatrixList and a DNAStringSet returns a flat SiteSetList (one SiteSet
  # per matrix x sequence), which the old code mistook for a list nested
  # by gene, failing on the first real scan.
  skip_if_not_installed("JASPAR2024")
  skip_if_not_installed("TFBSTools")

  db  <- JASPAR2024::db(JASPAR2024::JASPAR2024())
  pwm <- TFBSTools::toPWM(TFBSTools::getMatrixSet(
    db, opts = list(ID = c("MA0107.1", "MA0144.2"))
  ))
  seqs <- withr::with_seed(1, Biostrings::DNAStringSet(c(
    TNF = paste(sample(c("A", "C", "G", "T"), 500, TRUE), collapse = ""),
    IL6 = paste(sample(c("A", "C", "G", "T"), 500, TRUE), collapse = "")
  )))
  hits <- TFBSTools::searchSeq(pwm, seqs, min.score = "80%", strand = "*")

  grn <- bioeviR:::.evi_hits_to_tibble(hits)
  expect_named(grn, names(bioeviR:::.evi_empty_grn_tibble()))
  expect_true(nrow(grn) > 0L)
  expect_setequal(unique(grn$tf_id), c("MA0107.1", "MA0144.2"))
  expect_true(all(grn$target_gene %in% c("TNF", "IL6")))
  expect_true(all(grn$rel_score >= 0.8 & grn$rel_score <= 1))
  expect_type(grn$start, "integer")
})

# ---- Integration: GRN -> evidence log ---------------------------------

test_that("GRN edges integrate into evi_network evidence_log", {
  grn <- .make_grn()
  net <- evi_network(genes = c("TNF", "IL6", "STAT3", "SOCS3"))

  reg_edges <- evi_edge(
    source           = grn$tf,
    target           = grn$target_gene,
    relationship     = "TF_target",
    evidence_type    = "regulatory",
    evidence_source  = "JASPAR2024",
    confidence_score = grn$rel_score
  )

  net2 <- evi_add_layer(net, "regulatory", data = grn, edges = reg_edges)

  expect_equal(nrow(net2$evidence_log), nrow(grn))
  expect_true(all(net2$evidence_log$evidence_type == "regulatory"))
  expect_true(all(net2$evidence_log$evidence_source == "JASPAR2024"))
  expect_true(all(
    net2$evidence_log$confidence_score >= 0 &
    net2$evidence_log$confidence_score <= 1
  ))
})

# ---- API tests (require Bioconductor + internet) -----------------------

test_that("evi_get_promoters() returns DNAStringSet for known genes", {
  skip_if_offline()
  skip_on_cran()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("biomaRt")

  seqs <- evi_get_promoters(c("TNF", "IL6"), upstream = 500L,
                             downstream = 100L)

  expect_s4_class(seqs, "DNAStringSet")
  expect_true(length(seqs) > 0L)
  expect_true(all(Biostrings::width(seqs) > 0L))
  expect_true(all(names(seqs) %in% c("TNF", "IL6")))
})

test_that("evi_scan_jaspar() returns correct schema for known genes", {
  skip_if_offline()
  skip_on_cran()
  skip_if_not_installed("JASPAR2024")
  skip_if_not_installed("TFBSTools")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")

  grn <- evi_scan_jaspar(
    genes     = c("TNF", "IL6"),
    upstream  = 1000L,
    min_score = 90
  )

  expect_s3_class(grn, "tbl_df")
  expect_named(grn, c("tf", "tf_id", "target_gene", "score",
                       "rel_score", "strand", "start", "end"))
  expect_true(nrow(grn) > 0L)
  expect_true(all(grn$rel_score >= 0.9))
  expect_true(all(grn$target_gene %in% c("TNF", "IL6")))
})
