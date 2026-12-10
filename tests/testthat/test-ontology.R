# -------------------------------------------------------------------------
# tests/testthat/test-ontology.R
# -------------------------------------------------------------------------
# Tests de lógica interna usan datos sintéticos (sin red).
# Tests de API están marcados con skip_if_offline() + skip_on_cran().
# -------------------------------------------------------------------------

# ---- evi_go_summary() ---------------------------------------------------

test_that("evi_go_summary() returns correct structure", {
  go_ann <- tibble::tibble(
    gene          = c("TNF", "TNF", "IL6",  "IL6",  "STAT3"),
    go_id         = c("GO:0001", "GO:0002", "GO:0001", "GO:0003", "GO:0001"),
    go_name       = c("inflammatory response",
                      "cytokine activity",
                      "inflammatory response",
                      "JAK-STAT signaling",
                      "inflammatory response"),
    namespace     = rep("biological_process", 5),
    evidence_code = rep("IDA", 5)
  )

  out <- evi_go_summary(go_ann, namespace = "biological_process", top_n = 10)

  expect_s3_class(out, "tbl_df")
  expect_named(out, c("go_id", "go_name", "n_genes", "namespace"))
  # GO:0001 is shared by 3 genes -> should be first
  expect_equal(out$go_id[[1]], "GO:0001")
  expect_equal(out$n_genes[[1]], 3L)
})

test_that("evi_go_summary() respects top_n", {
  go_ann <- tibble::tibble(
    gene          = letters[1:10],
    go_id         = paste0("GO:000", 1:10),
    go_name       = paste0("term_", 1:10),
    namespace     = rep("biological_process", 10),
    evidence_code = rep("IEA", 10)
  )
  out <- evi_go_summary(go_ann, top_n = 3)
  expect_lte(nrow(out), 3L)
})

test_that("evi_go_summary() returns 0 rows for wrong namespace", {
  go_ann <- tibble::tibble(
    gene          = "TNF",
    go_id         = "GO:0001",
    go_name       = "inflammatory response",
    namespace     = "biological_process",
    evidence_code = "IDA"
  )
  out <- evi_go_summary(go_ann, namespace = "cellular_component")
  expect_equal(nrow(out), 0L)
})

# ---- Internal helpers ---------------------------------------------------

test_that(".empty_go_tibble() has correct schema", {
  t <- bioeviR:::.empty_go_tibble()
  expect_named(t, c("gene", "go_id", "go_name", "namespace", "evidence_code"))
  expect_equal(nrow(t), 0L)
  expect_type(t$gene, "character")
})

test_that(".empty_uniprot_tibble() has correct schema", {
  t <- bioeviR:::.empty_uniprot_tibble()
  expect_named(t, c("gene", "uniprot_id", "entry_name", "protein_name",
                    "gene_names", "organism", "reviewed", "length",
                    "function_cc"))
  expect_equal(nrow(t), 0L)
  expect_type(t$length, "integer")
  expect_type(t$reviewed, "logical")
})

test_that(".evi_uniprot_field() returns NA on missing field", {
  row <- list()
  expect_equal(bioeviR:::.evi_uniprot_field(row, "missing_field"),
               NA_character_)
})

test_that(".evi_uniprot_length() returns NA_integer on missing field", {
  row <- list()
  expect_equal(bioeviR:::.evi_uniprot_length(row), NA_integer_)
})

test_that(".evi_uniprot_canonical() skips isoforms listed first", {
  # Order in which the proteins endpoint returns STAT3
  entries <- list(list(accession = "P40763-2", id = "STAT3_HUMAN"),
                  list(accession = "P40763-3", id = "STAT3_HUMAN"),
                  list(accession = "P40763",   id = "STAT3_HUMAN"))
  expect_identical(bioeviR:::.evi_uniprot_canonical(entries)$accession,
                   "P40763")
})

test_that(".evi_uniprot_canonical() keeps a lone canonical entry", {
  entries <- list(list(accession = "P01375", id = "TNFA_HUMAN"))
  expect_identical(bioeviR:::.evi_uniprot_canonical(entries)$accession,
                   "P01375")
})

test_that(".evi_uniprot_canonical() falls back to the first entry", {
  entries <- list(list(accession = "P40763-2"), list(accession = "P40763-3"))
  expect_identical(bioeviR:::.evi_uniprot_canonical(entries)$accession,
                   "P40763-2")
})

# ---- evi_merge_uniprot() ------------------------------------------------

test_that("evi_merge_uniprot() joins correctly on symbol", {
  nodes <- evi_node(symbol = c("TNF", "IL6", "STAT3"))
  up    <- tibble::tibble(
    gene         = c("TNF", "IL6"),
    uniprot_id   = c("P01375", "P05231"),
    protein_name = c("Tumor necrosis factor", "Interleukin-6"),
    length       = c(233L, 212L),
    function_cc  = c("Cytokine.", "Cytokine.")
  )

  merged <- evi_merge_uniprot(nodes, up)

  expect_equal(nrow(merged), 3L)
  expect_true("uniprot_id" %in% names(merged))
  expect_equal(merged$uniprot_id[merged$symbol == "TNF"],   "P01375")
  expect_equal(merged$uniprot_id[merged$symbol == "IL6"],   "P05231")
  expect_true(is.na(merged$uniprot_id[merged$symbol == "STAT3"]))
})

test_that("evi_merge_uniprot() errors when nodes lacks symbol column", {
  nodes <- tibble::tibble(name = "TNF")
  up    <- tibble::tibble(gene = "TNF", uniprot_id = "P01375",
                          protein_name = NA, length = NA,
                          function_cc = NA)
  expect_error(evi_merge_uniprot(nodes, up), class = "rlang_error")
})

# ---- Network / API tests (require internet) ----------------------------

test_that("evi_annotate_go() returns correct schema for known genes", {
  skip_if_offline()
  skip_on_cran()

  go <- evi_skip_if_service_down(
    evi_annotate_go(
      genes     = c("TNF", "IL6"),
      namespace = "biological_process",
      verbose   = FALSE
    ),
    service = "Ensembl BioMart"
  )

  expect_s3_class(go, "tbl_df")
  expect_named(go, c("gene", "go_id", "go_name", "namespace",
                     "evidence_code"))
  expect_true(all(go$namespace == "biological_process"))
  expect_true(all(startsWith(go$go_id, "GO:")))
})

test_that("evi_annotate_go() evidence_codes filter works", {
  skip_if_offline()
  skip_on_cran()

  go_exp <- evi_annotate_go(
    genes          = "TNF",
    namespace      = "biological_process",
    evidence_codes = c("EXP", "IDA", "IMP"),
    verbose        = FALSE
  )
  if (nrow(go_exp) > 0L) {
    expect_true(all(go_exp$evidence_code %in% c("EXP", "IDA", "IMP")))
  }
})

test_that("evi_annotate_uniprot() returns correct schema for known genes", {
  skip_if_offline()
  skip_on_cran()

  up <- evi_skip_if_service_down(
    evi_annotate_uniprot(c("TNF", "IL6")),
    service = "UniProt"
  )

  expect_s3_class(up, "tbl_df")
  expect_named(up, c("gene", "uniprot_id", "entry_name", "protein_name",
                     "gene_names", "organism", "reviewed", "length",
                     "function_cc"))
  expect_true(nrow(up) > 0L)
  # Both should have Swiss-Prot accessions (P-prefixed)
  expect_true(all(startsWith(up$uniprot_id, "P") |
                  startsWith(up$uniprot_id, "Q")))
  expect_true(all(up$reviewed))
  expect_true(all(!is.na(up$length) & up$length > 0L))
})

test_that("evi_annotate_uniprot() returns canonical entries, not isoforms", {
  skip_if_offline()
  skip_on_cran()

  # UniProt lists the isoforms of STAT3 and NFKB1 before the canonical
  # entry; TNF and IL6 above have none, so they cannot catch this.
  up <- evi_skip_if_service_down(
    evi_annotate_uniprot(c("STAT3", "NFKB1")),
    service = "UniProt"
  )
  expect_identical(up$uniprot_id[match(c("STAT3", "NFKB1"), up$gene)],
                   c("P40763", "P19838"))
})

test_that("evi_annotate_uniprot() returns empty tibble for nonsense gene", {
  skip_if_offline()
  skip_on_cran()

  up <- evi_annotate_uniprot("XYZXYZXYZ_NOTREAL")

  expect_s3_class(up, "tbl_df")
  expect_equal(nrow(up), 0L)
})
