# Offline tests for the Ensembl BioMart connection and promoter windows.
# None of these contact Ensembl: biomaRt calls are mocked.

.fake_mart <- function(host) {
  methods::new(methods::getClass("Mart", where = asNamespace("biomaRt")),
               biomart = "ENSEMBL_MART_ENSEMBL",
               host    = host,
               dataset = "hsapiens_gene_ensembl")
}

# ---- .evi_martservice_url() -------------------------------------------

test_that(".evi_martservice_url() builds the biomaRt host form", {
  expected <- "https://jun2026.archive.ensembl.org:443/biomart/martservice"
  expect_identical(.evi_martservice_url("https://jun2026.archive.ensembl.org"),
                   expected)
  expect_identical(.evi_martservice_url("https://jun2026.archive.ensembl.org/"),
                   expected)
  expect_identical(.evi_martservice_url("jun2026.archive.ensembl.org"),
                   expected)
  expect_identical(.evi_martservice_url("http://localhost:8080"),
                   "http://localhost:8080/biomart/martservice")
})

# ---- .evi_ensembl_mart() ----------------------------------------------

test_that(".evi_ensembl_mart() points the Mart at the configured host", {
  # biomaRt 2.68 stores www.ensembl.org in the Mart whatever host it is
  # given, because the archive's registry names www. Queries then go to
  # www and fail with HTTP 405.
  local_mocked_bindings(
    useEnsembl = function(...) {
      .fake_mart("https://www.ensembl.org:443/biomart/martservice?redirect=no")
    },
    .package = "biomaRt"
  )
  withr::local_options(bioeviR.ensembl_host = "https://jun2026.archive.ensembl.org")

  mart <- .evi_ensembl_mart("hsapiens_gene_ensembl")
  expect_identical(mart@host,
                   "https://jun2026.archive.ensembl.org:443/biomart/martservice")
})

test_that(".evi_ensembl_mart() errors informatively when it cannot connect", {
  local_mocked_bindings(
    useEnsembl = function(...) stop("Unable to query any Ensembl site"),
    .package = "biomaRt"
  )
  expect_error(
    suppressWarnings(.evi_ensembl_mart("hsapiens_gene_ensembl")),
    "Could not connect to Ensembl BioMart",
    class = "rlang_error"
  )
})

test_that("evi_annotate_go() errors when every BioMart query fails", {
  # Returning an empty table here used to hide a broken connection.
  local_mocked_bindings(.evi_ensembl_mart = function(...) "mart")
  local_mocked_bindings(
    getBM = function(...) stop("HTTP 405 Method Not Allowed."),
    .package = "biomaRt"
  )
  expect_error(
    suppressWarnings(evi_annotate_go("TNF", verbose = FALSE)),
    "Every BioMart query for GO annotations failed",
    class = "rlang_error"
  )
})

# ---- .evi_promoter_window() -------------------------------------------

test_that(".evi_promoter_window() takes the TSS from transcript_start on +", {
  w <- .evi_promoter_window(1000L, 5000L, 1L, upstream = 200L, downstream = 50L)
  expect_identical(w, list(start = 800L, end = 1050L, strand = "+"))
})

test_that(".evi_promoter_window() takes the TSS from transcript_end on -", {
  # On the - strand the 5' end of the transcript is transcript_end; using
  # transcript_start would return a window at the 3' end of the gene.
  w <- .evi_promoter_window(1000L, 5000L, -1L, upstream = 200L, downstream = 50L)
  expect_identical(w, list(start = 4950L, end = 5200L, strand = "-"))
})

test_that(".evi_promoter_window() gives upstream + downstream + 1 bases", {
  for (s in c(1L, -1L)) {
    w <- .evi_promoter_window(10000L, 20000L, s, upstream = 2000L,
                              downstream = 200L)
    expect_identical(w$end - w$start + 1L, 2201L)
  }
})

test_that(".evi_promoter_window() does not start before base 1", {
  w <- .evi_promoter_window(100L, 900L, 1L, upstream = 2000L, downstream = 200L)
  expect_identical(w$start, 1L)
})
