# ---------------------------------------------------------------------------
# Precompute the example network shipped in inst/extdata for the vignette.
#
# Run manually when the example needs refreshing:
#   Rscript data-raw/make_vignette_data.R
#
# The vignette must not query PubMed, STRING, Ensembl or UniProt at build
# time, so the network is built here once and saved.
# ---------------------------------------------------------------------------

library(bioeviR)

# Two biology modules on purpose: an inflammatory/NF-kB-JAK-STAT core and a
# fibrotic TGF-beta effector arm. A tightly co-regulated set of 8 cytokines
# comes back as a complete graph, which demonstrates nothing.
genes <- c(
  # inflammation / NF-kB
  "TNF", "IL1B", "IL6", "IL10", "NFKB1", "RELA", "TLR4", "MYD88",
  "CXCL8", "CCL2", "PTGS2", "NLRP3", "CASP1",
  # JAK/STAT
  "STAT3", "JAK2", "SOCS3",
  # TGF-beta / fibrosis
  "TGFB1", "SMAD3", "COL1A1", "ACTA2", "MMP9", "TIMP1"
)

message("PubMed...")
abstracts <- evi_pubmed_search(genes, max_results = 80L, verbose = FALSE)
cooc      <- evi_cooccurrence(abstracts, genes = genes)

message("STRING...")
ppi <- evi_string_network(genes, score_threshold = 700L)

message("GO...")
go <- evi_annotate_go(genes, namespace = "biological_process", verbose = FALSE)

message("UniProt...")
uniprot <- evi_annotate_uniprot(genes)

raw_path <- file.path(tempdir(), "bioevir_raw.rds")
saveRDS(list(abstracts = abstracts, cooc = cooc, ppi = ppi,
             go = go, uniprot = uniprot, genes = genes), raw_path)
message("Raw downloads cached at: ", raw_path)

message("Assembling...")
net <- evi_network(genes = genes, id = "evi_inflammation_demo")

lit_edges <- evi_cooc_to_edges(cooc, min_cooc = 5)
net <- evi_add_layer(
  net, "literature", data = abstracts,
  edges = evi_edge(
    source           = lit_edges$from,
    target           = lit_edges$to,
    relationship     = "cooccurrence",
    evidence_type    = "literature",
    evidence_source  = "PubMed",
    confidence_score = bioeviR:::.evi_normalize(lit_edges$weight)
  )
)

ppi_el <- igraph::as_data_frame(ppi, what = "edges")
net <- evi_add_layer(
  net, "ppi", data = ppi,
  edges = evi_edge(
    source           = ppi_el$from,
    target           = ppi_el$to,
    relationship     = "interacts_with",
    evidence_type    = "ppi",
    evidence_source  = "STRING v12",
    confidence_score = ppi_el$weight
  )
)

net <- evi_add_layer(net, "functional", data = list(go = go, uniprot = uniprot))

net$graph    <- evi_build_network(ppi_graph = ppi, cooc_mat = cooc, cooc_min = 5L)
net$topology <- evi_topology(net$graph)

# Full abstract text is what makes this object heavy (~3 MB) and the vignette
# never prints it: the co-occurrence matrix is already computed above, and the
# citable unit is the PMID. Keep gene/pmid/title only.
abstracts_slim <- abstracts[, c("gene", "pmid", "title")]
net$layers$literature <- abstracts_slim

demo <- list(
  net       = net,
  cooc      = cooc,
  go        = go,
  uniprot   = uniprot,
  abstracts = abstracts_slim,
  built_at  = Sys.time()
)

dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
saveRDS(demo, "inst/extdata/inflammation_demo.rds", compress = "xz")

message("Saved: ", round(file.size("inst/extdata/inflammation_demo.rds") / 1024, 1), " KB")
message("Nodes: ", igraph::vcount(net$graph), " Edges: ", igraph::ecount(net$graph))
message("Evidence log rows: ", nrow(net$evidence_log))
