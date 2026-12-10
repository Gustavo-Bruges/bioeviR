# ---------------------------------------------------------------------------
# Refresh only the UniProt annotation of inst/extdata/inflammation_demo.rds.
#
# Run manually from the package root:
#   Rscript data-raw/update_demo_uniprot.R
#
# Why: until bioeviR 0.1.0, evi_annotate_uniprot() took the first entry the
# UniProt proteins endpoint returned, which is often an isoform. The demo
# built by make_vignette_data.R on 2026-09-08 had isoforms for 6 of its 22
# genes (MYD88, NFKB1, NLRP3, RELA, SMAD3, STAT3). UniProt feeds no edge of
# the network, so only the UniProt table is replaced here; rerunning
# make_vignette_data.R would also re-query PubMed and STRING and change the
# whole demo network.
# ---------------------------------------------------------------------------

devtools::load_all(".")

path <- "inst/extdata/inflammation_demo.rds"
demo <- readRDS(path)

uniprot <- evi_annotate_uniprot(demo$net$genes)
stopifnot(
  setequal(uniprot$gene, demo$net$genes),
  !any(grepl("-", uniprot$uniprot_id, fixed = TRUE))
)

demo$uniprot                       <- uniprot
demo$net$layers$functional$uniprot <- uniprot

saveRDS(demo, path, compress = "xz")
message("Updated UniProt for ", nrow(uniprot), " genes in ", path)
