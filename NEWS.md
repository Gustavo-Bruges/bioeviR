# bioeviR 0.1.0

* Initial CRAN submission.

## New features

* Multilayer network reconstruction from PubMed co-occurrence
  (`evi_pubmed_search()`, `evi_cooccurrence()`), STRING v12 protein-protein
  interactions (`evi_string_network()`), Gene Ontology and UniProt annotation
  (`evi_annotate_go()`, `evi_annotate_uniprot()`), JASPAR2024 transcription
  factor binding sites (`evi_get_promoters()`, `evi_scan_jaspar()`) and drug
  targets (`evi_drug_targets()`).
* `evi_network` objects keep full provenance for every edge: evidence type,
  source database, confidence score and timestamp.
* Network analysis: topology, centrality, communities, scale-free test and
  network proximity (`evi_topology()`, `evi_centrality()`,
  `evi_communities()`, `evi_scale_free_test()`, `evi_network_proximity()`).
* Export to GraphML, GML and flat tables (`evi_export_graphml()`,
  `evi_export_gml()`, `evi_export_tables()`).
* End-to-end workflow in `evi_pipeline()`.

* New argument `tf_scope` in `evi_build_network()` and `evi_pipeline()`.
  The default, `"gene_set"`, adds to the network only the JASPAR TFs that
  are themselves in the analysed gene set. Motif matches are so common that
  about 800 TFs reach every promoter, even at a 95% score; with all of them
  (`tf_scope = "all"`, the previous behaviour) TF-target edges were 98% of
  the network and every topology metric reflected them. For 15
  inflammation genes, `"gene_set"` gives 15 nodes and 222 edges split
  33% / 40% / 27% between literature, PPI and regulatory evidence.
  `evi_scan_jaspar()` still returns every TF, and `evi_tf_summary()` ranks
  candidate external regulators.

## Bug fixes

* JASPAR TF names are upper-cased when building the network. Matrices
  derived from mouse carry mouse-case names (`"Irf1"`), so IRF1 the TF and
  IRF1 the gene were two unconnected nodes.

* `evi_annotate_go()`, `evi_get_promoters()`, `evi_scan_jaspar()` and the
  regulatory layer of `evi_pipeline()` returned empty results. Ensembl froze
  BioMart in its June 2026 archive and www.ensembl.org now rejects BioMart
  queries (HTTP 405), while biomaRt 2.68 keeps sending them to www even when
  given the archive as host. bioeviR now queries the archive, set by the new
  option `ensembl_host` (default `"https://jun2026.archive.ensembl.org"`).
* `evi_annotate_go()` and `evi_get_promoters()` now stop with an error when
  the BioMart query itself fails, instead of returning an empty table that
  looked like "no results".
* `evi_get_promoters()` (and so `evi_scan_jaspar()`) took the promoter of
  genes on the - strand from the 3' end of the transcript: it used
  `transcript_start` as the TSS on both strands. The TSS on the - strand is
  `transcript_end`. Transcription factor binding sites computed with earlier
  development versions should be recomputed for those genes.
* `evi_get_promoters()` combined the promoters with `c()`, which joins
  DNAString objects into a single sequence; it now returns one sequence per
  gene in a DNAStringSet.
* `evi_pipeline()` logged regulatory evidence with `rel_score / 100`, but
  `rel_score` is already a proportion, so regulatory confidence scores were
  100 times too small (about 0.009 instead of 0.85-1).
* The regulatory layer now has one edge per TF-gene pair instead of one per
  binding site, in `evi_build_network()` and in the evidence log of
  `evi_pipeline()`. The edge keeps the best site's `rel_score` as `weight`
  and the number of sites as `n_sites`. For 15 inflammation genes this cut
  the network from 98207 to 9930 edges. `evi_scan_jaspar()` still returns
  one row per site.
* `evi_annotate_uniprot()` returned isoforms instead of the canonical
  entry for many genes: it took the first entry from UniProt, which often
  lists isoforms first (STAT3 got P40763-2 rather than P40763). It now
  picks the entry whose accession has no isoform suffix. The demo network
  in `inst/extdata` had isoforms for 6 of its 22 genes and was updated.
* `evi_scan_jaspar()` failed on every real scan: it read the `searchSeq()`
  result as a list nested by gene, while TFBSTools returns a flat list with
  one element per matrix and sequence. It now uses TFBSTools' own
  data.frame coercion.

* `evi_network_proximity()` now measures distances in edges. It used to pass
  the edge `weight` (a confidence score) to igraph as a path length, so
  well-supported interactions counted as longer paths and distances could
  fall below 1. Distances, z-scores and p-values computed with earlier
  development versions should be recomputed.
* `evi_communities()` and `evi_network_proximity()` no longer reset the
  caller's random seed; `seed` now applies only inside the call.
* The PDF reference manual now builds: Unicode math symbols in the
  documentation of `evi_cooccurrence()` and `evi_scale_free_test()` were
  replaced with `\eqn{}`.
