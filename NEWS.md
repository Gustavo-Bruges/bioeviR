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

## Bug fixes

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
