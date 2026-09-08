# bioeviR

<!-- badges: start -->
[![R-CMD-check](https://github.com/Gustavo-Bruges/bioeviR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Gustavo-Bruges/bioeviR/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

**bioeviR** reconstructs multilayer biological networks by integrating
heterogeneous evidence sources into a single auditable object. Each edge
in the final network retains full provenance metadata: evidence type,
source database, confidence score, and timestamp.

| Step | Source | Output |
|------|--------|--------|
| Literature mining | NCBI PubMed | Gene co-occurrence matrix |
| Functional annotation | Ensembl BioMart, UniProt | GO, UniProt tables |
| Protein interactions | STRING v12 | PPI network (igraph) |
| Regulatory evidence | JASPAR2024 | TF-target edge table |
| Network integration | igraph | Annotated multilayer network |

The full pipeline runs with a single call to `evi_pipeline()`.

---

## Installation

```r
# Bioconductor dependencies
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "biomaRt",
  "STRINGdb",
  "TFBSTools"
))

# Install bioeviR from GitHub
remotes::install_github("Gustavo-Bruges/bioeviR")
```

### Optional: the regulatory layer

`evi_get_promoters()` and `evi_scan_jaspar()` need a reference genome (~800 MB)
and the JASPAR2024 motif database. Both are **suggested** dependencies, so they
are not installed with the package -- install them only if you use the
regulatory layer:

```r
BiocManager::install(c("BSgenome", "BSgenome.Hsapiens.UCSC.hg38", "JASPAR2024"))
```

Alternatively, pass pre-computed promoter sequences to `evi_scan_jaspar()`
through its `promoters` argument and skip the genome entirely. Every other
layer -- literature, PPI, functional annotation -- works without it.

---

## Quick start

```r
library(bioeviR)

genes <- c(
  "TNF",   "IL6",   "IL1B",  "IL10",  "IFNG",  "IL17A",
  "STAT3", "STAT1", "NFKB1", "RELA",  "IRF1",  "JUN",   "FOS",
  "PTGS2", "NOS2",  "MMP9",  "CCL2",  "SOCS3"
)

# PPI + topology (fastest run)
net <- evi_pipeline(
  genes = genes,
  steps = c("ppi", "network")
)

print(net)
summary(net)
```

```r
# Hub genes
net$topology$hubs

# Evidence log: full provenance of every edge
head(net$evidence_log)

# Small-world index
set.seed(42)
g_random <- igraph::erdos.renyi.game(
  n = igraph::vcount(net$graph),
  p = igraph::edge_density(net$graph)
)
sigma <- (igraph::transitivity(net$graph, "average") /
          igraph::transitivity(g_random, "average")) /
         (igraph::mean_distance(net$graph) /
          igraph::mean_distance(g_random))
cat("Sigma (small-world index):", round(sigma, 3), "\n")
```

---

## Full pipeline

```r
net <- evi_pipeline(
  genes        = genes,
  mesh_terms   = c("Inflammation", "NF-kappa B"),
  string_score = 700,
  jaspar_score = 85,
  steps        = c("literature", "functional", "ppi", "regulatory", "network")
)
```

---

## Core data structure

Every analysis centers on an `evi_network` object:

```r
net <- evi_network(genes = genes)
# Add layers individually
g_ppi <- evi_string_network(genes, score_threshold = 700)
net   <- evi_add_layer(net, "ppi", data = g_ppi, edges = ppi_edge_tibble)
```

Each `evi_add_layer()` call appends rows to `net$evidence_log`,
a tibble with columns: `source`, `target`, `relationship`,
`evidence_type`, `evidence_source`, `confidence_score`, `timestamp`.

---

## Package options

```r
evi_set_options(
  string_score  = 800,
  jaspar_score  = 90,
  cache_enabled = TRUE,
  cache_dir     = "~/.bioeviR_cache",
  verbose       = TRUE
)
```

---

## Export

```r
# GML (Cytoscape / Gephi)
evi_export_gml(net$graph, file = "network.gml")

# GraphML
evi_export_graphml(net$graph, file = "network.graphml")

# CSV tables
evi_export_tables(net, include = c("go", "uniprot", "topology_nodes"))
```

---

## Function reference

| Function | Module | Description |
|---|---|---|
| `evi_pipeline()` | Orchestrator | Run the full pipeline |
| `evi_network()` | Core object | Create an evi_network |
| `evi_add_layer()` | Core object | Add an evidence layer |
| `evi_validate()` | Core object | Validate an evi_network |
| `evi_edge()` | Schema | Standard edge constructor |
| `evi_node()` | Schema | Standard node constructor |
| `evi_pubmed_search()` | Literature | PubMed abstract retrieval |
| `evi_cooccurrence()` | Literature | Gene co-occurrence matrix |
| `evi_annotate_go()` | Functional | Gene Ontology annotation |
| `evi_annotate_uniprot()` | Functional | UniProt annotation |
| `evi_string_network()` | PPI | STRING v12 PPI network |
| `evi_scan_jaspar()` | Regulatory | JASPAR2024 TFBS scan |
| `evi_shared_tfs()` | Regulatory | Shared TF analysis |
| `evi_build_network()` | Integration | Multilayer network builder |
| `evi_topology()` | Analytics | Centrality + communities |
| `evi_scale_free_test()` | Analytics | Power-law degree test |
| `evi_export_gml()` | Export | GML format |
| `evi_export_graphml()` | Export | GraphML format |
| `evi_export_tables()` | Export | CSV tables |
| `evi_set_options()` | Config | Set package options |
| `evi_cache_clear()` | Config | Clear result cache |

---

## Authors and contributors

| | Role | ORCID |
|---|---|---|
| **Gustavo Bruges** | Author, maintainer, copyright holder | [0000-0001-8566-1868](https://orcid.org/0000-0001-8566-1868) |
| **Fernando Hernández** | Author, copyright holder | [0000-0003-4988-1454](https://orcid.org/0000-0003-4988-1454) |

Contributions are welcome. Please open an issue before submitting a pull
request so the change can be discussed first.

---

## Citation

> Bruges G, Hernández F (2025). *bioeviR: Biological Evidence Integration
> for Gene Regulatory Networks*. R package version 0.1.0.
> https://github.com/Gustavo-Bruges/bioeviR

---

## License

MIT © Gustavo Bruges, Fernando Hernández
