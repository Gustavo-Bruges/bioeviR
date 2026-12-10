## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* Local: Windows 11, R 4.6.1 (ucrt), `R CMD check --as-cran`, including the
  PDF manual.
* GitHub Actions:
  * ubuntu-latest, R release and R devel, `--as-cran`, including the PDF
    manual.
  * macOS-latest and windows-latest, R release, `--as-cran --no-manual`.
* win-builder: R-devel (2026-12-09 r91045 ucrt), Windows Server 2022.
  1 note: new submission and the possibly misspelled words below.
* R-hub: linux (R-devel), windows (R-devel), macos-arm64 (R-devel) and
  ubuntu-next. Status: OK on all four.

## Notes for the reviewers

### Possibly misspelled words in DESCRIPTION

* Szklarczyk, Rauluseviciute and Guney are the surnames of the first
  authors of the references cited with DOIs in the Description field, and
  "et al." belongs to those citations.
* "multilayer" (a network with several evidence layers) and "composable"
  (pipeline steps that can be run independently) are used in their
  technical sense.

### JASPAR2024 not available on win-builder

win-builder reports JASPAR2024 (Suggests) as not available for checking.
The code that uses it checks `requireNamespace()` first, and the tests
that need it use `skip_if_not_installed()`.

### Bioconductor dependencies

biomaRt, STRINGdb, TFBSTools, BiocGenerics and Biostrings are imported from
Bioconductor. BSgenome, BSgenome.Hsapiens.UCSC.hg38 and JASPAR2024 are
Bioconductor packages in Suggests: the code that needs them checks
`requireNamespace()` first, because BSgenome.Hsapiens.UCSC.hg38 alone is
a data package of about 700 MB. The DESCRIPTION has a `biocViews` field so
that the Bioconductor dependencies can be resolved on installation.

### Web services

The package queries PubMed (through rentrez), STRING, UniProt and Ensembl
BioMart. Ensembl BioMart is reached at its June 2026 archive
(jun2026.archive.ensembl.org), where Ensembl froze it; the host can be
changed with `evi_set_options(ensembl_host = ...)`. Every call to these services is wrapped so that a failure gives an
informative warning naming the service or gene. The function then either
continues with the genes that did respond or, when nothing can be done
without the service (e.g. no connection to Ensembl BioMart), stops with an
informative error.

* Examples: 23 of the 31 help pages with examples run in the check, offline,
  on a small network shipped in `inst/extdata` or on a few rows written in
  the example. The 8 examples that query a web service use
  `@examplesIf interactive()`: they need network access, the services are
  not always available, and some take more than 90 seconds. Running
  them under `\donttest{}` would make `--as-cran` checks depend on those
  services.
* Tests: tests that query a web service are skipped on CRAN with
  `skip_on_cran()`.

### Files written to disk

The package writes nothing to the user's home directory or working
directory. Results are only cached on disk when the user sets a cache
directory with `evi_set_options(cache_dir = ...)`; the default is no disk
cache. Examples, tests and the vignette write only to `tempdir()`.
