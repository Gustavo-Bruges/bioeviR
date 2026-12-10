# -------------------------------------------------------------------------
# bioeviR: módulo regulatorio
# TF-target network via JASPAR2024 + biomaRt + BSgenome (hg38)
# -------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Promoter retrieval (public, cacheable)
# -------------------------------------------------------------------------

#' Retrieve promoter sequences for a gene list
#'
#' Fetches TSS coordinates from Ensembl BioMart and extracts promoter
#' sequences from the hg38 genome (BSgenome). The function is exposed
#' as a public API so callers can cache sequences and reuse them across
#' multiple JASPAR scans without re-querying Ensembl.
#'
#' When multiple transcripts exist per gene, the longest protein-coding
#' transcript is selected as a proxy for the canonical isoform.
#'
#' @section Genome package:
#' The genome package is in `Suggests`, not `Imports`, because it weighs
#' roughly 800 MB and only the regulatory layer needs it. Install it before
#' calling this function:
#' \preformatted{
#' BiocManager::install(c("BSgenome", "BSgenome.Hsapiens.UCSC.hg38"))
#' }
#' To avoid it altogether, pass pre-computed sequences to
#' [evi_scan_jaspar()] via its `promoters` argument.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param upstream Integer. Bases upstream of TSS. Default `2000`.
#' @param downstream Integer. Bases downstream of TSS. Default `200`.
#' @param genome Character. BSgenome package name.
#'   Default `"BSgenome.Hsapiens.UCSC.hg38"`.
#'
#' @return A named [Biostrings::DNAStringSet()] where names are HGNC
#'   symbols. Genes with no retrievable sequence are silently omitted.
#' @export
#'
#' @examplesIf interactive() && requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)
#' seqs <- evi_get_promoters(c("TNF", "IL6", "STAT3"))
#' length(seqs)   # number of genes with sequences
#' Biostrings::width(seqs)
evi_get_promoters <- function(genes,
                               upstream   = 2000L,
                               downstream = 200L,
                               genome     = "BSgenome.Hsapiens.UCSC.hg38") {
  genes <- .evi_validate_genes(genes)
  .evi_check_deps(
    c("biomaRt", "BSgenome", genome),
    source = "Bioconductor"
  )

  cache_key <- paste0(
    "promoters_",
    paste(sort(tolower(genes)), collapse = "_"),
    "_up", upstream, "_dn", downstream
  )
  if (nchar(cache_key) > 200L) {
    cache_key <- paste0("promoters_", digest::digest(cache_key, algo = "md5"))
  }

  .evi_cache(cache_key, {
    mart <- .evi_ensembl_mart("hsapiens_gene_ensembl")

    cli::cli_inform(
      "Fetching TSS coordinates (hg38, TSS -{upstream}/+{downstream})..."
    )

    coords <- .evi_safe_call(
      biomaRt::getBM(
        attributes = c(
          "hgnc_symbol",
          "chromosome_name",
          "transcript_start",
          "transcript_end",
          "strand",
          "transcript_biotype"
        ),
        filters = "hgnc_symbol",
        values  = genes,
        mart    = mart
      )
    )

    # NULL means the query itself failed: stop rather than return an empty
    # set, which would look like "no promoters" and hide the failure.
    if (is.null(coords)) {
      cli::cli_abort(
        "The BioMart query for TSS coordinates failed; see the warning above."
      )
    }
    if (nrow(coords) == 0L) {
      cli::cli_warn("No coordinates retrieved from BioMart.")
      return(Biostrings::DNAStringSet())
    }

    # Keep protein-coding transcripts on standard chromosomes.
    # Select the longest transcript per gene as canonical isoform proxy.
    coords <- coords |>
      dplyr::filter(
        .data$transcript_biotype == "protein_coding",
        grepl("^([0-9]{1,2}|X|Y)$", .data$chromosome_name)
      ) |>
      dplyr::mutate(
        tx_length = abs(.data$transcript_end - .data$transcript_start)
      ) |>
      dplyr::group_by(.data$hgnc_symbol) |>
      dplyr::slice_max(.data$tx_length, n = 1L, with_ties = FALSE) |>
      dplyr::ungroup()

    if (nrow(coords) == 0L) {
      cli::cli_warn("No protein-coding transcripts on standard chromosomes.")
      return(Biostrings::DNAStringSet())
    }

    genome_obj <- tryCatch(
      get(genome, envir = asNamespace(genome)),
      error = function(e) {
        cli::cli_abort(
          "Could not load genome object from package {.pkg {genome}}."
        )
      }
    )

    seqs <- purrr::map(seq_len(nrow(coords)), function(i) {
      row <- coords[i, ]
      win <- .evi_promoter_window(row$transcript_start, row$transcript_end,
                                  row$strand, upstream, downstream)

      .evi_safe_call(
        BSgenome::getSeq(
          genome_obj,
          names  = paste0("chr", row$chromosome_name),
          start  = win$start,
          end    = win$end,
          strand = win$strand
        ),
        gene   = row$hgnc_symbol,
        silent = TRUE
      )
    })

    valid  <- !vapply(seqs, is.null, logical(1L))
    n_ok   <- sum(valid)
    n_fail <- sum(!valid)

    if (n_ok == 0L) {
      cli::cli_warn("No promoter sequences could be retrieved.")
      return(Biostrings::DNAStringSet())
    }
    if (n_fail > 0L) {
      cli::cli_warn(
        "{n_fail} gene{?s} failed sequence retrieval and will be excluded."
      )
    }

    # getSeq() on a single range returns a DNAString; c() on DNAStrings
    # would concatenate them into one sequence. Build a set, one per gene.
    result        <- Biostrings::DNAStringSet(seqs[valid])
    names(result) <- coords$hgnc_symbol[valid]

    cli::cli_inform(
      "Promoter sequences retrieved: {n_ok}/{nrow(coords)} genes."
    )
    result
  })
}

# -------------------------------------------------------------------------
# JASPAR2024 scan
# -------------------------------------------------------------------------

#' Scan JASPAR2024 TF binding sites in gene promoters
#'
#' Retrieves promoter sequences (via [evi_get_promoters()]) and scans
#' them against the JASPAR2024 CORE vertebrates PWM collection using
#' TFBSTools. Returns a tibble of TF-gene relationships filtered by
#' minimum relative score.
#'
#' @param genes Character vector of HGNC gene symbols.
#' @param upstream Integer. Bases upstream of TSS. Default `2000`.
#' @param downstream Integer. Bases downstream of TSS. Default `200`.
#' @param min_score Numeric. Minimum TFBS relative score percentage
#'   (0-100). Default: `evi_get_option("jaspar_score")` (85).
#' @param tax_group Character. JASPAR taxonomy group. Default
#'   `"vertebrates"`.
#' @param collection Character. JASPAR matrix collection. Default
#'   `"CORE"`.
#' @param promoters Named [Biostrings::DNAStringSet()] or `NULL`.
#'   If provided, skips the BioMart/BSgenome step. Useful when sequences
#'   have been pre-cached via [evi_get_promoters()].
#'
#' @return A [tibble::tibble()] with columns:
#'   \describe{
#'     \item{tf}{TF name from JASPAR.}
#'     \item{tf_id}{JASPAR matrix ID (e.g. `"MA0107.1"`).}
#'     \item{target_gene}{Target gene symbol.}
#'     \item{score}{Absolute TFBS score.}
#'     \item{rel_score}{Relative score as a proportion (0-1).}
#'     \item{strand}{Strand of the binding site (`"+"` or `"-"`).}
#'     \item{start}{Start position in the promoter window.}
#'     \item{end}{End position in the promoter window.}
#'   }
#' @export
#'
#' @examplesIf interactive() && requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE) && requireNamespace("JASPAR2024", quietly = TRUE)
#' grn <- evi_scan_jaspar(
#'   genes     = c("TNF", "IL6", "STAT3"),
#'   min_score = 85
#' )
#'
#' # Pre-cache promoters for multiple scans
#' seqs <- evi_get_promoters(c("TNF", "IL6", "STAT3"))
#' grn_85 <- evi_scan_jaspar(genes = c("TNF", "IL6", "STAT3"),
#'                            min_score = 85, promoters = seqs)
#' grn_90 <- evi_scan_jaspar(genes = c("TNF", "IL6", "STAT3"),
#'                            min_score = 90, promoters = seqs)
evi_scan_jaspar <- function(genes,
                             upstream   = 2000L,
                             downstream = 200L,
                             min_score  = evi_get_option("jaspar_score"),
                             tax_group  = "vertebrates",
                             collection = "CORE",
                             promoters  = NULL) {
  genes <- .evi_validate_genes(genes)
  .evi_check_deps(
    c("JASPAR2024", "TFBSTools"),
    source = "Bioconductor"
  )

  if (is.null(promoters)) {
    promoters <- evi_get_promoters(genes, upstream, downstream)
  }

  if (length(promoters) == 0L) {
    cli::cli_warn("No promoter sequences available for JASPAR scan.")
    return(.evi_empty_grn_tibble())
  }

  cli::cli_inform(
    "Loading JASPAR2024 {collection} {tax_group} matrices..."
  )
  # JASPAR2024::JASPAR2024 is a constructor, not a data object, and
  # getMatrixSet() has no method for the JASPAR2024 class (dispatch stops at
  # JASPAR2022). db() yields the SQLite path, which the character method takes.
  jaspar_db <- .evi_safe_call(JASPAR2024::db(JASPAR2024::JASPAR2024()))
  if (is.null(jaspar_db)) {
    cli::cli_abort("Could not resolve the JASPAR2024 database path.")
  }

  pfm_list <- .evi_safe_call(
    TFBSTools::getMatrixSet(
      jaspar_db,
      opts = list(
        collection = collection,
        tax_group  = tax_group,
        matrixtype = "PFM"
      )
    )
  )
  if (is.null(pfm_list) || length(pfm_list) == 0L) {
    cli::cli_abort("Could not load JASPAR2024 matrices.")
  }

  pwm_list <- TFBSTools::toPWM(pfm_list)
  cli::cli_inform(
    "Scanning {length(pwm_list)} PWMs against {length(promoters)} promoter{?s} (min score {min_score}%)..."
  )

  hits <- .evi_safe_call(
    TFBSTools::searchSeq(
      pwm_list,
      promoters,
      min.score = paste0(min_score, "%"),
      strand    = "*"
    )
  )

  if (is.null(hits)) {
    cli::cli_warn("JASPAR scan returned no results.")
    return(.evi_empty_grn_tibble())
  }

  result <- .evi_hits_to_tibble(hits)

  cli::cli_inform(
    "TF-target scan complete: {nrow(result)} edges, {length(unique(result$tf))} unique TFs."
  )
  result
}

# -------------------------------------------------------------------------
# GRN analysis utilities
# -------------------------------------------------------------------------

#' Find TFs shared between two target genes
#'
#' Filters a GRN tibble to identify transcription factors that have
#' predicted binding sites in the promoters of both `gene1` and `gene2`.
#'
#' @param grn_table Tibble returned by [evi_scan_jaspar()].
#' @param gene1 Character. First gene symbol.
#' @param gene2 Character. Second gene symbol.
#'
#' @return A tibble of rows from `grn_table` where `tf` is shared
#'   between both genes, sorted by descending `rel_score`.
#' @export
#'
#' @examples
#' # A small GRN table in the format returned by evi_scan_jaspar()
#' # (illustrative scores)
#' grn <- tibble::tibble(
#'   tf          = c("RELA", "RELA", "STAT3", "SP1", "SP1"),
#'   tf_id       = c("MA0107.1", "MA0107.1", "MA0144.2", "MA0079.3",
#'                   "MA0079.3"),
#'   target_gene = c("TNF", "IL6", "IL6", "TNF", "IL6"),
#'   score       = c(12.0, 11.5, 10.9, 10.8, 10.2),
#'   rel_score   = c(0.92, 0.88, 0.87, 0.86, 0.85),
#'   strand      = c("+", "-", "+", "+", "-"),
#'   start       = c(150L, 200L, 310L, 100L, 420L),
#'   end         = c(160L, 210L, 320L, 109L, 429L)
#' )
#' evi_shared_tfs(grn, "TNF", "IL6")
evi_shared_tfs <- function(grn_table, gene1, gene2) {
  g1   <- toupper(gene1)
  g2   <- toupper(gene2)
  tfs1 <- grn_table$tf[grn_table$target_gene == g1]
  tfs2 <- grn_table$tf[grn_table$target_gene == g2]

  shared <- intersect(tfs1, tfs2)
  if (length(shared) == 0L) {
    cli::cli_inform("No shared TFs found between {.val {g1}} and {.val {g2}}.")
    return(.evi_empty_grn_tibble())
  }

  grn_table |>
    dplyr::filter(
      .data$tf          %in% shared,
      .data$target_gene %in% c(g1, g2)
    ) |>
    dplyr::arrange(dplyr::desc(.data$rel_score))
}

#' Summarise TF regulon sizes from a GRN table
#'
#' Returns the number of target genes regulated by each TF, optionally
#' filtered by a minimum relative score. Useful for identifying
#' master regulators within the scanned gene set.
#'
#' @param grn_table Tibble returned by [evi_scan_jaspar()].
#' @param min_rel_score Numeric. Minimum relative score (0-1) to include
#'   a TF-target edge. Default `0`.
#' @param top_n Integer. Number of top TFs to return. Default `20L`.
#'
#' @return A [tibble::tibble()] with columns `tf`, `tf_id`, `n_targets`,
#'   `mean_rel_score`, sorted by descending `n_targets`.
#' @export
#'
#' @examples
#' # A small GRN table in the format returned by evi_scan_jaspar()
#' # (illustrative scores)
#' grn <- tibble::tibble(
#'   tf          = c("RELA", "RELA", "STAT3", "SP1", "SP1"),
#'   tf_id       = c("MA0107.1", "MA0107.1", "MA0144.2", "MA0079.3",
#'                   "MA0079.3"),
#'   target_gene = c("TNF", "IL6", "IL6", "TNF", "IL6"),
#'   score       = c(12.0, 11.5, 10.9, 10.8, 10.2),
#'   rel_score   = c(0.92, 0.88, 0.87, 0.86, 0.85),
#'   strand      = c("+", "-", "+", "+", "-"),
#'   start       = c(150L, 200L, 310L, 100L, 420L),
#'   end         = c(160L, 210L, 320L, 109L, 429L)
#' )
#' evi_tf_summary(grn, top_n = 10)
#' evi_tf_summary(grn, min_rel_score = 0.87)
evi_tf_summary <- function(grn_table, min_rel_score = 0, top_n = 20L) {
  grn_table |>
    dplyr::filter(.data$rel_score >= min_rel_score) |>
    dplyr::group_by(.data$tf, .data$tf_id) |>
    dplyr::summarise(
      n_targets      = dplyr::n_distinct(.data$target_gene),
      mean_rel_score = mean(.data$rel_score),
      .groups        = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data$n_targets)) |>
    utils::head(top_n)
}

#' Convert a GRN tibble to a directed igraph
#'
#' Builds a directed TF -> gene graph from [evi_scan_jaspar()] output.
#' Nodes that appear as both TF and target are assigned `node_type =
#' "TF"` (TF role takes precedence).
#'
#' @param grn_table Tibble returned by [evi_scan_jaspar()].
#' @param min_rel_score Numeric. Minimum relative score (0-1) threshold
#'   for edge inclusion. Default `0`.
#'
#' @return A directed `igraph`. Vertex attributes: `name`, `node_type`
#'   (`"TF"` or `"gene"`). Edge attributes: `weight` (rel_score),
#'   `edge_type` (`"TF_target"`), `tf_id`, `strand`.
#' @export
#'
#' @examples
#' # A small GRN table in the format returned by evi_scan_jaspar()
#' # (illustrative scores)
#' grn <- tibble::tibble(
#'   tf          = c("RELA", "RELA", "STAT3", "SP1", "SP1"),
#'   tf_id       = c("MA0107.1", "MA0107.1", "MA0144.2", "MA0079.3",
#'                   "MA0079.3"),
#'   target_gene = c("TNF", "IL6", "IL6", "TNF", "IL6"),
#'   score       = c(12.0, 11.5, 10.9, 10.8, 10.2),
#'   rel_score   = c(0.92, 0.88, 0.87, 0.86, 0.85),
#'   strand      = c("+", "-", "+", "+", "-"),
#'   start       = c(150L, 200L, 310L, 100L, 420L),
#'   end         = c(160L, 210L, 320L, 109L, 429L)
#' )
#' g_grn <- evi_grn_to_graph(grn)
#' igraph::vcount(g_grn)
#' table(igraph::V(g_grn)$node_type)
evi_grn_to_graph <- function(grn_table, min_rel_score = 0) {
  edges <- grn_table |>
    dplyr::filter(.data$rel_score >= min_rel_score) |>
    dplyr::transmute(
      from      = .data$tf,
      to        = .data$target_gene,
      weight    = .data$rel_score,
      edge_type = "TF_target",
      tf_id     = .data$tf_id,
      strand    = .data$strand
    ) |>
    dplyr::distinct()

  if (nrow(edges) == 0L) {
    return(igraph::make_empty_graph(n = 0L, directed = TRUE))
  }

  all_names <- unique(c(edges$from, edges$to))
  tf_names  <- unique(edges$from)

  node_df <- tibble::tibble(
    name      = all_names,
    # TF role takes precedence over gene role
    node_type = dplyr::if_else(all_names %in% tf_names, "TF", "gene")
  )

  igraph::graph_from_data_frame(
    d        = edges,
    directed = TRUE,
    vertices = node_df
  )
}

# -------------------------------------------------------------------------
# Helpers internos
# -------------------------------------------------------------------------

#' Convert a TFBSTools SiteSetList to a GRN tibble
#'
#' `searchSeq(<PWMatrixList>, <DNAStringSet>)` returns a flat SiteSetList,
#' one SiteSet per matrix x sequence (named e.g. `"MA0107.1.TNF"`), not a
#' list nested by gene. TFBSTools' own data.frame coercion flattens it and
#' carries the sequence name (`seqnames`), matrix ID and TF name per site.
#'
#' @noRd
.evi_hits_to_tibble <- function(hits) {
  if (length(hits) == 0L) return(.evi_empty_grn_tibble())
  df <- methods::as(hits, "data.frame")
  if (nrow(df) == 0L) return(.evi_empty_grn_tibble())

  tibble::tibble(
    tf          = as.character(df$TF),
    tf_id       = as.character(df$ID),
    target_gene = as.character(df$seqnames),
    score       = as.numeric(df$absScore),
    rel_score   = as.numeric(df$relScore),
    strand      = as.character(df$strand),
    start       = as.integer(df$start),
    end         = as.integer(df$end)
  )
}

#' Restrict a GRN table to the TFs that enter the network
#'
#' JASPAR scans every vertebrate matrix against every promoter, and motif
#' matches are so common in a 2.2-kb promoter that about 800 TFs reach each
#' one, even at a 95% score. Integrated as they are, these TFs made 95-98%
#' of the network edges and every topology metric reflected them.
#' `"gene_set"` keeps only TFs that are themselves in the analysed gene
#' set; `"all"` keeps every TF.
#'
#' TF names are upper-cased first: matrices derived from mouse are named
#' in mouse case (`"Irf1"`), so without this IRF1 the TF and IRF1 the gene
#' were two unconnected nodes. Heterodimer matrices (`"FOS::JUN"`) never
#' match a gene symbol, so `"gene_set"` leaves them out.
#'
#' @param grn_table Tibble returned by [evi_scan_jaspar()].
#' @param tf_scope Character. `"gene_set"` or `"all"`.
#' @param genes Character. The gene set. Default: the scanned genes
#'   (`target_gene`).
#' @noRd
.evi_scope_grn <- function(grn_table, tf_scope = c("gene_set", "all"),
                           genes = NULL) {
  tf_scope <- match.arg(tf_scope)
  if (is.null(grn_table) || nrow(grn_table) == 0L) return(grn_table)
  grn_table$tf <- toupper(grn_table$tf)
  if (tf_scope == "all") return(grn_table)
  if (is.null(genes)) genes <- unique(grn_table$target_gene)
  grn_table[grn_table$tf %in% toupper(genes), , drop = FALSE]
}

#' Collapse TF binding sites to one row per TF-gene pair
#'
#' [evi_scan_jaspar()] returns one row per binding site, so a TF usually
#' appears many times on the same promoter (133404 sites but 9772 TF-gene
#' pairs for 15 inflammation genes). Used as network edges, sites made the
#' regulatory layer 99.8% of the graph and drove every topology metric.
#' Each pair keeps its best site: `rel_score` is the maximum, `tf_id` the
#' matrix of that site, and `n_sites` the number of sites.
#'
#' @param grn_table Tibble returned by [evi_scan_jaspar()].
#' @return A tibble with columns `tf`, `target_gene`, `tf_id`, `rel_score`,
#'   `n_sites`, one row per TF-gene pair.
#' @noRd
.evi_grn_pairs <- function(grn_table) {
  grn_table |>
    dplyr::group_by(.data$tf, .data$target_gene) |>
    dplyr::summarise(
      tf_id     = .data$tf_id[which.max(.data$rel_score)],
      rel_score = max(.data$rel_score),
      n_sites   = dplyr::n(),
      .groups   = "drop"
    )
}

#' Genomic window of a promoter around the TSS
#'
#' The transcription start site is the 5' end of the transcript: the lowest
#' coordinate (`transcript_start`) on the + strand, but the highest
#' (`transcript_end`) on the - strand. `upstream` always means 5' of the
#' TSS in the transcript's own orientation.
#'
#' @param transcript_start,transcript_end Integer. BioMart transcript
#'   coordinates (1-based, `start <= end` on both strands).
#' @param strand Integer. `1` or `-1`, as BioMart returns it.
#' @param upstream,downstream Integer. Bases 5' and 3' of the TSS.
#' @return A list with `start`, `end` (genomic, `start <= end`) and
#'   `strand` (`"+"` or `"-"`).
#' @noRd
.evi_promoter_window <- function(transcript_start, transcript_end, strand,
                                 upstream, downstream) {
  if (strand == 1L) {
    tss <- transcript_start
    list(start = max(1L, tss - upstream), end = tss + downstream,
         strand = "+")
  } else {
    tss <- transcript_end
    list(start = max(1L, tss - downstream), end = tss + upstream,
         strand = "-")
  }
}

#' Empty GRN tibble with correct schema
#' @noRd
.evi_empty_grn_tibble <- function() {
  tibble::tibble(
    tf          = character(),
    tf_id       = character(),
    target_gene = character(),
    score       = numeric(),
    rel_score   = numeric(),
    strand      = character(),
    start       = integer(),
    end         = integer()
  )
}
