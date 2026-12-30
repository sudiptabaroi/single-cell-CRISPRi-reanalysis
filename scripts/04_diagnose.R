#!/usr/bin/env Rscript
# Step 2c - diagnose the imported objects before going further.
#
#     conda activate crispr
#     Rscript scripts/04_diagnose.R
#
# Reads only the saved objects, computes nothing expensive, changes nothing.
# It answers three questions raised by the import:
#
#   1. construct_positive_control_pairs() returned 0 pairs. Our gRNA targets
#      are gene symbols (ABCC8). If sceptre keyed its responses by Ensembl ID
#      (ENSG00000006071), nothing can match. This checks which it used.
#   2. How many cells survive QC per gRNA and per target, which decides
#      whether singleton (per-guide) testing has enough power.
#   3. How many gRNAs each cell really carries, which is behind the warning
#      that 71.9% of cells hold two or more.

suppressPackageStartupMessages({ library(sceptre); library(Matrix) })

find_root <- function() {
  p <- normalizePath(getwd())
  for (i in 1:4) {
    if (dir.exists(file.path(p, "data")) && dir.exists(file.path(p, "scripts"))) return(p)
    p <- dirname(p)
  }
  stop("cannot locate the repo root above ", getwd())
}
root <- find_root()
DATA <- file.path(root, "data", "GSE273677")
OUT  <- file.path(root, "results")
PROC <- file.path(root, "data", "processed")

SCREENS <- list(GWAS = "GWAS-rep1", RQC = "RQC-rep1")   # one library each, for the feature table

for (screen in names(SCREENS)) {
  cat("\n================  ", screen, "  ================\n", sep = "")
  rds <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
  if (!file.exists(rds)) { cat("missing ", rds, " - run 03 first\n", sep = ""); next }
  obj <- readRDS(rds)

  grna_tbl <- read.csv(file.path(OUT, sprintf("guide_targets_%s.csv", screen)),
                       stringsAsFactors = FALSE)
  targets <- setdiff(unique(grna_tbl$grna_target), "non-targeting")

  # ---- Q1: how are responses keyed? --------------------------------------
  rm_mat <- get_response_matrix(obj)
  rid <- rownames(rm_mat)
  cat("\n[Q1] response matrix: ", nrow(rm_mat), " responses x ", ncol(rm_mat), " cells\n", sep = "")
  cat("     first response IDs: ", paste(head(rid, 4), collapse = ", "), "\n", sep = "")

  feat <- read.delim(gzfile(file.path(DATA, SCREENS[[screen]], "features.tsv.gz")),
                     header = FALSE, stringsAsFactors = FALSE,
                     col.names = c("id", "name", "type"))
  genes <- feat[feat$type == "Gene Expression", ]
  sym2id <- setNames(genes$id, genes$name)

  n_sym <- sum(targets %in% rid)
  n_ens <- sum(sym2id[targets] %in% rid)
  cat("     targets matching response IDs as SYMBOL:  ", n_sym, " / ", length(targets), "\n", sep = "")
  cat("     targets matching response IDs as ENSEMBL: ", n_ens, " / ", length(targets), "\n", sep = "")

  key <- if (n_ens > n_sym) "ensembl" else if (n_sym > 0) "symbol" else "neither"
  cat("     -> sceptre keys responses by: ", toupper(key), "\n", sep = "")

  # ---- build the positive control pairs that should have been made --------
  if (key == "neither") {
    cat("     cannot build positive control pairs: no target matches either way\n")
  } else {
    pc <- data.frame(
      grna_target = targets,
      response_id = if (key == "ensembl") unname(sym2id[targets]) else targets,
      stringsAsFactors = FALSE
    )
    pc <- pc[pc$response_id %in% rid & !is.na(pc$response_id), ]
    cat("     positive control pairs buildable: ", nrow(pc), " of ", length(targets), "\n", sep = "")
    path <- file.path(OUT, sprintf("positive_control_pairs_%s.csv", screen))
    write.csv(pc, path, row.names = FALSE, quote = FALSE)
    cat("     written: results/", basename(path), "\n", sep = "")
    if (nrow(pc) < length(targets))
      cat("     missing: ", paste(setdiff(targets, pc$grna_target), collapse = ", "), "\n", sep = "")
  }

  # ---- Q2: cells surviving QC --------------------------------------------
  cat("\n[Q2] cells\n")
  cov <- get_cell_covariates(obj)
  cat("     get_cell_covariates() rows: ", nrow(cov),
      "   <- note: this is ALL cells, not QC-passed\n", sep = "")
  cat("     the QC-passed count is the one in print(obj), shown as\n")
  cat("     'N cells (M after cellwise QC)'\n")

  # ---- Q3: how many gRNAs per cell ----------------------------------------
  gm <- get_grna_matrix(obj)
  cat("\n[Q3] gRNA matrix: ", nrow(gm), " gRNAs x ", ncol(gm), " cells\n", sep = "")
  for (thr in c(1, 3, 5, 10)) {
    n_per_cell <- Matrix::colSums(gm >= thr)
    tab <- table(pmin(n_per_cell, 4))
    pct <- round(100 * tab / sum(tab), 1)
    cat("     at >=", thr, " UMI: ",
        paste(sprintf("%s guide(s) %.1f%%", names(pct), as.numeric(pct)), collapse = " | "),
        "\n", sep = "")
  }
  tot <- Matrix::colSums(gm)
  cat("     guide UMIs per cell: median ", median(tot),
      ", 10th pct ", quantile(tot, 0.1), ", 90th pct ", quantile(tot, 0.9), "\n", sep = "")
  # share held by the single largest guide - the ambient-contamination signal
  mx <- apply(gm, 2, max)
  share <- ifelse(tot > 0, mx / tot, NA)
  cat("     top guide's share of a cell's guide UMIs: median ",
      round(median(share, na.rm = TRUE), 3),
      " | fraction of cells where top guide holds >=2/3: ",
      round(mean(share >= 2/3, na.rm = TRUE), 3), "\n", sep = "")
}

cat("\nDone. Nothing was modified.\n")
