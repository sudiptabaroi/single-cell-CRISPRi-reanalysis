#!/usr/bin/env Rscript
# 08c_target_stats.R -- per-target power and knockdown, for the confound checks.
#
#   Rscript scripts/08c_target_stats.R GWAS
#   Rscript scripts/08c_target_stats.R RQC
#
# WHY
#
# Nan et al. classified 21 of their perturbations as functional and the rest
# as not. In our reanalysis the two groups have almost identical hit counts
# (median 51 vs 52). Before that can be reported, two ordinary explanations
# have to be ruled out:
#
#   1. power     - a target carried by more cells yields more hits
#   2. knockdown - a target silenced harder yields more hits
#
# Their functional set required >=30% knockdown by construction, so if
# anything it should be favoured on (2). This script collects both, per
# target, so the comparison can be made as a model rather than a bare
# two-group test:
#
#     hits ~ log(cells) + knockdown_log2fc + group
#
# Reads the post-QC object and the CSVs written by 08_verify.R. Writes one
# tidy table. Changes nothing. Takes a few minutes, almost all of it reading
# the object.

suppressPackageStartupMessages({ library(sceptre) })

args   <- commandArgs(trailingOnly = TRUE)
screen <- if (length(args) >= 1) args[1] else "GWAS"
if (!screen %in% c("GWAS", "RQC")) stop("screen must be GWAS or RQC")

find_root <- function() {
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "scripts", "03_import_qc.R"))) {
    p <- dirname(d)
    if (identical(p, d)) stop("cannot locate project root (no scripts/03_import_qc.R above ", getwd(), ")")
    d <- p
  }
  d
}
ROOT <- find_root()
PROC <- file.path(ROOT, "data", "processed")
RES  <- file.path(ROOT, "results")
TAB  <- file.path(RES, "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
cat("project root: ", ROOT, "\n", sep = "")

# ------------------------------------------------------- the saved object
ck <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
if (!file.exists(ck)) stop("post-QC checkpoint not found: ", ck)
cat("reading ", basename(ck), " (", round(file.size(ck) / 1e6), " MB) ...\n", sep = "")
obj <- readRDS(ck)

slot_or <- function(nm, default = NULL) {
  if (nm %in% methods::slotNames(obj)) methods::slot(obj, nm) else default
}

cov <- slot_or("covariate_data_frame")
if (is.null(cov)) stop("object has no covariate_data_frame")
n_all <- nrow(cov)

# Cells surviving QC. Fall back to all cells rather than failing, but say so,
# because the per-target counts mean different things in the two cases.
in_use <- slot_or("cells_in_use")
if (is.null(in_use) || !length(in_use)) {
  keep <- seq_len(n_all)
  cat("NOTE: cells_in_use is empty; counting over ALL ", n_all, " cells\n", sep = "")
} else {
  keep <- as.integer(in_use)
}
cat("cells: ", format(n_all, big.mark = ","), " total, ",
    format(length(keep), big.mark = ","), " in use\n", sep = "")

# A slot may hold cell positions as indices or as a logical mask over all
# cells. Accept either; drop anything out of range rather than indexing past
# the end, which would be a silent corruption rather than an error.
as_idx <- function(v) {
  if (is.null(v) || !length(v)) return(integer(0))
  if (is.logical(v)) {
    if (length(v) != n_all) return(integer(0))
    return(which(v))
  }
  v <- suppressWarnings(as.integer(v))
  v <- v[!is.na(v) & v >= 1L & v <= n_all]
  unique(v)
}

# --------------------------------------------- cells per target, two routes
# Route A: a per-target list that sceptre already built.
# Route B: build it from the per-guide assignment plus the guide->target map.
# Whichever is used is printed, so a wrong assumption is visible.
# The assignment list may be keyed by INDIVIDUAL GUIDE (ABCC8-1, ABCC8-2, ...)
# or already by target -- sceptre's grna_group_idxs is keyed by guide. So take
# whatever list is there, then resolve every key to a target through
# grna_target_data_frame, which is the authority, and union the cell sets.
# Counting the raw keys would have given 204 "targets" for a 42-target screen.
per_key <- NULL
route   <- NA_character_

ga <- slot_or("grna_assignments")
if (is.list(ga) && !is.null(ga[["grna_group_idxs"]])) {
  per_key <- ga[["grna_group_idxs"]]
  route <- "grna_assignments$grna_group_idxs"
} else if (is.list(ga) && length(ga) && !is.null(names(ga)) &&
           (is.numeric(ga[[1]]) || is.logical(ga[[1]]))) {
  per_key <- ga
  route <- "grna_assignments (named list of cell positions)"
}
if (is.null(per_key) || !length(per_key)) {
  asg <- slot_or("initial_grna_assignment_list")
  if (!is.null(asg) && length(asg)) {
    per_key <- asg
    route <- "initial_grna_assignment_list"
  }
}
if (is.null(per_key) || !length(per_key) || is.null(names(per_key)) ||
    !any(nzchar(names(per_key)))) {
  cat("\nslots available: ", paste(methods::slotNames(obj), collapse = ", "), "\n", sep = "")
  stop("could not recover a named per-guide or per-target assignment list; ",
       "send the slot list above and this can be fixed in one pass")
}

gtdf <- slot_or("grna_target_data_frame")
key2target <- NULL
if (!is.null(gtdf) && all(c("grna_id", "grna_target") %in% names(gtdf))) {
  key2target <- stats::setNames(as.character(gtdf$grna_target),
                                as.character(gtdf$grna_id))
}
targets_known <- if (is.null(key2target)) character(0) else unique(unname(key2target))

acc <- list()
unresolved <- character(0)
for (k in names(per_key)) {
  tg <- if (!is.null(key2target) && k %in% names(key2target)) unname(key2target[[k]])
        else if (k %in% targets_known) k
        else NA_character_
  if (is.na(tg) || !nzchar(tg)) { unresolved <- c(unresolved, k); tg <- k }
  acc[[tg]] <- c(acc[[tg]], as_idx(per_key[[k]]))
}
per_target <- lapply(acc, unique)

cat("assignments taken from: ", route, "\n", sep = "")
cat("  ", length(per_key), " keys -> ", length(per_target), " targets",
    if (!is.null(key2target)) " (via grna_target_data_frame)" else
      " (no guide->target map found; keys used as given)", "\n", sep = "")
if (length(unresolved)) {
  cat("  ", length(unresolved), " key(s) had no target in the map, kept as-is: ",
      paste(utils::head(unresolved, 6), collapse = ", "),
      if (length(unresolved) > 6) ", ..." else "", "\n", sep = "")
}

tcells <- data.frame(
  grna_target = names(per_target),
  cells       = vapply(per_target,
                       function(v) length(intersect(v, keep)),
                       integer(1)),
  row.names   = NULL, stringsAsFactors = FALSE)
tcells <- tcells[!grepl("non[-_ ]?targeting|^nt$|^ntc$|^safe", tcells$grna_target,
                        ignore.case = TRUE), , drop = FALSE]
if (nrow(tcells) == 0L) stop("every target was filtered out as non-targeting; check the names from ", route)
if (all(tcells$cells == 0L)) {
  stop("every target came back with 0 cells, so the assignment shape was misread via: ", route,
       ". Nothing was written. Send this message and the slot list above.")
}
cat("targets with cell counts: ", nrow(tcells),
    "  (median ", stats::median(tcells$cells), " cells)\n", sep = "")

# ---------------------------------------------------- the result CSVs
# 08_verify.R writes to results/; a later tidy-up may have moved them to
# results/tables/. Look in both before giving up.
find_csv <- function(stem) {
  for (p in c(file.path(RES, stem), file.path(TAB, stem))) if (file.exists(p)) return(p)
  NA_character_
}

hits_n <- data.frame(grna_target = character(), hits = integer(),
                     stringsAsFactors = FALSE)
f <- find_csv(sprintf("discovery_hits_%s.csv", screen))
if (is.na(f)) {
  cat("NOTE: discovery_hits_", screen, ".csv not found; hits column will be NA\n", sep = "")
} else {
  h <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (!"grna_target" %in% names(h)) stop(basename(f), " has no grna_target column; found: ",
                                         paste(names(h), collapse = ", "))
  tb <- table(as.character(h$grna_target))
  hits_n <- data.frame(grna_target = names(tb), hits = as.integer(tb),
                       row.names = NULL, stringsAsFactors = FALSE)
  cat("hits read: ", format(nrow(h), big.mark = ","), " rows over ",
      nrow(hits_n), " targets\n", sep = "")
}

kd <- data.frame(grna_target = character(), knockdown_log2fc = numeric(),
                 stringsAsFactors = FALSE)
f <- find_csv(sprintf("power_check_%s.csv", screen))
if (is.na(f)) {
  cat("NOTE: power_check_", screen, ".csv not found; knockdown column will be NA\n", sep = "")
} else {
  p <- utils::read.csv(f, stringsAsFactors = FALSE)
  lf <- grep("log.?2.?fold.?change|log2fc", names(p), ignore.case = TRUE, value = TRUE)
  if (!"grna_target" %in% names(p) || !length(lf)) {
    cat("NOTE: ", basename(f), " columns are: ", paste(names(p), collapse = ", "),
        "\n      no usable target/log2FC pair; knockdown column will be NA\n", sep = "")
  } else {
    v <- suppressWarnings(as.numeric(p[[lf[1]]]))
    g <- as.character(p$grna_target)
    ok <- !is.na(v) & !is.na(g)
    # One positive-control pair per target is expected. If a target has more,
    # keep the strongest knockdown and say how many were collapsed.
    agg <- tapply(v[ok], g[ok], min)
    dup <- sum(table(g[ok]) > 1)
    if (dup) cat("NOTE: ", dup, " target(s) had >1 power-check row; kept the strongest\n", sep = "")
    kd <- data.frame(grna_target = names(agg), knockdown_log2fc = as.numeric(agg),
                     row.names = NULL, stringsAsFactors = FALSE)
    cat("knockdown read from column '", lf[1], "' for ", nrow(kd), " targets\n", sep = "")
  }
}

# ------------------------------------------- Nan et al.'s own classification
# From Fig. 1c (the 21 effectively perturbed genes) and Supplementary Table 2
# (knockdown test, 45 genes, 34 at adjusted p < 0.05) of
# doi:10.1038/s42255-025-01407-6. Published metadata, not measurements.
FUNC21 <- c("KANK1","COBLL1","MPHOSPH9","PCSK1","ANKH","CALCOCO2","SLC30A8","SND1",
            "ZZEF1","PTPRT","THADA","SFI1","MACF1","WFS1","KLHL42","ABCC8","GRB14",
            "ANKRD36C","ZHX3","MADD","MLX")
KD_OK_NONFUNC <- c("CAMK2B","CEP68","CPA1","GIPR","KCNK16","MINDY1","PELO","PIM3",
                   "PNPLA3","POC5","SCTR","SGSM2","SLC16A11")

# ------------------------------------------------- do the two sources agree?
# The hits file is keyed by target, so its target count is the truth. If the
# assignment list produced many more keys than that, they are guides and were
# not resolved -- the exact failure this script hit the first time (204 keys
# for a 42-target screen). Stop rather than write a per-guide table labelled
# as per-target.
if (nrow(hits_n) > 0L) {
  if (nrow(tcells) > 1.5 * nrow(hits_n)) {
    cat("\nfirst few assignment keys: ",
        paste(utils::head(tcells$grna_target, 6), collapse = ", "), "\n", sep = "")
    stop(nrow(tcells), " keys with cell counts but only ", nrow(hits_n),
         " targets in the hits file. The keys are almost certainly individual ",
         "guides that were not resolved to targets. Nothing was written.")
  }
  only_cells <- setdiff(tcells$grna_target, hits_n$grna_target)
  only_hits  <- setdiff(hits_n$grna_target, tcells$grna_target)
  if (length(only_cells)) cat("targets with cells but no hits: ",
                              paste(only_cells, collapse = ", "), "\n", sep = "")
  if (length(only_hits))  cat("targets with hits but no cell count: ",
                              paste(only_hits, collapse = ", "), "\n", sep = "")
}

# -------------------------------------------------------------- join and write
d <- merge(tcells, hits_n, by = "grna_target", all.x = TRUE)
d <- merge(d, kd,          by = "grna_target", all.x = TRUE)
d$hits[is.na(d$hits)] <- 0L
d$screen <- screen
d$paper_group <- if (screen == "GWAS") {
  ifelse(d$grna_target %in% FUNC21, "functional",
  ifelse(d$grna_target %in% KD_OK_NONFUNC, "kd_ok_nonfunctional", "other"))
} else NA_character_
d <- d[order(-d$hits), ]

out <- file.path(TAB, sprintf("target_stats_%s.csv", screen))
utils::write.csv(d, out, row.names = FALSE)

# ------------------------------------------------------------------ summary
# Deliberately compact: a full dump of this table is not useful in a terminal
# and the CSV holds everything.
cat("\n--- ", screen, ": ", nrow(d), " targets ---\n", sep = "")
cat(sprintf("  %-12s %8s %7s %10s  %s\n", "target", "cells", "hits", "kd log2FC", "group"))
show <- head(d, 8)
for (i in seq_len(nrow(show))) {
  cat(sprintf("  %-12s %8s %7d %10s  %s\n", show$grna_target[i],
              format(show$cells[i], big.mark = ","), show$hits[i],
              if (is.na(show$knockdown_log2fc[i])) "-" else sprintf("%+.3f", show$knockdown_log2fc[i]),
              if (is.na(show$paper_group[i])) "" else show$paper_group[i]))
}
if (nrow(d) > 8) cat("  ... and ", nrow(d) - 8, " more, all in the CSV\n", sep = "")

if (screen == "GWAS") {
  cat("\n  group medians (cells / hits / knockdown log2FC)\n")
  for (g in c("functional", "kd_ok_nonfunctional", "other")) {
    s <- d[d$paper_group == g, ]
    if (!nrow(s)) next
    cat(sprintf("    %-20s n=%2d  %8.0f %7.0f %10s\n", g, nrow(s),
                stats::median(s$cells, na.rm = TRUE),
                stats::median(s$hits,  na.rm = TRUE),
                if (all(is.na(s$knockdown_log2fc))) "-" else
                  sprintf("%+.3f", stats::median(s$knockdown_log2fc, na.rm = TRUE))))
  }
  miss <- setdiff(c(FUNC21, KD_OK_NONFUNC), d$grna_target)
  if (length(miss)) cat("\n  in the paper's lists but not among our targets: ",
                        paste(miss, collapse = ", "), "\n", sep = "")
}

cat("\nwrote ", out, "\n", sep = "")
