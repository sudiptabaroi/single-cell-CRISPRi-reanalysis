#!/usr/bin/env Rscript
# 08b_qc_breakdown.R -- what each cellwise QC filter removed (read-only).
#
#   Rscript scripts/08b_qc_breakdown.R GWAS
#   Rscript scripts/08b_qc_breakdown.R RQC
#
# WHY THIS EXISTS
#
# The QC figure used to carry five percentages that had been read off
# SCEPTRE's own run_qc plots by eye and typed into the Python script. That
# is the only place in this pipeline where a number entered by hand, and a
# hand-copied constant in a public pipeline is exactly the thing a reader
# cannot check. This script recomputes those percentages from the saved
# object and writes them to a CSV that the figure then reads.
#
# HOW IT CHECKS ITSELF
#
# A reconstruction is only worth having if you can tell when it is wrong.
# SCEPTRE records which cells survived QC, so this script compares the union
# of its own recomputed filters against that recorded survivor count. If the
# two agree, the reconstruction reproduces what SCEPTRE actually did. If they
# disagree, the script says so loudly and writes the discrepancy into the CSV
# rather than quietly producing plausible wrong numbers.
#
# Reads data/processed/sceptre_<screen>_qc.rds (written by 03_import_qc.R).
# Writes results/tables/qc_breakdown_<screen>.csv and prints a summary.
# Modifies nothing.

suppressPackageStartupMessages({ library(sceptre) })

args   <- commandArgs(trailingOnly = TRUE)
screen <- if (length(args) >= 1) args[1] else "RQC"
stopifnot(screen %in% c("GWAS", "RQC"))

find_root <- function() {
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "scripts", "03_import_qc.R"))) {
    p <- dirname(d); if (identical(p, d)) stop("cannot locate project root")
    d <- p
  }
  d
}
ROOT <- find_root()
PROC <- file.path(ROOT, "data", "processed")
TAB  <- file.path(ROOT, "results", "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

ck <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
if (!file.exists(ck)) stop("post-QC checkpoint not found: ", ck)
cat("reading ", basename(ck), " (",
    format(round(file.size(ck) / 1e6, 1)), " MB)\n", sep = "")
obj <- readRDS(ck)

# --------------------------------------------------------------- structure
# Printed so that if any assumption below is wrong, the fix is one round
# trip rather than several.
cat("\n--- object structure ---\n")
cat("slots: ", paste(slotNames(obj), collapse = ", "), "\n")

slot_or <- function(nm, default = NULL) {
  if (nm %in% slotNames(obj)) slot(obj, nm) else default
}

cov <- slot_or("covariate_data_frame")
if (is.null(cov)) stop("no covariate_data_frame slot: cannot reconstruct QC")
cat("covariates: ", paste(names(cov), collapse = ", "), "\n")
n_all <- nrow(cov)
cat("cells in the object: ", format(n_all, big.mark = ","), "\n")

in_use <- slot_or("cells_in_use")
n_kept <- if (!is.null(in_use) && length(in_use)) length(in_use) else NA_integer_
cat("cells recorded as surviving QC: ",
    if (is.na(n_kept)) "not recorded" else format(n_kept, big.mark = ","), "\n")

low_moi <- isTRUE(slot_or("low_moi", FALSE))
cat("MOI: ", if (low_moi) "low" else "high", "\n")

# Printed for the record: SCEPTRE's own cutoffs and removal tally, so the CSV
# can be audited against them without re-opening an 870 MB object.
for (nm in c("cellwise_qc_thresholds", "cell_removal_metrics")) {
  v <- slot_or(nm)
  if (!is.null(v)) {
    cat("\n", nm, ":\n", sep = "")
    out <- utils::capture.output(utils::str(v, max.level = 2, vec.len = 6))
    cat(paste0("  ", head(out, 14)), sep = "\n")
  }
}

# A slot can hold a mask either as a logical vector over all cells or as a
# vector of cell indices. Accept both; return NULL if it is neither.
to_mask <- function(v, n) {
  if (is.null(v) || !length(v)) return(NULL)
  if (is.logical(v) && length(v) == n) return(v)
  if (is.numeric(v)) {
    if (length(v) == n && all(v %in% c(0, 1))) return(as.logical(v))
    idx <- v[v >= 1 & v <= n]
    if (!length(idx)) return(NULL)
    m <- rep(FALSE, n); m[idx] <- TRUE; return(m)
  }
  NULL
}

# -------------------------------------------------------------- thresholds
# SCEPTRE's documented defaults, used when the object does not carry the
# value. Each is reported below with its source so the CSV says which
# numbers came from the object and which from the defaults.
defaults <- list(response_n_umis_range    = c(0.01, 0.99),
                 response_n_nonzero_range = c(0.01, 0.99),
                 p_mito_threshold         = 0.2)
src <- list()
get_par <- function(nm) {
  v <- slot_or(nm)
  if (is.null(v) || !length(v)) { src[[nm]] <<- "sceptre default"; defaults[[nm]] }
  else                          { src[[nm]] <<- "from object";     v }
}
umi_rng   <- get_par("response_n_umis_range")
nz_rng    <- get_par("response_n_nonzero_range")
mito_thr  <- get_par("p_mito_threshold")

cat("\n--- thresholds ---\n")
cat(sprintf("  response_n_umis_range    : %s  (%s)\n",
            paste(umi_rng, collapse = " - "), src[["response_n_umis_range"]]))
cat(sprintf("  response_n_nonzero_range : %s  (%s)\n",
            paste(nz_rng, collapse = " - "), src[["response_n_nonzero_range"]]))
cat(sprintf("  p_mito_threshold         : %s  (%s)\n",
            mito_thr, src[["p_mito_threshold"]]))

# A range given as percentiles (both values between 0 and 1) is turned into
# data values the same way SCEPTRE does, with stats::quantile.
as_cut <- function(x, rng) {
  if (all(rng >= 0 & rng <= 1) && rng[2] <= 1) unname(stats::quantile(x, rng))
  else rng
}

col <- function(...) {
  for (nm in c(...)) if (nm %in% names(cov)) return(cov[[nm]])
  NULL
}

# ------------------------------------------------------------- the filters
masks <- list()   # TRUE = this cell is REMOVED by this filter

x <- col("response_n_umis")
if (!is.null(x)) {
  cut <- as_cut(x, umi_rng)
  masks[["N response UMIs"]] <- x < cut[1] | x > cut[2]
  cat(sprintf("\n  N response UMIs  kept between %.0f and %.0f\n", cut[1], cut[2]))
}

x <- col("response_n_nonzero")
if (!is.null(x)) {
  cut <- as_cut(x, nz_rng)
  masks[["N nonzero responses"]] <- x < cut[1] | x > cut[2]
  cat(sprintf("  N nonzero responses  kept between %.0f and %.0f\n", cut[1], cut[2]))
}

x <- col("response_p_mito", "p_mito")
if (!is.null(x)) {
  masks[["Percent mito"]] <- x > mito_thr
  cat(sprintf("  Percent mito  removed above %.2f\n", mito_thr))
}

# Low MOI only: SCEPTRE additionally drops every cell that did not end up
# with exactly one gRNA. It records those cells itself, in a slot named for
# exactly that, so take them from there and only fall back to counting the
# assignment if the slot is missing.
if (low_moi) {
  m <- to_mask(slot_or("cells_w_zero_or_twoplus_grnas"), n_all)
  how <- "from cells_w_zero_or_twoplus_grnas"
  if (is.null(m)) {
    gpc <- slot_or("grnas_per_cell")
    if (!is.null(gpc) && length(gpc) == n_all) {
      m <- gpc != 1L; how <- "counted from grnas_per_cell"
    }
  }
  if (is.null(m)) {
    asg <- slot_or("initial_grna_assignment_list")
    if (!is.null(asg)) {
      gpc <- integer(n_all)
      for (v in asg) { idx <- v[v >= 1 & v <= n_all]; gpc[idx] <- gpc[idx] + 1L }
      m <- gpc != 1L; how <- "counted from initial_grna_assignment_list"
    }
  }
  if (!is.null(m)) {
    masks[["Zero or 2+ gRNAs"]] <- m
    cat("  Zero or 2+ gRNAs  removed (low MOI), ", how, "\n", sep = "")
  } else {
    cat("  Zero or 2+ gRNAs  COULD NOT BE RECOMPUTED - the self-check below will fail\n")
  }
}

extra <- slot_or("additional_cells_to_remove")
n_extra <- if (is.null(extra)) 0L else length(extra)
masks[["User-specified"]] <- {
  m <- rep(FALSE, n_all); if (n_extra) m[extra] <- TRUE; m
}

# ---------------------------------------------------------------- the union
# The headline bar. It is NOT the sum of the others: a cell failing three
# filters is removed once, so the union is smaller than the total. That is
# the whole reason this bar is on the figure.
union <- Reduce(`|`, masks)
n_removed <- sum(union)

cat("\n--- per filter ---\n")
rows <- data.frame(filter = character(), cells_removed = integer(),
                   percent = numeric(), stringsAsFactors = FALSE)
for (nm in names(masks)) {
  k <- sum(masks[[nm]])
  cat(sprintf("  %-22s %7s  %6.2f%%\n", nm, format(k, big.mark = ","),
              100 * k / n_all))
  rows <- rbind(rows, data.frame(filter = nm, cells_removed = k,
                                 percent = 100 * k / n_all))
}
cat(sprintf("  %-22s %7s  %6.2f%%   <- the UNION, not the sum\n", "Any filter",
            format(n_removed, big.mark = ","), 100 * n_removed / n_all))
cat(sprintf("  (the percentages above add to %.2f%%, because a cell can fail more than one)\n",
            sum(rows$percent)))

# ------------------------------------------------------------- self-check
agree <- NA; delta <- NA_integer_
if (!is.na(n_kept)) {
  delta <- (n_all - n_removed) - n_kept
  agree <- (delta == 0)
  cat("\n--- self-check against what SCEPTRE recorded ---\n")
  cat(sprintf("  reconstruction keeps : %s\n", format(n_all - n_removed, big.mark = ",")))
  cat(sprintf("  SCEPTRE kept         : %s\n", format(n_kept, big.mark = ",")))
  if (agree) {
    cat("  AGREE - these percentages reproduce SCEPTRE's own QC exactly.\n")
  } else {
    cat(sprintf("  DISAGREE by %d cells.\n", delta))
    cat("  Do NOT use these percentages without resolving this. The most likely\n")
    cat("  cause is a threshold that the object does not store and that the\n")
    cat("  default above does not match. The figure script will refuse them.\n")
  }
}

# ------------------------------- second check, against SCEPTRE's own tally
# cell_removal_metrics is SCEPTRE's record of how many cells each filter
# took. The reconstruction above never consults it, so agreement here is
# independent evidence that the recomputation is right -- and it is what
# lets the figure cite a derived number rather than a copied one.
crm <- slot_or("cell_removal_metrics")
key <- c("N response UMIs"     = "n_cells_rm_n_umis",
         "N nonzero responses" = "n_cells_rm_n_responses",
         "Percent mito"        = "n_cells_rm_p_mito",
         "Zero or 2+ gRNAs"    = "n_cells_rm_zero_twoplus_grnas",
         "User-specified"      = "n_cells_rm_user_specified",
         "Any filter"          = "n_cells_rm_total")
reported <- function(f) {
  k <- key[[f]]
  if (is.null(crm) || is.null(k) || !(k %in% names(crm))) NA_integer_
  else as.integer(crm[[k]])
}

out <- rbind(rows, data.frame(filter = "Any filter", cells_removed = n_removed,
                              percent = 100 * n_removed / n_all))
out$sceptre_reported <- vapply(out$filter, reported, integer(1))
out$matches_sceptre  <- out$sceptre_reported == out$cells_removed

if (!is.null(crm)) {
  cat("\n--- second check, against SCEPTRE's own cell_removal_metrics ---\n")
  for (i in seq_len(nrow(out)))
    cat(sprintf("  %-22s recomputed %7s   sceptre %7s   %s\n", out$filter[i],
                format(out$cells_removed[i], big.mark = ","),
                if (is.na(out$sceptre_reported[i])) "-" else
                  format(out$sceptre_reported[i], big.mark = ","),
                if (isTRUE(out$matches_sceptre[i])) "match" else
                if (is.na(out$matches_sceptre[i])) "not reported" else "DIFFERS"))
  bad <- which(out$matches_sceptre == FALSE)
  if (length(bad))
    cat("  CHECK THIS - ", length(bad), " filter(s) differ from SCEPTRE's own count.\n", sep = "")
  else
    cat("  every filter matches SCEPTRE's own count.\n")
}
out$screen        <- screen
out$cells_before  <- n_all
out$cells_after   <- n_all - n_removed
out$sceptre_kept  <- n_kept
out$selfcheck_ok  <- agree
out$source        <- vapply(out$filter, function(f)
  if (f %in% c("N response UMIs")) src[["response_n_umis_range"]]
  else if (f %in% c("N nonzero responses")) src[["response_n_nonzero_range"]]
  else if (f == "Percent mito") src[["p_mito_threshold"]]
  else "recomputed", character(1))

f <- file.path(TAB, sprintf("qc_breakdown_%s.csv", screen))
write.csv(out, f, row.names = FALSE)
cat("\nwrote results/tables/qc_breakdown_", screen, ".csv\n", sep = "")
