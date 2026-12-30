#!/usr/bin/env Rscript
# 08_verify.R -- verify a finished SCEPTRE discovery run (read-only).
#
#   Rscript scripts/08_verify.R RQC
#   Rscript scripts/08_verify.R GWAS
#
# Reads only the stage-4 checkpoint written by 07_discovery.R, so it does not
# depend on which CSVs that script happened to write. Touches nothing, writes
# only into results/. Safe to run while the other screen is still computing.

suppressPackageStartupMessages({ library(sceptre) })

args   <- commandArgs(trailingOnly = TRUE)
screen <- if (length(args) >= 1) args[1] else "RQC"
stopifnot(screen %in% c("GWAS", "RQC"))

find_root <- function() {
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "scripts", "07_discovery.R"))) {
    p <- dirname(d); if (identical(p, d)) stop("cannot locate project root")
    d <- p
  }
  d
}
ROOT <- find_root()
PROC <- file.path(ROOT, "data", "processed")
RES  <- file.path(ROOT, "results"); dir.create(RES, showWarnings = FALSE)
OUT  <- file.path(RES, sprintf("VERIFY_%s.txt", screen))
con  <- file(OUT, open = "wt")
say  <- function(...) { m <- paste0(...); cat(m, "\n"); writeLines(m, con) }

say("=== verification: ", screen, " === ", format(Sys.time()))

ck <- file.path(PROC, sprintf("sceptre_%s_s07_discovery.rds", screen))
if (!file.exists(ck)) {
  say("stage-4 checkpoint not found: ", ck)
  say("files present in data/processed:")
  for (f in list.files(PROC, pattern = "\\.rds$")) say("   ", f)
  say("-> the discovery stage has not finished for this screen yet.")
  close(con); quit(status = 0)
}
say("checkpoint: ", basename(ck), "  (",
    format(round(file.size(ck) / 1e6, 1)), " MB, modified ",
    format(file.mtime(ck)), ")")
obj <- readRDS(ck)
say(""); say("--- object ---")
say(paste(capture.output(print(obj)), collapse = "\n"))

grab <- function(what) tryCatch(get_result(obj, what), error = function(e) NULL)

# ---------------------------------------------------------------- calibration
say(""); say("--- 1. calibration (negative controls; p should be uniform) ---")
cal <- grab("run_calibration_check")
if (is.null(cal)) {   # stage 4 re-ran set_analysis_parameters(), which clears
  cf <- file.path(PROC, sprintf("sceptre_%s_calib.rds", screen))   # earlier results
  if (file.exists(cf)) {
    say("  (not in the stage-4 object; reading the stage-2 checkpoint instead)")
    cal <- tryCatch(get_result(readRDS(cf), "run_calibration_check"),
                    error = function(e) NULL)
  }
}
if (is.null(cal)) say("  no calibration result found in any checkpoint.") else {
  n <- nrow(cal); p <- cal$p_value; p <- p[!is.na(p)]
  say(sprintf("  pairs tested      : %d", n))
  say(sprintf("  median p          : %.4f   (expect ~0.5)", median(p)))
  say(sprintf("  fraction p < 0.05 : %.4f   (expect ~0.05)", mean(p < 0.05)))
  if ("significant" %in% names(cal))
    say(sprintf("  called significant: %d of %d  (every one is a false positive)",
                sum(cal$significant, na.rm = TRUE), n))
  if ("log_2_fold_change" %in% names(cal))
    say(sprintf("  median |log2FC|   : %.3f   (expect ~0)",
                median(abs(cal$log_2_fold_change), na.rm = TRUE)))
  ks <- suppressWarnings(stats::ks.test(p, "punif"))
  say(sprintf("  KS vs uniform     : D = %.4f, p = %.3g", ks$statistic, ks$p.value))
  say("  VERDICT: ", if (median(p) > 0.4 && median(p) < 0.6 &&
                         mean(p < 0.05) < 0.08) "calibration looks sound"
                     else "CHECK THIS - calibration is off")
  write.csv(cal, file.path(RES, sprintf("calibration_%s.csv", screen)), row.names = FALSE)
  say("  wrote results/calibration_", screen, ".csv")
  say("  (the QQ plot is drawn by 11_result_figures.py, with a confidence band)")
}

# -------------------------------------------------------------- positive ctrl
say(""); say("--- 2. positive controls (each target vs its OWN gene) ---")
pw <- grab("run_power_check")
if (is.null(pw)) {
  for (nm in c(sprintf("sceptre_%s_s07_power.rds", screen),
               sprintf("sceptre_%s_power.rds", screen))) {
    pf <- file.path(PROC, nm)
    if (is.null(pw) && file.exists(pf)) {
      say("  (not in the stage-4 object; reading ", nm, " instead)")
      pw <- tryCatch(get_result(readRDS(pf), "run_power_check"),
                     error = function(e) NULL)
    }
  }
}
if (is.null(pw)) say("  no power-check result found in any checkpoint.") else {
  unit <- if ("grna_id" %in% names(pw)) "grna" else "target"
  say(sprintf("  rows: %d   unit of a row: %s", nrow(pw), unit))
  if ("pass_qc" %in% names(pw))
    say(sprintf("  passed pairwise QC: %d of %d", sum(pw$pass_qc, na.rm = TRUE), nrow(pw)))
  ok <- if ("pass_qc" %in% names(pw)) pw[which(pw$pass_qc), ] else pw
  if (nrow(ok)) {
    kd <- ok$log_2_fold_change < -1 & ok$p_value < 0.05
    say(sprintf("  with clear knockdown (log2FC < -1, p < 0.05): %d of %d",
                sum(kd, na.rm = TRUE), nrow(ok)))
    say(sprintf("  median log2FC: %.2f  (= %.0f%% of transcript left)",
                median(ok$log_2_fold_change, na.rm = TRUE),
                100 * 2^median(ok$log_2_fold_change, na.rm = TRUE)))
  }
  write.csv(pw, file.path(RES, sprintf("power_check_%s.csv", screen)), row.names = FALSE)
  say("  wrote results/power_check_", screen, ".csv  (for 11_result_figures.py)")
}

# ------------------------------------------------------------------ discovery
say(""); say("--- 3. discovery ---")
dis <- grab("run_discovery_analysis")
if (is.null(dis)) { say("  no discovery result stored."); close(con); quit(status = 0) }
say(sprintf("  pairs tested : %d", nrow(dis)))
if ("pass_qc" %in% names(dis)) {
  say(sprintf("  passed pairwise QC : %d (%.1f%%)  <- answers the open question",
              sum(dis$pass_qc, na.rm = TRUE), 100 * mean(dis$pass_qc, na.rm = TRUE)))
} else say("  no pass_qc column: pairwise QC was NOT re-applied to the discovery set.")
sig <- if ("significant" %in% names(dis)) which(dis$significant) else
       which(p.adjust(dis$p_value, "BH") < 0.1)
say(sprintf("  significant at BH 0.1 : %d pairs (%.3f%% of those tested)",
            length(sig), 100 * length(sig) / nrow(dis)))
if (length(sig)) {
  tcol <- if ("grna_target" %in% names(dis)) "grna_target" else "grna_id"
  tab <- sort(table(dis[[tcol]][sig]), decreasing = TRUE)
  say(sprintf("  targets with >=1 hit  : %d", length(tab)))
  say("  hits per target:")
  for (i in seq_along(tab))
    say(sprintf("     %-14s %5d", names(tab)[i], as.integer(tab[i])))
  up <- sum(dis$log_2_fold_change[sig] > 0, na.rm = TRUE)
  say(sprintf("  direction: %d up, %d down", up, length(sig) - up))
  ord <- sig[order(dis$p_value[sig])]
  say(""); say("  strongest 25 hits:")
  say(sprintf("     %-14s %-18s %9s %11s", "target", "response", "log2FC", "p"))
  for (i in head(ord, 25))
    say(sprintf("     %-14s %-18s %9.3f %11.2e", dis[[tcol]][i],
                as.character(dis$response_id[i]), dis$log_2_fold_change[i], dis$p_value[i]))
  write.csv(dis[ord, ], file.path(RES, sprintf("discovery_hits_%s.csv", screen)),
            row.names = FALSE)
  # attach readable gene symbols from the CellRanger feature table
  ft <- Sys.glob(file.path(ROOT, "data", "GSE273677", paste0(screen, "-rep1"),
                           "features.tsv.gz"))
  if (length(ft)) {
    fe <- read.delim(gzfile(ft[1]), header = FALSE, stringsAsFactors = FALSE)
    map <- setNames(fe$V2, fe$V1)
    dis$response_symbol <- unname(map[as.character(dis$response_id)])
    write.csv(dis[ord, ], file.path(RES, sprintf("discovery_hits_%s.csv", screen)),
              row.names = FALSE)
    say("  (gene symbols added)")
  }
  say(""); say("  wrote results/discovery_hits_", screen, ".csv")
}
write.csv(dis, file.path(RES, sprintf("discovery_all_%s.csv", screen)), row.names = FALSE)
say("  wrote results/discovery_all_", screen, ".csv")
say(""); say("=== done ===")
close(con)
cat("\nSummary written to results/VERIFY_", screen, ".txt\n", sep = "")
