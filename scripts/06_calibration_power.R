#!/usr/bin/env Rscript
# Step 3 - calibration check, then per-guide on-target knockdown.
#
#     conda activate crispr
#     Rscript scripts/06_calibration_power.R
#
# ---------------------------------------------------------------------------
# TWO CHECKS, IN THIS ORDER, BEFORE ANY DISCOVERY RESULT IS BELIEVED
#
# 1. CALIBRATION (run_calibration_check)
#    Non-targeting gRNAs are randomly reassembled into fake "targets" and
#    tested against real genes. Nothing was cut, so every hit is a false
#    positive. A well-calibrated test returns p-values uniform on (0,1) and
#    almost no rejections. If this fails, nothing downstream can be trusted,
#    however biological the discovery list looks.
#
#    calibration_group_size = 1 because we test one gRNA at a time
#    (grna_integration_strategy = "singleton"). The negative control unit has
#    to be the same size as the real test unit or the comparison is unfair.
#
# 2. POWER (run_power_check)
#    Each target is tested against its OWN gene. Knocking down ABCC8 should
#    lower ABCC8. Under singleton integration this runs per gRNA, so it is
#    exactly the per-guide knockdown measurement this project is about: it
#    tells us which individual guides work and which do nothing.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(sceptre) })

find_root <- function() {
  p <- normalizePath(getwd())
  for (i in 1:4) {
    if (dir.exists(file.path(p, "data")) && dir.exists(file.path(p, "scripts"))) return(p)
    p <- dirname(p)
  }
  stop("cannot locate the repo root above ", getwd())
}
root <- find_root()
OUT  <- file.path(root, "results")
PROC <- file.path(root, "data", "processed")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Raise N_CAL for a smoother QQ plot; it is the main cost here. 500 is enough
# to see gross miscalibration, 2000+ to characterise the tail.
N_CAL  <- as.integer(Sys.getenv("N_CAL", "500"))
# parallel is left FALSE: sceptre's own documentation calls it unreliable off
# macOS. On a quiet machine you can try TRUE and compare the timings printed.
PARLL  <- FALSE

SCREENS <- c("GWAS", "RQC")
cat("sceptre", as.character(packageVersion("sceptre")),
    "| n_calibration_pairs =", N_CAL, "\n")

for (screen in SCREENS) {
  rds <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
  if (!file.exists(rds)) { cat("missing ", rds, " - run 03 first\n", sep = ""); next }
  cat("\n================  ", screen, "  ================\n", sep = "")
  obj <- readRDS(rds)

  # ---- 1. calibration ----------------------------------------------------
  cat("calibration check (", N_CAL, " negative control pairs)...\n", sep = "")
  t0 <- Sys.time()
  obj <- run_calibration_check(obj,
                               n_calibration_pairs    = N_CAL,
                               calibration_group_size = 1,
                               print_progress         = TRUE,
                               parallel               = PARLL)
  cat("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      " min\n", sep = "")

  cal <- get_result(obj, analysis = "run_calibration_check")
  write.csv(cal, file.path(OUT, sprintf("calibration_%s.csv", screen)), row.names = FALSE)

  n_tested <- sum(cal$pass_qc, na.rm = TRUE)
  n_sig    <- if ("significant" %in% names(cal)) sum(cal$significant, na.rm = TRUE) else NA_integer_
  cat("  pairs tested: ", n_tested, " | called significant: ", n_sig,
      " (", round(100 * n_sig / max(n_tested, 1), 2), "%)\n", sep = "")
  # Under a correct null the p-values are uniform, so the median sits near 0.5
  # and ~5% fall below 0.05. Far from these means the test is miscalibrated.
  pv <- cal$p_value[!is.na(cal$p_value)]
  if (length(pv)) {
    cat("  p-value median: ", round(median(pv), 3), " (expect ~0.500)",
        " | fraction < 0.05: ", round(mean(pv < 0.05), 3), " (expect ~0.050)\n", sep = "")
    verdict <- if (n_sig == 0 && abs(median(pv) - 0.5) < 0.12) "PASS"
               else if (n_sig <= 0.01 * n_tested) "BORDERLINE"
               else "FAIL - do not trust discovery results"
    cat("  calibration: ", verdict, "\n", sep = "")
  }

  p <- try(plot_run_calibration_check(obj), silent = TRUE)
  if (!inherits(p, "try-error"))
    ggplot2::ggsave(file.path(OUT, sprintf("calibration_%s.png", screen)),
                    p, width = 9, height = 7, dpi = 150, bg = "white")

  # ---- 2. power / per-guide knockdown -------------------------------------
  cat("\npower check (on-target knockdown, one row per gRNA)...\n")
  t0 <- Sys.time()
  obj <- run_power_check(obj, print_progress = TRUE, parallel = PARLL)
  cat("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      " min\n", sep = "")

  pw <- get_result(obj, analysis = "run_power_check")
  write.csv(pw, file.path(OUT, sprintf("power_check_%s.csv", screen)), row.names = FALSE)

  cat("  rows returned: ", nrow(pw), "\n", sep = "")
  cat("  columns: ", paste(names(pw), collapse = ", "), "\n", sep = "")
  cat("  first rows:\n"); print(utils::head(pw, 3))

  # Under singleton integration sceptre returns BOTH columns: grna_id holds the
  # individual gRNA and grna_target its gene. (get_result's documented column
  # list does not mention grna_id - it appears only under singleton.) So the
  # presence of grna_id is what tells us the rows are per gRNA.
  unit <- if ("grna_id" %in% names(pw)) "grna" else "target"
  cat("  unit of a row: ", unit, "\n", sep = "")

  if (unit == "grna") {
    pw$guide  <- pw$grna_id
    pw$target <- pw$grna_target

    # knockdown: a working guide LOWERS its own gene, so log2FC should be < 0
    tested <- if ("pass_qc" %in% names(pw)) !is.na(pw$pass_qc) & pw$pass_qc else TRUE
    pw$works <- tested &
                !is.na(pw$log_2_fold_change) & pw$log_2_fold_change < -1 &
                !is.na(pw$p_value) & pw$p_value < 0.05
    cat("  gRNAs passing pairwise QC: ", sum(tested), " of ", nrow(pw), "\n", sep = "")
    pw <- pw[tested, ]

    by_t <- aggregate(works ~ target, data = pw, FUN = function(x) c(n = length(x), k = sum(x)))
    tab  <- data.frame(target = by_t$target,
                       n_guides_tested = by_t$works[, "n"],
                       n_guides_working = by_t$works[, "k"])
    tab$status <- ifelse(tab$n_guides_working == 0, "no working guide",
                  ifelse(tab$n_guides_working == tab$n_guides_tested, "all guides work",
                         "MIXED - some guides inert"))
    tab <- tab[order(tab$status, -tab$n_guides_working, tab$target), ]
    write.csv(tab, file.path(OUT, sprintf("guide_efficacy_%s.csv", screen)), row.names = FALSE)

    cat("\n  per-target guide efficacy (log2FC < -1 and p < 0.05 counts as working):\n")
    print(table(tab$status))
    mixed <- tab[tab$status == "MIXED - some guides inert", ]
    if (nrow(mixed)) {
      cat("\n  targets whose guides disagree - these are the reason not to pool:\n")
      print(utils::head(mixed[, c("target", "n_guides_tested", "n_guides_working")], 15),
            row.names = FALSE)
    }
    cat("  written: results/guide_efficacy_", screen, ".csv\n", sep = "")
  } else {
    cat("  rows are per target, not per gRNA - the singleton strategy did not\n")
    cat("  expand as expected; inspect results/power_check_", screen, ".csv\n", sep = "")
  }

  p <- try(plot_run_power_check(obj), silent = TRUE)
  if (!inherits(p, "try-error"))
    ggplot2::ggsave(file.path(OUT, sprintf("power_check_%s.png", screen)),
                    p, width = 9, height = 7, dpi = 150, bg = "white")

  saveRDS(obj, file.path(PROC, sprintf("sceptre_%s_power.rds", screen)))
  cat("\nsaved: data/processed/sceptre_", screen, "_power.rds\n", sep = "")
}

cat("\nDone. Check the calibration verdict before reading any result.\n")
