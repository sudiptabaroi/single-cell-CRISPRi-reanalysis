#!/usr/bin/env Rscript
# Step 4 - the overnight run: drop inert guides, pool the survivors, test.
#
#     Rscript scripts/07_discovery.R GWAS
#     Rscript scripts/07_discovery.R RQC
#
# Normally launched by ./run_overnight.sh, which handles logging and keeps the
# machine awake. Run it directly only for a short test.
#
# ---------------------------------------------------------------------------
# WHAT THIS DOES, AND WHY IN THIS ORDER
#
# Everything so far tested each gRNA on its own (singleton), which was the
# right way to find out which gRNAs work. For discovery that is the wrong
# unit: testing 204 gRNAs separately costs power and multiplies the testing
# burden, when three gRNAs against one gene are three measurements of the same
# perturbation.
#
# So this script pools - but only the gRNAs that were shown to work:
#
#   1. read the per-gRNA knockdown from step 3
#   2. keep gRNAs with real on-target knockdown, drop the inert ones
#   3. re-import with that filtered gRNA table (the table is fixed at import,
#      so this cannot be done on the saved object)
#   4. integrate by "union" - a cell counts as perturbed for a target if it
#      carries ANY of that target's surviving gRNAs
#   5. calibration check at full size, then the on-target check again
#   6. discovery: every target against every gene
#
# Pooling inert gRNAs with working ones is what dilutes a real effect toward
# zero. Pooling only the working ones is what recovers it. That contrast is
# the point of the project, and both halves are now measured rather than
# assumed.
#
# RESUMABLE: each heavy stage is checkpointed. Re-running skips finished
# stages, so an interrupted night costs only the stage that was in flight.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(sceptre); library(Matrix) })

args   <- commandArgs(trailingOnly = TRUE)
screen <- if (length(args)) args[1] else stop("usage: 07_discovery.R <GWAS|RQC>")
if (!screen %in% c("GWAS", "RQC")) stop("screen must be GWAS or RQC, got: ", screen)

# --- tunables ---------------------------------------------------------------
# A gRNA counts as working if it lowers its own gene by at least this much,
# significantly. -1 on log2 is a 50% knockdown.
LFC_CUT   <- as.numeric(Sys.getenv("LFC_CUT",  "-1"))
P_CUT     <- as.numeric(Sys.getenv("P_CUT",    "0.05"))
# Full-size calibration. 5000 gives a QQ plot worth publishing; 500 does not.
N_CAL     <- as.integer(Sys.getenv("N_CAL",    "5000"))
# Benchmark this many discovery pairs to estimate the full runtime first.
N_BENCH_RESP <- as.integer(Sys.getenv("N_BENCH_RESP", "300"))
PARLL     <- as.logical(Sys.getenv("PARALLEL", "FALSE"))
# Minimum fraction of cells in which a gene must be detected to be tested.
MIN_FRAC  <- as.numeric(Sys.getenv("MIN_FRAC", "0.01"))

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
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CONFIG <- list(
  GWAS = list(libs = paste0("GWAS-rep", 1:7), moi = "high", control = "complement"),
  RQC  = list(libs = paste0("RQC-rep",  1:2), moi = "low",  control = "nt_cells")
)[[screen]]

STATUS <- file.path(OUT, sprintf("STATUS_%s.txt", screen))
say <- function(...) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
  cat(line, "\n", sep = ""); flush(stdout())
  cat(line, "\n", sep = "", file = STATUS, append = TRUE)
}
# NOTE: "s07_" prefix matters. 06_calibration_power.R writes
# sceptre_<screen>_power.rds; without the prefix stage 3 below finds THAT file,
# loads the unfiltered 61-target object and silently discards stages 1-2.
ckpt <- function(stage) file.path(PROC, sprintf("sceptre_%s_%s.rds", screen,
                        if (stage %in% c("prepared", "calib")) stage else paste0("s07_", stage)))

cat("", file = STATUS)   # fresh status file
say("=== ", screen, " | moi=", CONFIG$moi, " | N_CAL=", N_CAL,
    " | cutoffs lfc<", LFC_CUT, " p<", P_CUT)
say("sceptre ", as.character(packageVersion("sceptre")), " | R ", getRversion())

# ===========================================================================
# GATE: the calibration from step 3 must have passed
# ===========================================================================
cal_path <- file.path(OUT, sprintf("calibration_%s.csv", screen))
if (!file.exists(cal_path)) stop("missing ", cal_path, " - run 06 first")
cal0 <- read.csv(cal_path)
pv0  <- cal0$p_value[!is.na(cal0$p_value)]
fp0  <- sum(cal0$significant, na.rm = TRUE)
say("step-3 calibration: ", length(pv0), " pairs | median p ", round(median(pv0), 3),
    " | frac p<0.05 ", round(mean(pv0 < 0.05), 3), " | false positives ", fp0)
if (fp0 > 0.01 * length(pv0)) {
  say("STOP: step-3 calibration shows excess false positives. Discovery would")
  say("      produce an untrustworthy hit list. Fix calibration first.")
  quit(status = 1)
}
say("calibration gate: passed")

# ===========================================================================
# STAGE 1: filtered gRNA table + re-import + QC
# ===========================================================================
if (file.exists(ckpt("prepared"))) {
  say("stage 1 already done, loading checkpoint")
  obj <- readRDS(ckpt("prepared"))
} else {
  pw_path <- file.path(OUT, sprintf("power_check_%s.csv", screen))
  if (!file.exists(pw_path)) stop("missing ", pw_path, " - run 06 first")
  pw <- read.csv(pw_path, stringsAsFactors = FALSE)

  grna_tbl <- read.csv(file.path(OUT, sprintf("guide_targets_%s.csv", screen)),
                       stringsAsFactors = FALSE)
  # Under singleton integration sceptre returns grna_id (the individual gRNA)
  # alongside grna_target (its gene). grna_id is what we filter on.
  if (!"grna_id" %in% names(pw))
    stop("power-check table has no grna_id column; rerun 06 with singleton integration")

  tested <- if ("pass_qc" %in% names(pw)) !is.na(pw$pass_qc) & pw$pass_qc else rep(TRUE, nrow(pw))
  pw$works <- tested &
              !is.na(pw$log_2_fold_change) & pw$log_2_fold_change < LFC_CUT &
              !is.na(pw$p_value) & pw$p_value < P_CUT
  working <- pw$grna_id[pw$works]
  say("gRNAs tested (passed pairwise QC): ", sum(tested), " of ", nrow(pw))
  say("gRNAs with on-target knockdown: ", length(working), " of ", sum(tested), " tested")

  nt   <- grna_tbl$grna_target == "non-targeting"
  keep <- nt | grna_tbl$grna_id %in% working
  filt <- grna_tbl[keep, ]
  dropped_targets <- setdiff(setdiff(unique(grna_tbl$grna_target), "non-targeting"),
                             unique(filt$grna_target))
  say("targets retained: ", length(unique(filt$grna_target)) - 1,
      " | dropped for having no working gRNA: ", length(dropped_targets))
  if (length(dropped_targets))
    say("  dropped: ", paste(dropped_targets, collapse = ", "))
  write.csv(filt, file.path(OUT, sprintf("guide_targets_%s_filtered.csv", screen)),
            row.names = FALSE, quote = FALSE)

  say("re-importing ", length(CONFIG$libs), " libraries with the filtered table")
  t0 <- Sys.time()
  obj <- import_data_from_cellranger(
    directories            = file.path(DATA, CONFIG$libs),
    grna_target_data_frame = filt,
    moi                    = CONFIG$moi)
  say("  import took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

  feat <- read.delim(gzfile(file.path(DATA, CONFIG$libs[1], "features.tsv.gz")),
                     header = FALSE, stringsAsFactors = FALSE,
                     col.names = c("id", "name", "type"))
  genes  <- feat[feat$type == "Gene Expression", ]
  sym2id <- setNames(genes$id, genes$name)
  rid    <- rownames(get_response_matrix(obj))
  tg     <- setdiff(unique(filt$grna_target), "non-targeting")
  pc     <- data.frame(grna_target = tg, response_id = unname(sym2id[tg]),
                       stringsAsFactors = FALSE)
  pc     <- pc[!is.na(pc$response_id) & pc$response_id %in% rid, ]
  say("positive control pairs: ", nrow(pc))

  # "union": a cell is perturbed for a target if it carries ANY surviving gRNA
  obj <- set_analysis_parameters(
    sceptre_object            = obj,
    positive_control_pairs    = pc,
    side                      = "both",
    grna_integration_strategy = "union",
    control_group             = CONFIG$control)

  say("assigning gRNAs")
  t0  <- Sys.time()
  obj <- assign_grnas(obj, parallel = PARLL)
  say("  assignment took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

  obj <- run_qc(obj)
  print(obj)
  saveRDS(obj, ckpt("prepared"))
  say("stage 1 done, checkpointed")
}

# ===========================================================================
# STAGE 2: full-size calibration check
# ===========================================================================
if (file.exists(ckpt("calib"))) {
  say("stage 2 already done, loading checkpoint")
  obj <- readRDS(ckpt("calib"))
} else {
  say("stage 2: calibration check, ", N_CAL, " negative control pairs")
  t0  <- Sys.time()
  obj <- run_calibration_check(obj, n_calibration_pairs = N_CAL,
                               calibration_group_size = 1,
                               print_progress = TRUE, parallel = PARLL)
  say("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  cal <- get_result(obj, analysis = "run_calibration_check")
  write.csv(cal, file.path(OUT, sprintf("calibration_full_%s.csv", screen)), row.names = FALSE)
  pv <- cal$p_value[!is.na(cal$p_value)]
  say("  median p ", round(median(pv), 3), " | frac p<0.05 ", round(mean(pv < 0.05), 3),
      " | false positives ", sum(cal$significant, na.rm = TRUE), " of ", nrow(cal))
  p <- try(plot_run_calibration_check(obj), silent = TRUE)
  if (!inherits(p, "try-error"))
    ggplot2::ggsave(file.path(OUT, sprintf("calibration_full_%s.png", screen)),
                    p, width = 9, height = 7, dpi = 150, bg = "white")
  saveRDS(obj, ckpt("calib"))
  say("stage 2 done, checkpointed")
}

# ===========================================================================
# STAGE 3: on-target check on the pooled gRNAs
# ===========================================================================
if (file.exists(ckpt("power"))) {
  say("stage 3 already done, loading checkpoint")
  obj <- readRDS(ckpt("power"))
} else {
  say("stage 3: power check on pooled surviving gRNAs")
  t0  <- Sys.time()
  obj <- run_power_check(obj, parallel = PARLL)
  say("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  pw2 <- get_result(obj, analysis = "run_power_check")
  write.csv(pw2, file.path(OUT, sprintf("power_pooled_%s.csv", screen)), row.names = FALSE)
  ok <- sum(!is.na(pw2$log_2_fold_change) & pw2$log_2_fold_change < LFC_CUT &
            pw2$p_value < P_CUT, na.rm = TRUE)
  say("  targets with pooled knockdown: ", ok, " of ", nrow(pw2))
  saveRDS(obj, ckpt("power"))
  say("stage 3 done, checkpointed")
}

# ===========================================================================
# STAGE 4: discovery - every target against every gene
# ===========================================================================
if (file.exists(ckpt("discovery"))) {
  say("stage 4 already done; nothing left to do")
} else {
  # Rebuild the positive controls from the FILTERED guide table written by
  # stage 1. results/positive_control_pairs_<screen>.csv is 06's, and still
  # lists all 61 targets - using it here would reintroduce the dropped ones.
  filt <- read.csv(file.path(OUT, sprintf("guide_targets_%s_filtered.csv", screen)),
                   stringsAsFactors = FALSE)
  feat <- read.delim(gzfile(file.path(DATA, CONFIG$libs[1], "features.tsv.gz")),
                     header = FALSE, stringsAsFactors = FALSE,
                     col.names = c("id", "name", "type"))
  gmap <- feat[feat$type == "Gene Expression", ]
  s2i  <- setNames(gmap$id, gmap$name)
  tg   <- setdiff(unique(filt$grna_target), "non-targeting")
  rid  <- rownames(get_response_matrix(obj))
  pc   <- data.frame(grna_target = tg, response_id = unname(s2i[tg]),
                     stringsAsFactors = FALSE)
  pc   <- pc[!is.na(pc$response_id) & pc$response_id %in% rid, ]
  say("stage 4: ", nrow(pc), " targets carried forward")
  if (nrow(pc) > 50 && screen == "GWAS")
    say("  WARNING: expected ~42 targets after filtering; check the guide table")

  say("stage 4: building trans pairs")
  disc <- construct_trans_pairs(obj, positive_control_pairs = pc,
                                pairs_to_exclude = "pc_pairs")
  say("  all trans pairs: ", format(nrow(disc), big.mark = ","))

  # Drop genes too sparsely detected to pass sceptre's own pairwise QC. A
  # target group holds a few hundred cells, so a gene detected in under ~1% of
  # cells cannot reach 7 non-zero treatment cells for ANY target - the pair
  # would be computed (23 ms each) only to be discarded. Removing them changes
  # no result and roughly halves the work.
  rmat   <- get_response_matrix(obj)
  n_cell <- ncol(rmat)
  # Count non-zero cells per gene WITHOUT materialising `rmat > 0`, which for
  # GWAS would allocate a logical copy of 283 million entries (~2.3 GB) on top
  # of everything already loaded. A dgCMatrix stores the row index of every
  # non-zero in its @i slot, so tabulate() gives the same counts in one pass
  # with no allocation.
  det <- if (inherits(rmat, "dgCMatrix")) {
           tabulate(rmat@i + 1L, nbins = nrow(rmat))
         } else {
           Matrix::rowSums(rmat > 0)          # fallback for another layout
         }
  names(det) <- rownames(rmat)
  keep <- names(det)[det >= MIN_FRAC * n_cell]
  say("  genes detected in >=", 100 * MIN_FRAC, "% of ", format(n_cell, big.mark = ","),
      " cells: ", format(length(keep), big.mark = ","), " of ",
      format(nrow(rmat), big.mark = ","))
  rm(rmat); invisible(gc())

  if (length(keep) < 1000) {
    say("STOP: only ", length(keep), " genes pass the detection filter.")
    say("      MIN_FRAC=", MIN_FRAC, " is too strict for this data. Lower it.")
    quit(status = 1)
  }
  disc <- disc[disc$response_id %in% keep, ]
  say("  discovery pairs after gene filter: ", format(nrow(disc), big.mark = ","))
  if (nrow(disc) == 0) { say("STOP: no discovery pairs left"); quit(status = 1) }

  # Benchmark whole RESPONSE GROUPS, not random pairs. sceptre works gene by
  # gene ("Analyzing pairs containing response ENSG..."), fitting a model once
  # per gene and then testing that gene's pairs. A random sample of pairs hits
  # almost as many distinct genes as it has pairs, so it pays the per-gene cost
  # for every single pair and badly overestimates the real runtime, where each
  # gene carries one pair per target.
  set.seed(1)
  all_resp   <- unique(disc$response_id)
  bench_resp <- sample(all_resp, min(N_BENCH_RESP, length(all_resp)))
  bench      <- disc[disc$response_id %in% bench_resp, ]
  say("  benchmarking ", length(bench_resp), " genes (", nrow(bench),
      " pairs) of ", format(length(all_resp), big.mark = ","), " genes")
  t0 <- Sys.time()
  tmp <- set_analysis_parameters(obj, discovery_pairs = bench,
                                 positive_control_pairs = pc, side = "both",
                                 grna_integration_strategy = "union",
                                 control_group = CONFIG$control)
  tmp <- run_discovery_analysis(tmp, print_progress = FALSE, parallel = PARLL)
  el   <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  # Cost is dominated by the PER-PAIR work, not the per-gene model fit: with
  # ~40-60 pairs per gene the fit amortises away. Extrapolate on pairs.
  rate <- el / nrow(bench)
  est  <- rate * nrow(disc) / 3600
  say("  benchmark: ", round(el, 1), " s for ", nrow(bench), " pairs over ",
      length(bench_resp), " genes (", round(1000 * rate, 1), " ms/pair)")
  say("  ESTIMATED full discovery: ", round(est, 1), " hours")
  rm(tmp); invisible(gc())

  say("starting full discovery analysis")
  t0  <- Sys.time()
  obj <- set_analysis_parameters(obj, discovery_pairs = disc,
                                 positive_control_pairs = pc, side = "both",
                                 grna_integration_strategy = "union",
                                 control_group = CONFIG$control)
  obj <- run_discovery_analysis(obj, print_progress = TRUE, parallel = PARLL)
  say("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), " hours")

  res <- get_result(obj, analysis = "run_discovery_analysis")
  write.csv(res, file.path(OUT, sprintf("discovery_%s.csv", screen)), row.names = FALSE)
  nsig <- sum(res$significant, na.rm = TRUE)
  say("  significant pairs (BH 0.1): ", format(nsig, big.mark = ","),
      " across ", length(unique(res$grna_target[which(res$significant)])), " targets")

  p <- try(plot_run_discovery_analysis(obj), silent = TRUE)
  if (!inherits(p, "try-error"))
    ggplot2::ggsave(file.path(OUT, sprintf("discovery_%s.png", screen)),
                    p, width = 9, height = 7, dpi = 150, bg = "white")

  dir.create(file.path(OUT, "sceptre_outputs", screen), showWarnings = FALSE, recursive = TRUE)
  try(write_outputs_to_directory(obj, file.path(OUT, "sceptre_outputs", screen)), silent = TRUE)
  saveRDS(obj, ckpt("discovery"))
  say("stage 4 done, checkpointed")
}

say("=== ", screen, " COMPLETE")
