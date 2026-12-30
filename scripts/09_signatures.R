#!/usr/bin/env Rscript
# 09_signatures.R -- do any two perturbations produce the same transcriptome?
#
#   Rscript scripts/09_signatures.R RQC
#   Rscript scripts/09_signatures.R GWAS
#
# Reads results/discovery_all_<screen>.csv (written by 08_verify.R) and nothing
# else. Writes only into results/. Light: seconds, safe beside a running job.
#
# Why correlate whole signatures rather than overlap hit lists: ZZEF1 has few
# significant pairs, so a thresholded overlap is underpowered and depends on
# where the threshold falls. Correlating the full log2FC vector uses every
# gene, including consistent sub-threshold shifts. The question "is this
# correlation unusual?" is then answered by its rank among all target pairs,
# which needs no distributional assumption.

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
RES  <- file.path(ROOT, "results")
OUT  <- file.path(RES, sprintf("SIGNATURES_%s.txt", screen))
con  <- file(OUT, open = "wt")
say  <- function(...) { m <- paste0(...); cat(m, "\n"); writeLines(m, con) }

f <- file.path(RES, sprintf("discovery_all_%s.csv", screen))
if (!file.exists(f)) { say("missing ", f, " -- run 08_verify.R ", screen, " first")
                       close(con); quit(status = 0) }
say("=== signature comparison: ", screen, " === ", format(Sys.time()))
dis <- read.csv(f, stringsAsFactors = FALSE)
say(sprintf("rows read: %d", nrow(dis)))

tcol <- if ("grna_target" %in% names(dis)) "grna_target" else "grna_id"
if ("pass_qc" %in% names(dis)) {
  dis <- dis[which(dis$pass_qc), ]
  say(sprintf("kept %d pairs that passed pairwise QC", nrow(dis)))
}

# ---- target x gene matrix of log2 fold changes -----------------------------
tg <- sort(unique(dis[[tcol]])); gn <- sort(unique(dis$response_id))
say(sprintf("targets: %d   genes: %d", length(tg), length(gn)))
M <- matrix(NA_real_, length(tg), length(gn), dimnames = list(tg, gn))
M[cbind(match(dis[[tcol]], tg), match(dis$response_id, gn))] <- dis$log_2_fold_change
cover <- rowMeans(!is.na(M))
say(sprintf("genes measured per target: min %.0f%%, median %.0f%%, max %.0f%%",
            100*min(cover), 100*median(cover), 100*max(cover)))

# ---- all pairwise signature correlations -----------------------------------
say(""); say("--- pairwise Spearman correlation of log2FC signatures ---")
C <- suppressWarnings(cor(t(M), method = "spearman", use = "pairwise.complete.obs"))
n_shared <- function(a, b) sum(!is.na(M[a, ]) & !is.na(M[b, ]))
pairs <- t(combn(tg, 2))
res <- data.frame(a = pairs[,1], b = pairs[,2],
                  rho = mapply(function(x, y) C[x, y], pairs[,1], pairs[,2]),
                  n_genes = mapply(n_shared, pairs[,1], pairs[,2]),
                  stringsAsFactors = FALSE)
res <- res[order(-res$rho), ]
res$rank <- seq_len(nrow(res))
say(sprintf("pairs compared: %d", nrow(res)))
say(sprintf("rho: min %.3f, median %.3f, max %.3f",
            min(res$rho, na.rm=TRUE), median(res$rho, na.rm=TRUE), max(res$rho, na.rm=TRUE)))
say(""); say("  most similar 15 pairs:")
say(sprintf("    %-14s %-14s %7s %8s", "target A", "target B", "rho", "n genes"))
for (i in head(seq_len(nrow(res)), 15))
  say(sprintf("    %-14s %-14s %7.3f %8d", res$a[i], res$b[i], res$rho[i], res$n_genes[i]))
say(""); say("  most ANTI-correlated 5 pairs:")
for (i in tail(seq_len(nrow(res)), 5))
  say(sprintf("    %-14s %-14s %7.3f %8d", res$a[i], res$b[i], res$rho[i], res$n_genes[i]))

# ---- the paper's central claim, tested inside our own data -----------------
say(""); say("--- the ZZEF1 / EDF1 question ---")
hit <- which((res$a == "ZZEF1" & res$b == "EDF1") | (res$a == "EDF1" & res$b == "ZZEF1"))
if (!length(hit)) {
  say("  one of ZZEF1 / EDF1 is not among this screen's surviving targets.")
} else {
  r <- res[hit, ]
  say(sprintf("  rho = %.3f over %d shared genes", r$rho, r$n_genes))
  say(sprintf("  rank %d of %d pairs (percentile %.1f%%, 100%% = most similar)",
              r$rank, nrow(res), 100 * (1 - (r$rank - 1) / nrow(res))))
  say("  INTERPRETATION: the paper says ZZEF1 acts through EDF1. If so this pair")
  say("  should sit well above a typical pair. A middling rank does not refute")
  say("  their mouse and islet evidence; it says this screen alone doesn't show it.")
  for (g in c("ZZEF1", "EDF1")) {
    o <- res[res$a == g | res$b == g, ]
    o <- o[order(-o$rho), ]
    partner <- ifelse(o$a[1] == g, o$b[1], o$a[1])
    say(sprintf("  %s's single most similar perturbation: %s (rho %.3f)",
                g, partner, o$rho[1]))
  }
}
write.csv(res, file.path(RES, sprintf("signature_correlations_%s.csv", screen)),
          row.names = FALSE)
say(""); say("wrote results/signature_correlations_", screen, ".csv")

# ---- clustering order (the heatmap itself is drawn by 11_result_figures.py,
# ---- which scales its colours to the real range of the data) ---------------
ok <- which(rowSums(is.na(C)) < nrow(C) - 1)
if (length(ok) > 2) {
  Cs <- C[ok, ok]; Cs[is.na(Cs)] <- 0
  h <- hclust(as.dist(1 - Cs), method = "average")
  say(""); say("clustering order (average linkage on 1 - rho):")
  say("  ", paste(rownames(Cs)[h$order], collapse = " "))
  say("  (run 11_result_figures.py for the heatmap)")
}
say(""); say("=== done ===")
close(con)
cat("\nSummary written to results/SIGNATURES_", screen, ".txt\n", sep = "")
