#!/usr/bin/env Rscript
# Step 2a - build the gRNA target table that sceptre needs.
#
#     conda activate crispr
#     Rscript scripts/02_guide_tables.R
#
# sceptre needs a data frame mapping each gRNA to the element it targets, with
# columns `grna_id` and `grna_target`, and non-targeting controls labelled
# exactly "non-targeting". GEO does not ship that table, but the guide names in
# features.tsv.gz encode it: every guide is NAME-<n>, where NAME is the gene.
#
# This script derives the table and then checks every assumption behind it, so
# that a change in naming fails here rather than silently producing a wrong
# target assignment three steps later.

# Find the repo root by walking up until data/ is found, so the script works
# whether it is run from the repo root or from scripts/.
find_root <- function() {
  p <- normalizePath(getwd())
  for (i in 1:4) {
    if (dir.exists(file.path(p, "data")) && dir.exists(file.path(p, "scripts"))) return(p)
    p <- dirname(p)
  }
  stop("cannot locate the repo root (no folder with both data/ and scripts/ above ", getwd(), ")")
}
root <- find_root()

DATA <- file.path(root, "data", "GSE273677")
OUT  <- file.path(root, "results")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# The two screens are separate experiments with different guide libraries and
# different feature counts, so they become two sceptre objects, never one.
SCREENS <- list(
  GWAS = paste0("GWAS-rep", 1:7),   # 61 type 2 diabetes genes
  RQC  = paste0("RQC-rep", 1:2)     # 40 ribosome quality control genes
)

read_features <- function(lib) {
  f <- file.path(DATA, lib, "features.tsv.gz")
  if (!file.exists(f)) stop("missing: ", f, "\nRun scripts/01_download.py first.")
  x <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE,
                  col.names = c("id", "name", "type"))
  x
}

cat("Building gRNA target tables for GSE273677\n")

for (screen in names(SCREENS)) {
  libs <- SCREENS[[screen]]
  cat("\n=== ", screen, " (", length(libs), " libraries) ===\n", sep = "")

  feats <- lapply(libs, read_features)
  names(feats) <- libs

  # 1. every library in a screen must carry the identical guide library,
  #    otherwise they cannot be imported together
  guide_sets <- lapply(feats, function(x) x$name[x$type == "CRISPR Guide Capture"])
  if (length(unique(lapply(guide_sets, sort))) != 1L) {
    stop(screen, ": libraries do not share one guide set; cannot import together")
  }
  guides <- guide_sets[[1]]
  genes  <- feats[[1]]$name[feats[[1]]$type == "Gene Expression"]
  cat("  guides: ", length(guides), " | genes: ", length(genes),
      " | guide set identical across libraries: yes\n", sep = "")

  # 2. every guide name must end in -<number>, or the parse below is wrong
  bad <- guides[!grepl("^.+-[0-9]+$", guides)]
  if (length(bad)) {
    stop(screen, ": guide names not matching NAME-<n>: ", paste(bad, collapse = ", "))
  }

  # 3. derive the target by stripping only the final -<number>
  target <- sub("-[0-9]+$", "", guides)

  # 4. sceptre requires the exact label "non-targeting" for controls
  is_nt <- grepl("^non-targeting$", target, ignore.case = TRUE)
  target[is_nt] <- "non-targeting"

  tbl <- data.frame(grna_id = guides, grna_target = target,
                    stringsAsFactors = FALSE)

  # 5. each targeting guide's gene must exist in the expression matrix, or the
  #    on-target knockdown check has nothing to measure
  targets <- setdiff(unique(target), "non-targeting")
  absent  <- setdiff(targets, genes)
  if (length(absent)) {
    stop(screen, ": target(s) absent from the gene list: ",
         paste(absent, collapse = ", "),
         "\nThe guide-name parse is probably wrong for these.")
  }

  per <- table(table(target[!is_nt]))
  cat("  targets: ", length(targets),
      " | all present as gene symbols: yes\n", sep = "")
  cat("  guides per target: ",
      paste(sprintf("%s guides x%d", names(per), as.integer(per)), collapse = ", "),
      "\n", sep = "")
  cat("  non-targeting guides: ", sum(is_nt), "\n", sep = "")

  path <- file.path(OUT, sprintf("guide_targets_%s.csv", screen))
  write.csv(tbl, path, row.names = FALSE, quote = FALSE)
  cat("  written: results/", basename(path), "\n", sep = "")
}

cat("\nBoth tables written. Next: scripts/03_import_qc.R\n")
