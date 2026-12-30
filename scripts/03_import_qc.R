#!/usr/bin/env Rscript
# Step 2b - import into sceptre, assign gRNAs, run cell QC.
#
#     conda activate crispr
#     Rscript scripts/03_import_qc.R
#
# ---------------------------------------------------------------------------
# WHY THE TWO SCREENS USE DIFFERENT MOI SETTINGS
#
# Both screens were designed for low multiplicity of infection, but they did
# not turn out the same way. Measured in scripts/04_diagnose.R:
#
#   GWAS  the largest guide holds a median 60% of a cell's guide UMIs, and the
#         single-guide fraction barely moves as the UMI threshold rises
#         (23.0% at >=3 UMI, 23.5% at >=10). Cells really do carry several
#         guides at comparable abundance. That is high MOI, whatever the
#         design intended, so moi = "high".
#
#   RQC   the largest guide holds a median 98% of a cell's guide UMIs, and
#         raising the threshold from 1 to 3 UMI collapses the multi-guide
#         cells (17.0% -> 51.5% single-guide). One real guide plus ambient
#         contamination. That is low MOI, so moi = "low" stands.
#
# Running the GWAS screen as low MOI discarded 72% of its cells as "multiply
# infected", when they are in fact informative under the right model.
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
root <- file.path(find_root())

DATA <- file.path(root, "data", "GSE273677")
OUT  <- file.path(root, "results")
PROC <- file.path(root, "data", "processed")
dir.create(OUT,  showWarnings = FALSE, recursive = TRUE)
dir.create(PROC, showWarnings = FALSE, recursive = TRUE)

# Per-screen configuration. control_group follows from moi: with high MOI a
# cell carrying a non-targeting guide usually carries targeting guides too, so
# non-targeting cells are not an unperturbed control and the complement (cells
# without this guide) is the honest comparison.
CONFIG <- list(
  GWAS = list(libs = paste0("GWAS-rep", 1:7), moi = "high", control = "complement"),
  RQC  = list(libs = paste0("RQC-rep",  1:2), moi = "low",  control = "nt_cells")
)

cat("sceptre", as.character(packageVersion("sceptre")), "\n")

for (screen in names(CONFIG)) {
  cfg  <- CONFIG[[screen]]
  libs <- cfg$libs
  cat("\n================  ", screen, "  (moi = ", cfg$moi, ")  ================\n", sep = "")

  dirs <- file.path(DATA, libs)
  missing <- dirs[!dir.exists(dirs)]
  if (length(missing)) stop("missing library folders:\n  ", paste(missing, collapse = "\n  "))

  tbl_path <- file.path(OUT, sprintf("guide_targets_%s.csv", screen))
  if (!file.exists(tbl_path)) stop("missing ", tbl_path, "\nRun scripts/02_guide_tables.R first.")
  grna_tbl <- read.csv(tbl_path, stringsAsFactors = FALSE)
  targets  <- setdiff(unique(grna_tbl$grna_target), "non-targeting")
  cat("guide table: ", nrow(grna_tbl), " guides, ", length(targets), " targets",
      " + non-targeting\n", sep = "")

  # --- import -------------------------------------------------------------
  cat("importing ", length(dirs), " libraries...\n", sep = "")
  obj <- import_data_from_cellranger(
    directories            = dirs,
    grna_target_data_frame = grna_tbl,
    moi                    = cfg$moi
  )

  # --- positive control pairs ---------------------------------------------
  # construct_positive_control_pairs() returns 0 pairs here. sceptre keys its
  # responses by the FIRST column of features.tsv.gz, the Ensembl gene ID,
  # while our grna_target values are gene symbols, so nothing matches. We map
  # symbol -> Ensembl ourselves. grna_target keeps the readable symbol; only
  # response_id has to match the matrix.
  feat <- read.delim(gzfile(file.path(DATA, libs[1], "features.tsv.gz")),
                     header = FALSE, stringsAsFactors = FALSE,
                     col.names = c("id", "name", "type"))
  genes  <- feat[feat$type == "Gene Expression", ]
  sym2id <- setNames(genes$id, genes$name)
  rid    <- rownames(get_response_matrix(obj))

  pc_pairs <- data.frame(grna_target = targets,
                         response_id = unname(sym2id[targets]),
                         stringsAsFactors = FALSE)
  pc_pairs <- pc_pairs[!is.na(pc_pairs$response_id) & pc_pairs$response_id %in% rid, ]
  cat("positive control pairs: ", nrow(pc_pairs), " of ", length(targets), " targets\n", sep = "")
  if (nrow(pc_pairs) < length(targets))
    cat("  unmapped: ", paste(setdiff(targets, pc_pairs$grna_target), collapse = ", "), "\n", sep = "")
  if (nrow(pc_pairs) == 0)
    stop("no positive control pairs could be built - the on-target check would be empty")
  write.csv(pc_pairs, file.path(OUT, sprintf("positive_control_pairs_%s.csv", screen)),
            row.names = FALSE, quote = FALSE)

  # --- analysis parameters -------------------------------------------------
  # singleton tests each guide on its own instead of pooling a target's guides.
  # That is the point of the project: several targets carry guides that do
  # nothing, and pooling dilutes a real effect toward zero.
  obj <- set_analysis_parameters(
    sceptre_object            = obj,
    positive_control_pairs    = pc_pairs,
    side                      = "both",
    grna_integration_strategy = "singleton",
    control_group             = cfg$control
  )
  print(obj)

  # --- assign gRNAs --------------------------------------------------------
  # Left at the default: "maximum" under low MOI, "mixture" under high MOI.
  # sceptre's own documentation notes a parameterization inconsistency in the
  # mixture method, so the GWAS assignments are worth sanity-checking against
  # scripts/05_guide_burden.R before the results are trusted.
  cat("\nassigning gRNAs...\n")
  obj <- assign_grnas(obj, parallel = FALSE)
  print(obj)

  p <- try(plot_assign_grnas(obj), silent = TRUE)
  if (!inherits(p, "try-error")) {
    ggplot2::ggsave(file.path(OUT, sprintf("assign_grnas_%s.png", screen)),
                    p, width = 9, height = 6, dpi = 150, bg = "white")
  }

  # --- cell QC -------------------------------------------------------------
  cat("\nrunning QC...\n")
  obj <- run_qc(obj)
  print(obj)   # <- the authoritative cell count is here, as "N cells (M after cellwise QC)"

  p <- try(plot_run_qc(obj), silent = TRUE)
  if (!inherits(p, "try-error")) {
    ggplot2::ggsave(file.path(OUT, sprintf("run_qc_%s.png", screen)),
                    p, width = 9, height = 6, dpi = 150, bg = "white")
  }

  # --- save ----------------------------------------------------------------
  rds <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
  saveRDS(obj, rds)
  cat("\nsaved: data/processed/", basename(rds), "\n", sep = "")
  cat("figures: results/assign_grnas_", screen, ".png, results/run_qc_", screen, ".png\n", sep = "")
}

cat("\nDone. Next: scripts/05_guide_burden.R, then the calibration check.\n")
