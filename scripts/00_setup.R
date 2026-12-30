#!/usr/bin/env Rscript
# Step 0 - install sceptre and verify the environment.
#
# Run once, after:
#     conda env create -f environment.yml
#     conda activate crispr
#
# sceptre is not on CRAN or conda-forge, so it is compiled from the authors'
# GitHub repository here. Everything it links against and imports is already
# installed by environment.yml, including assorthead from bioconda - that one
# is a Bioconductor package, which install_github cannot resolve on its own.

options(repos = c(CRAN = "https://cloud.r-project.org"))

cat("R:        ", R.version.string, "\n")
cat("library:  ", .libPaths()[1], "\n\n")

if (!grepl("envs/crispr", .libPaths()[1], fixed = TRUE)) {
  cat("WARNING: the active R library is not inside the crispr conda env.\n")
  cat("         Run 'conda activate crispr' first, or packages install into\n")
  cat("         your base R library and may affect other projects.\n\n")
}

# --- check the dependency that caused the first failure --------------------
# sceptre 0.99.1 declares: LinkingTo: Rcpp, BH, assorthead (>= 1.4.0)
if (!requireNamespace("assorthead", quietly = TRUE)) {
  cat("STOP: assorthead is missing.\n")
  cat("      It comes from bioconda via environment.yml. Recreate the env:\n")
  cat("        conda env remove -n crispr\n")
  cat("        conda env create -f environment.yml\n")
  quit(status = 1)
}
if (packageVersion("assorthead") < "1.4.0") {
  cat("STOP: assorthead", as.character(packageVersion("assorthead")),
      "is too old; sceptre needs >= 1.4.0.\n")
  cat("      This happens on R 4.4, where Bioconductor only offers 1.0.1.\n")
  cat("      environment.yml pins r-base=4.5 to avoid it. Recreate the env.\n")
  quit(status = 1)
}
cat("assorthead", as.character(packageVersion("assorthead")), "- ok\n\n")

# --- sceptre ---------------------------------------------------------------
# Pinned to the commit every result in this repository was computed with. The
# version number is not enough: 0.99.1 is a development version, and the default
# branch can change without it changing. To upgrade, change this line and re-run
# everything from 03 onwards.
SCEPTRE_SHA <- "20c33349c2c5a0df66589e37f67238e67c53bcb0"

if (!requireNamespace("sceptre", quietly = TRUE)) {
  cat("installing sceptre from GitHub (compiles C++, a few minutes)...\n")
  remotes::install_github("katsevich-lab/sceptre", ref = SCEPTRE_SHA,
                          upgrade = "never")
} else {
  cat("sceptre already installed\n")
}

# --- verification ----------------------------------------------------------
cat("\n--- verification ---\n")
ok <- TRUE

for (pkg in c("sceptre", "assorthead", "Matrix", "Rcpp", "data.table",
              "ggplot2", "hdf5r", "dplyr", "R.utils")) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("  ok    %-12s %s\n", pkg, as.character(packageVersion(pkg))))
  } else {
    cat(sprintf("  MISS  %-12s\n", pkg)); ok <- FALSE
  }
}

# An sceptre that was already installed may be another commit.
if (requireNamespace("sceptre", quietly = TRUE)) {
  sha <- packageDescription("sceptre")$RemoteSha
  if (identical(sha, SCEPTRE_SHA)) {
    cat("\n  sceptre is the pinned commit,", substr(SCEPTRE_SHA, 1, 8), "\n")
  } else {
    cat("\n  sceptre is NOT the pinned commit.\n",
        "    installed: ", if (is.null(sha)) "unknown" else sha, "\n",
        "    pinned:    ", SCEPTRE_SHA, "\n",
        "    To replace it: remove.packages(\"sceptre\"), then run this again.\n", sep = "")
    ok <- FALSE
  }
}

# Confirm the functions this project calls exist, not merely that sceptre
# loaded - an older sceptre installs cleanly but lacks most of them.
if (requireNamespace("sceptre", quietly = TRUE)) {
  wanted <- c("import_data_from_cellranger", "set_analysis_parameters",
              "assign_grnas", "run_qc", "run_calibration_check",
              "run_discovery_analysis", "write_outputs_to_directory")
  missing_fn <- wanted[!wanted %in% getNamespaceExports("sceptre")]
  if (length(missing_fn)) {
    cat("\n  sceptre is installed but these functions are absent:\n")
    cat(paste0("    ", missing_fn, collapse = "\n"), "\n")
    ok <- FALSE
  } else {
    cat("\n  all 7 pipeline functions present\n")
  }
}

cat("\n", if (ok) "Environment ready." else "Environment INCOMPLETE - see above.",
    "\n", sep = "")

# sceptredata holds only the package's own vignette examples. We never use it,
# and GitHub's API rate-limits unauthenticated downloads, so it is left out
# rather than failing noisily. To run the official example later:
#   remotes::install_github("katsevich-lab/sceptredata")

if (!ok) quit(status = 1)
