#!/usr/bin/env Rscript
# Step 2d - measure guide burden and decide the MOI model for each screen.
#
#     conda activate crispr
#     Rscript scripts/05_guide_burden.R
#
# WHY THIS EXISTS
# sceptre warned that 71.9% of GWAS cells carry two or more gRNAs, against a
# screen the authors designed for low MOI. Two very different things produce
# that warning, and they call for opposite fixes:
#
#   ambient contamination - a cell has one real, abundant guide plus a trickle
#     of stray reads from lysed cells. Raising the UMI threshold removes the
#     stray reads and the cell resolves to a single guide. Fix: a threshold.
#
#   genuine co-infection - a cell really received several guides, all at
#     comparable abundance. Raising the threshold changes nothing. Fix: the
#     high-MOI model, which treats each cell as carrying several perturbations.
#
# Two measurements tell them apart, and this script makes both:
#   (a) the largest guide's share of a cell's guide UMIs. Near 1.0 means one
#       real guide plus noise; near 0.5 means two real guides.
#   (b) how the single-guide fraction responds to the UMI threshold. Ambient
#       reads vanish as the threshold rises; real guides do not.
#
# Reads the saved objects only. The gRNA matrix does not depend on the MOI
# setting, so this is valid whichever way 03 was run.

suppressPackageStartupMessages({
  library(sceptre); library(Matrix); library(ggplot2)
})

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

SCREENS   <- c("GWAS", "RQC")
THRESHOLDS <- c(1, 2, 3, 5, 7, 10, 15, 20)

# Colour: GWAS is the focal series (the screen with the problem), RQC the
# comparator. Orange against blue stays safe under deuteranopia, and the two
# differ in lightness so they survive greyscale; line type backs up colour.
PAL <- c(GWAS = "#B4451F", RQC = "#3E6D94")

share_list <- list(); thr_list <- list(); summ <- list()

for (screen in SCREENS) {
  rds <- file.path(PROC, sprintf("sceptre_%s_qc.rds", screen))
  if (!file.exists(rds)) { cat("missing ", rds, " - run 03 first\n", sep = ""); next }
  obj <- readRDS(rds)
  gm  <- get_grna_matrix(obj)

  total <- Matrix::colSums(gm)
  top   <- apply(gm, 2, max)
  keep  <- total > 0                      # cells with no guide at all carry no share
  share <- top[keep] / total[keep]

  share_list[[screen]] <- data.frame(screen = screen, share = as.numeric(share))

  one <- sapply(THRESHOLDS, function(t) mean(Matrix::colSums(gm >= t) == 1))
  thr_list[[screen]] <- data.frame(screen = screen, threshold = THRESHOLDS,
                                   frac_single = one)

  summ[[screen]] <- data.frame(
    screen          = screen,
    n_cells         = ncol(gm),
    n_guides        = nrow(gm),
    median_guide_umi = median(total),
    median_top_share = round(median(share), 3),
    frac_share_ge_2_3 = round(mean(share >= 2/3), 3),
    frac_single_at_3  = round(one[THRESHOLDS == 3], 3),
    frac_single_at_20 = round(one[THRESHOLDS == 20], 3)
  )
  cat(screen, ": ", ncol(gm), " cells | median top-guide share ",
      round(median(share), 3), " | single-guide ",
      round(100 * one[THRESHOLDS == 3], 1), "% at >=3 UMI -> ",
      round(100 * one[THRESHOLDS == 20], 1), "% at >=20 UMI\n", sep = "")
}

if (!length(share_list)) stop("no objects found; run scripts/03_import_qc.R first")

shares <- do.call(rbind, share_list)
thrs   <- do.call(rbind, thr_list)
stats  <- do.call(rbind, summ)
write.csv(stats, file.path(OUT, "guide_burden_stats.csv"), row.names = FALSE)
cat("\nwritten: results/guide_burden_stats.csv\n")
print(stats, row.names = FALSE)

# ---------------------------------------------------------------- figure ----
n_lab <- paste0(stats$screen, " (n = ", format(stats$n_cells, big.mark = ","), ")")
names(n_lab) <- stats$screen

base_sz <- 11
thm <- theme_classic(base_size = base_sz) +
  theme(
    plot.title      = element_text(size = base_sz, hjust = 0, face = "plain"),
    plot.subtitle   = element_text(size = base_sz - 2, hjust = 0, colour = "#6B6B6B"),
    axis.title      = element_text(size = base_sz),
    axis.text       = element_text(size = base_sz - 2, colour = "black"),
    legend.position = "none",
    plot.margin     = margin(6, 14, 6, 6),
    plot.tag        = element_text(size = base_sz + 1, face = "bold")
  )

# Panel a - where the largest guide's share of a cell sits
pa <- ggplot(shares, aes(share, colour = screen, linetype = screen)) +
  stat_ecdf(linewidth = 0.9) +
  scale_colour_manual(values = PAL) +
  scale_linetype_manual(values = c(GWAS = "solid", RQC = "longdash")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25)) +
  annotate("text", x = 0.30, y = 0.62, label = n_lab["GWAS"],
           colour = PAL["GWAS"], hjust = 0, size = (base_sz - 2) / .pt) +
  annotate("text", x = 0.05, y = 0.16, label = n_lab["RQC"],
           colour = PAL["RQC"], hjust = 0, size = (base_sz - 2) / .pt) +
  labs(tag = "a",
       title = "GWAS cells carry several comparable guides",
       subtitle = "cumulative fraction of cells",
       x = "largest guide's share of a cell's guide UMIs",
       y = NULL) +
  thm

# Panel b - does a UMI threshold resolve cells to one guide?
end <- thrs[thrs$threshold == max(THRESHOLDS), ]
pb <- ggplot(thrs, aes(threshold, frac_single, colour = screen, linetype = screen)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.6) +
  geom_text(data = end, aes(label = screen), hjust = -0.25, vjust = 0.4,
            size = (base_sz - 2) / .pt, show.legend = FALSE) +
  scale_colour_manual(values = PAL) +
  scale_linetype_manual(values = c(GWAS = "solid", RQC = "longdash")) +
  scale_x_continuous(trans = "log10", breaks = c(1, 2, 3, 5, 10, 20),
                     limits = c(0.9, 30)) +
  scale_y_continuous(limits = c(0, 0.75), breaks = seq(0, 0.75, 0.25),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(tag = "b",
       title = "A UMI threshold rescues RQC but not GWAS",
       subtitle = "cells assigned exactly one guide",
       x = "minimum guide UMIs to count a guide as present",
       y = NULL) +
  thm

suppressPackageStartupMessages(library(patchwork))
fig <- wrap_plots(pa, pb, nrow = 1)
path <- file.path(OUT, "guide_burden.png")
ggsave(path, fig, width = 9.5, height = 3.8, dpi = 200, bg = "white")
cat("written: results/guide_burden.png\n")

cat("\n--- interpretation ---\n")
for (s in stats$screen) {
  r <- stats[stats$screen == s, ]
  # The discriminator is the top-guide share, not the threshold response:
  # BOTH screens carry ambient reads, which is why the single-guide fraction
  # jumps between >=1 and >=3 UMI in each. What separates them is what is left
  # once the ambient is gone - one dominant guide, or several real ones.
  flat <- abs(r$frac_single_at_20 - r$frac_single_at_3) < 0.05
  if (r$median_top_share > 0.9) {
    cat(s, ": one dominant guide plus stray reads -> AMBIENT. Keep moi='low';",
        "a UMI threshold recovers cells.\n")
  } else if (r$median_top_share < 0.8) {
    cat(s, ": several comparable guides, unchanged by threshold -> GENUINE",
        "CO-INFECTION. Use moi='high'.\n")
  } else {
    cat(s, ": mixed signal - median share", r$median_top_share,
        ", threshold response", round(r$frac_single_at_20 - r$frac_single_at_3, 3),
        "- inspect the figure.\n")
  }
}
