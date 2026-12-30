#!/usr/bin/env Rscript
# 12_pathways.R -- which biological programmes does each knockdown move?
#
#   Rscript scripts/12_pathways.R RQC
#   Rscript scripts/12_pathways.R GWAS
#   Rscript scripts/12_pathways.R GWAS --gtf data/annotation/gencode.v32.gtf
#
# --gtf enables the proximity check below, and is needed only to override the
# default. 01_download.py fetches GENCODE v32 -- the release Cell Ranger's
# GRCh38-2020-A reference is built from -- to
# data/annotation/gencode.v32.annotation.gtf.gz, and this stage picks it up
# from there on its own, gzipped or not. Any GRCh38 GENCODE/Ensembl GTF works.
# If the file is absent the stage still runs, and says it skipped the check.
#
# Reads results/discovery_all_<screen>.csv (written by 08_verify.R) and nothing
# else from the pipeline. Writes only into results/tables/. Minutes, not hours;
# safe to run beside a discovery job.
#
# WHY GSEA ON THE FULL RANKED LIST, NOT OVER-REPRESENTATION ON THE HITS
#
# Over-representation asks "are my significant genes enriched for set X?", so a
# target with five significant genes can never return anything, however
# consistent its sub-threshold shifts are. In this screen that is most targets:
# PELO has 11 hits, ZZEF1 few. Every target, though, has a COMPLETE ranked list
# -- one value per gene that passed pairwise QC -- so GSEA asks the better
# question: are set X's genes bunched at either end of that ranking? The
# thresholded version is run as a cross-check only (see --ora below), where its
# universe is restricted to the genes that target actually tested.
#
# The ranking statistic is sign(log2FC) * -log10(p). Direction and evidence
# both enter: a gene with a large fold change measured in nine cells does not
# outrank a smaller, well-measured one, and up- and down-moved genes sit at
# opposite ends so NES carries a direction.
#
# GENE SETS: GO Biological Process and Reactome, 15-500 genes, via msigdbr.
#
# msigdbr 26.2.0 carries MSigDB release 2026.2.Hs: the package version pins the
# gene-set content, so `r-msigdbr=26` in environment.yml pins the sets too. The
# data are fetched once on first use and cached under ~/.cache/R/msigdbr. If
# that cache cannot be written (it fails with "Invalid cross-device link" when
# R's temporary directory is on a different filesystem) the sets are simply
# re-downloaded each run: slower, same answer.
#
# Identifiers are Ensembl gene ids throughout, matching response_id in the
# discovery tables. Symbols are not used as keys anywhere: they are ambiguous
# and change between annotation releases.
#
# DETERMINISM: fgsea's multilevel p-values are sampled, so a seed is set per
# target (not once globally) -- that way the result for one target does not
# depend on how many targets ran before it, or on whether they ran in parallel.
# Set PATHWAY_CORES to use more than one core; results are unchanged by it.

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(data.table)
})

args   <- commandArgs(trailingOnly = TRUE)
screen <- if (length(args) >= 1 && !startsWith(args[1], "--")) args[1] else "RQC"
stopifnot(screen %in% c("GWAS", "RQC"))
opt <- function(name, default = NA_character_) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) default else args[i + 1L]
}
GTF      <- opt("--gtf")
RUN_ORA  <- !("--no-ora" %in% args)
NAMES    <- NULL      # set_id -> name, filled by build_sets()
MIN_SIZE <- 15L
MAX_SIZE <- 500L
ALPHA    <- 0.05          # BH level for calling a gene set enriched
WRITE_Q  <- 0.25          # only sets this close to significance are written out
PROX_KB  <- 300           # a hit this close to its target is proximity-flagged
SEED     <- 1L
CORES    <- as.integer(Sys.getenv("PATHWAY_CORES", "1"))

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
TAB  <- file.path(RES, "tables")
if (is.na(GTF)) {
  for (cand in file.path(ROOT, "data", "annotation",
                         c("gencode.v32.annotation.gtf.gz",
                           "gencode.v32.annotation.gtf",
                           "Homo_sapiens.GRCh38.98.gtf.gz",
                           "Homo_sapiens.GRCh38.98.gtf")))
    if (is.na(GTF) && file.exists(cand)) GTF <- cand
}
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
OUT  <- file.path(RES, sprintf("PATHWAYS_%s.txt", screen))
con  <- file(OUT, open = "wt")
say  <- function(...) { m <- paste0(...); cat(m, "\n"); writeLines(m, con) }

f <- file.path(RES, sprintf("discovery_all_%s.csv", screen))
if (!file.exists(f)) {
  say("missing ", f, " -- run 08_verify.R ", screen, " first")
  close(con); quit(status = 0)
}

say("=== pathway enrichment: ", screen, " === ", format(Sys.time()))
say("fgsea ", as.character(packageVersion("fgsea")),
    " | msigdbr ", as.character(packageVersion("msigdbr")))

dis <- as.data.table(read.csv(f, stringsAsFactors = FALSE))
dis <- dis[as.logical(pass_qc)]
dis[, sig := as.logical(significant)]
say(sprintf("pairs passing pairwise QC: %s over %d targets",
            format(nrow(dis), big.mark = ","), uniqueN(dis$grna_target)))

# ---- proximity flags, if a GTF was given ----------------------------------
# CRISPRi silencing spreads for kilobases, so a hit gene sitting next to the
# target it came from is suspect on position alone. The flag does not say a
# pair is an artefact -- about half the flagged hits here go UP, which
# spreading silencing cannot do -- so nothing is dropped from the main run.
# The second run below simply removes them and reports what moved.
dis[, prox := FALSE]
if (!is.na(GTF)) {
  if (!file.exists(GTF)) stop("no such GTF: ", GTF)
  # Read the gene rows only: the full GTF is 3 million lines of exons and
  # transcripts this stage never looks at.
  reader <- if (grepl("\\.gz$", GTF)) "zcat" else "cat"
  g <- fread(cmd = sprintf("%s %s | awk -F'\\t' '$3==\"gene\"'",
                           reader, shQuote(GTF)),
             header = FALSE, select = c(1, 4, 5, 7, 9),
             col.names = c("chr", "start", "end", "strand", "attr"))
  g <- g[!grepl("PAR_Y", attr)]
  g[, gene := sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", attr))]
  g[, sym  := sub('.*gene_name "([^"]+)".*', "\\1", attr)]
  g[, tss  := ifelse(strand == "+", start, end)]
  g <- unique(g, by = "gene")
  loc <- g[, .(gene, chr, tss)]
  sym2gene <- unique(g, by = "sym")[, setNames(gene, sym)]
  # The target's own gene: the positive-control table already pairs each
  # target with its transcript; fall back to the symbol for the rest.
  pc <- file.path(RES, sprintf("positive_control_pairs_%s.csv", screen))
  tid <- if (file.exists(pc)) {
    p <- read.csv(pc, stringsAsFactors = FALSE)
    setNames(p$response_id, p$grna_target)
  } else setNames(character(0), character(0))
  tg <- unique(dis$grna_target)
  tid <- setNames(ifelse(tg %in% names(tid), tid[tg], sym2gene[tg]), tg)
  say(sprintf("targets placed on the genome: %d of %d", sum(!is.na(tid)), length(tg)))
  a <- loc[match(dis$response_id, loc$gene)]
  b <- loc[match(tid[dis$grna_target], loc$gene)]
  same <- !is.na(a$chr) & !is.na(b$chr) & a$chr == b$chr
  d_kb <- ifelse(same, abs(a$tss - b$tss) / 1000, Inf)
  dis[, distance_kb := d_kb]
  dis[, prox := !is.na(distance_kb) & distance_kb < PROX_KB]
  say(sprintf("pairs within %d kb of their own target: %d, of which %d are hits (%.2f%%, against %.2f%% for pairs on another chromosome)",
              PROX_KB, sum(dis$prox), sum(dis$prox & dis$sig),
              100 * mean(dis[prox == TRUE]$sig),
              100 * mean(dis[is.infinite(distance_kb)]$sig)))
  fwrite(dis[!is.na(distance_kb) & is.finite(distance_kb),
             .(grna_target, response_id, response_symbol, distance_kb,
               log_2_fold_change, p_value, significant, proximity_flag = prox)][order(distance_kb)],
         file.path(TAB, sprintf("neighbour_distance_%s.csv", screen)))
  say("wrote results/tables/neighbour_distance_", screen, ".csv")
} else {
  say("no gene annotation found: proximity flags not computed, enrichment run",
      " once on all pairs. Get it with: python3 scripts/01_download.py GENCODE")
}

# ---- gene sets -------------------------------------------------------------
build_sets <- function(universe) {
  say(""); say("--- gene sets ---")
  grab <- function(coll, sub, tag) {
    x <- as.data.table(msigdbr(species = "Homo sapiens", collection = coll,
                               subcollection = sub))
    x <- x[!is.na(ensembl_gene) & ensembl_gene %in% universe]
    say(sprintf("%-9s %5d sets, %5d of the screen's genes annotated, MSigDB %s",
                tag, uniqueN(x$gs_name), uniqueN(x$ensembl_gene),
                paste(unique(x$db_version), collapse = "/")))
    x[, .(set_id = gs_id, set_name = gs_name, source = tag,
          go_id = gs_exact_source, gene = ensembl_gene)]
  }
  m <- rbind(grab("C5", "GO:BP", "GO:BP"), grab("C2", "CP:REACTOME", "REACTOME"))
  m <- unique(m, by = c("set_id", "gene"))
  NAMES <<- unique(m[, .(set_id, set_name, source, go_id)])
  sets <- split(m$gene, m$set_id)
  keep <- lengths(sets) >= MIN_SIZE & lengths(sets) <= MAX_SIZE
  say(sprintf("%d sets in all, %d left after the %d-%d gene size filter",
              length(sets), sum(keep), MIN_SIZE, MAX_SIZE))
  sets[keep]
}

# Set names are tidied for reading: MSigDB writes GOBP_RIBOSOME_BIOGENESIS.
pretty <- function(ids) {
  n <- NAMES$set_name[match(ids, NAMES$set_id)]
  n <- sub("^(GOBP|REACTOME)_", "", n)
  n <- gsub("_", " ", n)
  n <- tolower(n)
  paste0(toupper(substr(n, 1, 1)), substr(n, 2, nchar(n)))
}

universe <- sort(unique(dis$response_id))
SETS <- build_sets(universe)

# ---- GSEA, one target at a time -------------------------------------------
run_gsea <- function(d, sets, tag) {
  tg <- sort(unique(d$grna_target))
  one <- function(t) {
    x <- d[grna_target == t]
    s <- sign(x$log_2_fold_change) * -log10(pmax(x$p_value, 1e-300))
    # sceptre's p-values are discrete -- RQC runs on permutations, so ASCC1 has
    # 842 distinct ranking values for 16,002 genes. Genes tied on p would then
    # be ordered by whatever order the rows arrived in, and that alone moved one
    # NES in 1,010 by 1.34 and flipped its sign. The tie-break below is a
    # vanishing fraction of the statistic, so it cannot change the ranking
    # between genes with different p-values; inside a tie it orders by the
    # z-statistic, i.e. by strength of evidence, which is the intent anyway.
    se_l2 <- x$se_fold_change / (x$fold_change * log(2))
    z     <- x$log_2_fold_change / se_l2
    s     <- s + 1e-6 * rank(ifelse(is.finite(z), z, 0)) / length(z)
    s <- setNames(s, x$response_id)
    s <- s[is.finite(s)]
    s <- sort(s, decreasing = TRUE)
    set.seed(SEED)
    r <- suppressWarnings(fgsea(sets, s, minSize = MIN_SIZE, maxSize = MAX_SIZE,
                                nproc = 1))
    if (!nrow(r)) return(NULL)
    r[, `:=`(target = t, n_genes_ranked = length(s),
             padj = p.adjust(pval, method = "BH"))]
    r[]
  }
  res <- if (CORES > 1) parallel::mclapply(tg, one, mc.cores = CORES) else lapply(tg, one)
  res <- data.table::rbindlist(Filter(Negate(is.null), res))
  say(sprintf("%s: %d targets tested, %d target-set rows, %d significant at BH %.2f",
              tag, length(tg), nrow(res), sum(res$padj < ALPHA), ALPHA))
  res
}

say(""); say("--- GSEA on the full ranked list, BH within each target ---")
G <- run_gsea(dis, SETS, "all pairs")

shape <- function(res, n_targets) {
  res[, `:=`(set_id   = pathway,
             source   = NAMES$source[match(pathway, NAMES$set_id)],
             set_name = pretty(pathway))]
  # How many targets share each set: a set that lights up for most targets
  # says what the screen has in common, not what distinguishes one target.
  hit <- res[padj < ALPHA]
  n_sig <- hit[, .N, by = pathway]
  res[, targets_significant := n_sig$N[match(pathway, n_sig$pathway)]]
  res[is.na(targets_significant), targets_significant := 0L]
  res[, shared := targets_significant > n_targets / 2]
  # The leading edge is only meaningful for a set that came out significant,
  # and carrying it for all 116,000 rows made this file 45 MB -- too big to
  # keep in a repository, for columns nobody can interpret. Significant rows
  # keep it in full; the rest keep every number and an empty leading edge.
  res[, leading_edge_n := lengths(leadingEdge)]
  res[, leading_edge := ""]
  res[padj < ALPHA,
      leading_edge := vapply(leadingEdge, function(x) paste(x, collapse = ";"), "")]
  res[order(target, padj)][, .(
    target, set_id, set_name, source, size, NES, pval, padj,
    n_genes_ranked, n_targets_tested = n_targets, targets_significant,
    shared, leading_edge_n, leading_edge)]
}

n_tg <- uniqueN(dis$grna_target)
out <- shape(G, n_tg)
# Every target x set combination is 181,536 rows and 30 MB per screen, most of
# it sets that nothing happened to. Only rows within WRITE_Q of significance are
# written; the summary below is computed from all of them first, so no count
# here depends on the cut. Raise WRITE_Q to 1 to keep the full matrix.
fwrite(out[padj < WRITE_Q], file.path(TAB, sprintf("pathways_%s.csv", screen)))
say(sprintf("rows written: %d of %d (padj < %.2f)",
            nrow(out[padj < WRITE_Q]), nrow(out), WRITE_Q))
say("wrote results/tables/pathways_", screen, ".csv")

# ---- what the summary should actually say ----------------------------------
sig <- out[padj < ALPHA]
say(""); say("--- enrichment summary ---")
say(sprintf("targets tested: %d   gene sets tested per target: %d",
            n_tg, length(SETS)))
say(sprintf("significant target-set pairs at BH %.2f: %d (%d distinct sets)",
            ALPHA, nrow(sig), uniqueN(sig$set_id)))
per <- sig[, .(sets = .N, up = sum(NES > 0), down = sum(NES < 0)), by = target][order(-sets)]
say(""); say("per target (most enriched first):")
for (i in seq_len(nrow(per)))
  say(sprintf("  %-12s %5d sets  %4d up  %4d down", per$target[i], per$sets[i],
              per$up[i], per$down[i]))
none <- setdiff(sort(unique(dis$grna_target)), per$target)
say(""); say(sprintf("targets with NO significant set: %d%s", length(none),
                     if (length(none)) paste0(" -- ", paste(none, collapse = ", ")) else ""))

# How many genes each enrichment actually rests on. ASCC1's eight DNA
# replication sets have a leading edge of ONE gene -- ANAPC16, which sits
# 1.1 kb from ASCC1 and is almost certainly CRISPRi spreading. A set of 108
# genes called significant on the strength of one of them is an artefact
# waiting to be found, so the count is reported and kept in the table.
thin <- sig[leading_edge_n <= 2]
say(""); say(sprintf("enrichments resting on 1-2 genes: %d of %d (%.1f%%)",
                     nrow(thin), nrow(sig), 100 * nrow(thin) / max(nrow(sig), 1)))
if (nrow(thin)) {
  tt <- thin[, .N, by = target][order(-N)]
  say(sprintf("  worst: %s", paste(sprintf("%s (%d)", tt$target, tt$N),
                                   collapse = ", ")))
}

shared <- unique(sig[shared == TRUE, .(set_id, set_name, targets_significant)])[
  order(-targets_significant)]
say(""); say(sprintf("sets significant for more than half of the %d targets: %d",
                     n_tg, nrow(shared)))
if (nrow(shared)) for (i in seq_len(min(12L, nrow(shared))))
  say(sprintf("  %-58s %d targets", substr(shared$set_name[i], 1, 58),
              shared$targets_significant[i]))
say("  (these describe the screen, not one target; 12b_pathway_figures.py",
    " puts them in their own panel)")

# ---- the same thing with proximity-flagged pairs removed -------------------
if (!is.na(GTF) && any(dis$prox)) {
  say(""); say("--- repeat, with pairs within ", PROX_KB,
               " kb of their own target removed ---")
  G2 <- run_gsea(dis[prox == FALSE], SETS, "proximity-flagged removed")
  out2 <- shape(G2, uniqueN(dis[prox == FALSE]$grna_target))
  fwrite(out2[padj < WRITE_Q], file.path(TAB, sprintf("pathways_%s_no_proximal.csv", screen)))
  a <- out[padj < ALPHA, paste(target, set_id)]
  b <- out2[padj < ALPHA, paste(target, set_id)]
  say(sprintf("significant sets: %d before, %d after; %d lost, %d gained",
              length(a), length(b), length(setdiff(a, b)), length(setdiff(b, a))))
  ch <- merge(out[, .(target, set_id, set_name, NES)],
              out2[, .(target, set_id, NES2 = NES)], by = c("target", "set_id"))
  ch[, d := abs(NES - NES2)]
  ch <- ch[order(-d)][1:min(8L, nrow(ch))]
  say("largest NES changes:")
  for (i in seq_len(nrow(ch)))
    say(sprintf("  %-10s %-44s %+.2f -> %+.2f", ch$target[i],
                substr(ch$set_name[i], 1, 44), ch$NES[i], ch$NES2[i]))
  say("wrote results/tables/pathways_", screen, "_no_proximal.csv")
}

# ---- over-representation cross-check, five highest-hit targets -------------
# Deliberately a cross-check and nothing more. Its universe is the genes THAT
# target tested, not the whole transcriptome: using all 19,635 genes as the
# universe pretends every gene had a chance of being called, which inflates
# every term that is merely well expressed.
if (RUN_ORA && requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  say(""); say("--- cross-check: over-representation on the thresholded hits ---")
  top5 <- dis[sig == TRUE, .N, by = grna_target][order(-N)][1:min(5L, .N)]
  rows <- list()
  for (i in seq_len(nrow(top5))) {
    t <- top5$grna_target[i]
    x <- dis[grna_target == t]
    e <- suppressMessages(clusterProfiler::enrichGO(
      gene = x[sig == TRUE]$response_id, universe = x$response_id,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
      minGSSize = MIN_SIZE, maxGSSize = MAX_SIZE,
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1))
    r <- if (is.null(e)) NULL else as.data.table(as.data.frame(e))
    say(sprintf("  %-12s %5d hits of %5d tested  ->  %d sets at BH %.2f",
                t, nrow(x[sig == TRUE]), nrow(x),
                if (is.null(r)) 0L else sum(r$p.adjust < ALPHA), ALPHA))
    if (!is.null(r) && nrow(r)) rows[[t]] <- cbind(target = t, r)
  }
  if (length(rows)) {
    ora <- rbindlist(rows, fill = TRUE)
    fwrite(ora[p.adjust < WRITE_Q], file.path(TAB, sprintf("pathways_ora_%s.csv", screen)))
    say("wrote results/tables/pathways_ora_", screen, ".csv")
    # The two methods label sets differently -- MSigDB ids here (M29088),
    # GO ids there (GO:0006412) -- so they are matched on the GO id MSigDB
    # records for each C5 set. Comparing the labels directly finds nothing,
    # which looks like disagreement and is only a vocabulary mismatch.
    # Only C5 sets carry a GO id; Reactome's exact_source is an R-HSA- id, so
    # the source filter is what makes the count below mean what it says.
    key <- NAMES[source == "GO:BP" & !is.na(go_id) & go_id != "", .(set_id, go_id)]
    g_go <- merge(out[padj < ALPHA, .(target, set_id)], key, by = "set_id")
    both <- merge(ora[p.adjust < ALPHA, .(target, go_id = ID)], g_go,
                  by = c("target", "go_id"))
    say(sprintf("GO:BP sets significant by GSEA: %d; by over-representation: %d; by both: %d",
                nrow(g_go), nrow(ora[p.adjust < ALPHA]), nrow(both)))
    if (nrow(both)) say(sprintf("  e.g. %s", paste(utils::head(unique(
      pretty(both$set_id)), 4), collapse = "; ")))
  }
} else if (RUN_ORA) {
  say(""); say("clusterProfiler not installed: over-representation cross-check skipped")
}

say(""); say("=== done ===")
close(con)
cat("\nSummary written to results/PATHWAYS_", screen, ".txt\n", sep = "")
