# Single-cell CRISPRi reanalysis

An independent reanalysis of two published single-cell CRISPR interference
(CRISPRi) screens in human pancreatic β cells, using calibrated inference and
roughly four times the cells of the original analysis.

The data are from GEO series
[GSE273677](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273677),
deposited with Nan *et al.*, *Nature Metabolism* 8:139–158 (2026),
[doi:10.1038/s42255-025-01407-6](https://doi.org/10.1038/s42255-025-01407-6).
Nothing here is new experimental data; the contribution is the analysis.

## The two screens

Both perturb genes by CRISPRi — dCas9-KRAB knockdown, not knockout — in the
EndoC-βH1 human β-cell line, reading out the whole transcriptome of every cell.

| | GWAS screen | RQC screen |
|---|---|---|
| what was perturbed | 61 genes near type-2-diabetes GWAS loci | 40 ribosome quality-control genes |
| targets analysed here | 42 | 29 |
| cells as sequenced | 41,642 | 20,385 |
| cells after quality control | 39,515 | 11,583 |
| multiplicity of infection | high (2.61 guides per cell) | low (1.26) |

## What this analysis does differently

**It keeps the cells that carry more than one guide.** The original analysis
excluded every cell with two or more distinct guides. In a library averaging
2.61 guides per cell that removes about 77% of the GWAS screen. This
reanalysis instead uses
[SCEPTRE](https://katsevich-lab.github.io/sceptre/)'s high-multiplicity mode,
which is built for that design and compares each perturbation against the
cells that did not receive it, and so analyses 39,515 cells rather than
roughly 9,700.

**It reports a calibration check.** Before testing anything real, the method is
run on 5,000 negative-control pairs whose p-values should be uniform if the
test is behaving.

| | GWAS | RQC |
|---|---|---|
| median null p-value (want 0.5) | 0.492 | 0.508 |
| fraction below 0.05 (want 0.05) | 0.0526 | 0.0520 |
| called significant at BH 0.1 | 1 of 5,000 | 0 of 5,000 |
| Kolmogorov–Smirnov vs uniform | p = 0.331 | p = 0.119 |

Every intended knockdown was recovered: 42 of 42 and 29 of 29 positive
controls, at a median log₂ fold change of −2.15 and −2.18.

**It checks for CRISPRi spreading.** dCas9-KRAB deposits a repressive mark that
can travel kilobases, so a gene near its target can be silenced by proximity
rather than biology. Every result is screened for this. One case is worth
naming: eight DNA-replication and cell-cycle enrichments attributed to ASCC1
each rest on a single gene in their leading edge — ANAPC16, 1.1 kb away — and
all eight reverse sign when it is removed.

## A result

Perturbation signatures were compared between every pair of targets, and each
pair's similarity scored against both partners' own typical similarity, so that
a target which resembles everything is not credited with resembling anything in
particular.

![Specificity of perturbation signatures in the GWAS screen](results/figures/specificity_GWAS.png)

Of all 861 pairs in the GWAS screen, the most specific is **ABCC8–KCNJ11** —
the two subunits of the β-cell ATP-sensitive potassium channel, recovered from
transcriptome signatures alone, with nothing in the method aware that they form
a complex.

The two genes lie 4.5 kb apart and were selected from the same index variant
(rs5219), so the proximity check above applies directly: neither knockdown
lowers the other gene, which rules out cross-silencing as the explanation.

## Running it

```bash
conda env create -f environment.yml
conda activate crispr
./run_pipeline.sh all
```

Stages run in order and can be run individually (`./run_pipeline.sh verify`).
The discovery stage takes about 8 hours per screen; everything else is minutes.
Raw data is downloaded from GEO by `scripts/01_download.py` and is not stored
here. `environment-lock.txt` pins all 391 package builds, and `scripts/00_setup.R`
pins SCEPTRE to the exact commit used.

Figures are produced by `scripts/10_diagnostic_figures.py`,
`scripts/11_result_figures.py` and `scripts/12b_pathway_figures.py`, all against
the shared rules in `scripts/figstyle.py`, which also carries a layout checker
every figure must pass. Captions are in `results/figures/CAPTIONS.md`.

## Status

The pipeline, the figures and the derived tables are complete and reproducible.
Work still in progress:

- a written comparison against the original analysis's gene calls, pending two
  confound checks (cells per target, and knockdown strength measured here)
- a sensitivity analysis restricting the GWAS screen to single-guide cells, to
  separate the effect of the cell-inclusion choice from the method itself
- reanalysis of a bone CRISPRi screen
  ([GSE261283](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261283),
  Kahlani *et al.*, [doi:10.64898/2026.02.11.705362](https://doi.org/10.64898/2026.02.11.705362))

Findings reported here are from this reanalysis and are not claims about the
original publication's conclusions, which rest on experimental evidence beyond
these data.

## Licence

Code is MIT-licensed. The underlying data belong to their depositors and are
subject to GEO's terms.
