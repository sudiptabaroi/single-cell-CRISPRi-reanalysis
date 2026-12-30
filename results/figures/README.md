# Figures

Captions, sample sizes and caveats are in [CAPTIONS.md](CAPTIONS.md). `<S>` is `GWAS` or `RQC`.

| Figure | Drawn by | Reads |
| --- | --- | --- |
| `guide_burden.png` | `10_diagnostic_figures.py` | raw matrices |
| `guide_load_per_cell.png` | `10_diagnostic_figures.py` | raw matrices |
| `qc_filters.png` | `10_diagnostic_figures.py` | raw matrices, `tables/qc_breakdown_<S>.csv` |
| `calibration_qq_<S>.png` | `11_result_figures.py` | `calibration_<S>.csv` |
| `controls_<S>.png` | `11_result_figures.py` | `power_check_<S>.csv`, `calibration_<S>.csv` |
| `discovery_<S>.png` | `11_result_figures.py` | `discovery_all_<S>.csv` |
| `specificity_<S>.png` | `11_result_figures.py` | `signature_correlations_<S>.csv`, `discovery_all_<S>.csv` |
| `signature_heatmap_<S>.png` | `11_result_figures.py` | `signature_correlations_<S>.csv`, both screens |
| `screen_genes_bone_vs_islet.png` | `11_result_figures.py` | GWAS-rep1 matrix, GSE261283 `.h5seurat` |

Tables are in `results/`. Script 11 compares its numbers with `VERIFY_<S>.txt` where that file reports them, and stops if any differ.

## Order

Scripts 01 to 07 must have finished; 07 takes about 8 hours for GWAS and its results are final. Then, in the `crispr` environment:

```bash
for s in GWAS RQC; do Rscript scripts/08_verify.R $s; done         # result CSVs, VERIFY_<S>.txt
for s in GWAS RQC; do Rscript scripts/08b_qc_breakdown.R $s; done  # QC percentages
for s in GWAS RQC; do Rscript scripts/09_signatures.R $s; done     # needs 08
python scripts/10_diagnostic_figures.py                            # needs 08b
python scripts/11_result_figures.py                                # needs 08 and 09
```

Both Python scripts take `--selftest`, which checks the layout on synthetic data and writes only to `/tmp/selftest_figures`. Script 11 also takes `--only <figure>` and `--screen <S>`.
