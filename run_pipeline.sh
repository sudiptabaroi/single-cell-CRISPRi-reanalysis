#!/usr/bin/env bash
# run_pipeline.sh -- run the whole analysis, or one stage of it.
#
#   ./run_pipeline.sh              every stage, in order. Discovery takes about
#                                  8 hours per screen, and this waits for it
#   ./run_pipeline.sh discover     discovery only, detached: returns at once and
#                                  survives logout. Run verify, signatures and
#                                  figures once it has finished
#   ./run_pipeline.sh figures      only the figure stages (fast, safe to repeat)
#   ./run_pipeline.sh verify RQC   one stage for one screen
#
# Each script is also runnable on its own; this file just records the order
# and saves you remembering it. Nothing here deletes or overwrites raw data.
set -euo pipefail
cd "$(dirname "$0")"
command -v Rscript >/dev/null || { echo "Rscript not found - conda activate crispr"; exit 1; }
case "${CONDA_DEFAULT_ENV:-}" in crispr) ;; *) echo "warning: expected the 'crispr' env, found '${CONDA_DEFAULT_ENV:-none}'";; esac

stage="${1:-all}"; screen="${2:-}"
screens() { if [ -n "$screen" ]; then echo "$screen"; else echo "GWAS RQC"; fi; }

run_setup()    { python scripts/01_download.py;  Rscript scripts/00_setup.R; }
run_prepare()  { Rscript scripts/02_guide_tables.R; Rscript scripts/03_import_qc.R; }
run_check()    { Rscript scripts/04_diagnose.R; }
run_power()    { Rscript scripts/06_calibration_power.R; }   # always does both screens
run_discover() { ./run_overnight.sh $(screens); }            # hours; detached
run_discover_wait() { ./run_overnight.sh --wait $(screens); }  # hours; blocks
run_verify()   { for s in $(screens); do Rscript scripts/08_verify.R "$s"; Rscript scripts/08b_qc_breakdown.R "$s"; done; }
run_signat()   { for s in $(screens); do Rscript scripts/09_signatures.R "$s"; done; }
run_figures()  { python scripts/10_diagnostic_figures.py; python scripts/11_result_figures.py; }

case "$stage" in
  all)       run_setup; run_prepare; run_check; run_power; run_discover_wait
             run_verify; run_signat; run_figures ;;
  setup)     run_setup ;;
  prepare)   run_prepare ;;
  check)     run_check ;;
  power)     run_power ;;
  discover)  run_discover ;;
  verify)    run_verify ;;
  signatures) run_signat ;;
  figures)   run_figures ;;
  *) echo "stages: all setup prepare check power discover verify signatures figures"; exit 1 ;;
esac
echo "stage '$stage' finished"
