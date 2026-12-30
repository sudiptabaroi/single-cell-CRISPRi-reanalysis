#!/usr/bin/env bash
# Launch the overnight analysis so it survives logout, screen lock and idle.
#
#     conda activate crispr
#     ./run_overnight.sh              # both screens, GWAS first
#     ./run_overnight.sh RQC          # one screen only
#     ./run_overnight.sh --wait       # block until done; fails if a screen fails
#
# Check on it:
#     tail -f logs/overnight_*.log    # live output
#     cat results/STATUS_GWAS.txt     # stage-by-stage summary
#     pkill -f 07_discovery.R         # stop it
#
# Safe to re-run: 07_discovery.R checkpoints every heavy stage and skips
# whatever is already finished.

set -u
cd "$(dirname "$(readlink -f "$0")")"

WAIT=0
if [ "${1:-}" = "--wait" ]; then WAIT=1; shift; fi
SCREENS=("$@")
[ ${#SCREENS[@]} -eq 0 ] && SCREENS=(GWAS RQC)

if ! command -v Rscript >/dev/null; then
  echo "Rscript not found. Run 'conda activate crispr' first." >&2
  exit 1
fi
case "$(which Rscript)" in
  *envs/crispr*) ;;
  *) echo "WARNING: Rscript is $(which Rscript), not the crispr env."
     echo "         Run 'conda activate crispr' first, then try again." >&2
     exit 1 ;;
esac

mkdir -p logs
LOG="logs/overnight_$(date +%Y%m%d_%H%M).log"

# Keep the machine from suspending mid-run. Without this a Kubuntu desktop can
# sleep on idle and the job stops with no error, just silence.
INHIBIT=()
if command -v systemd-inhibit >/dev/null; then
  INHIBIT=(systemd-inhibit --what=idle:sleep --why="perturbseq overnight run" --mode=block)
else
  echo "NOTE: systemd-inhibit not found. Disable suspend manually in"
  echo "      System Settings > Power Management, or the run may stop."
fi

{
  echo "host:     $(hostname)"
  echo "started:  $(date -Is)"
  echo "Rscript:  $(which Rscript)"
  echo "screens:  ${SCREENS[*]}"
  echo "cores:    $(nproc)   memory: $(free -g | awk '/^Mem:/{print $2" GB"}')"
  echo "free disk: $(df -h . | awk 'NR==2{print $4}')"
  echo
} > "$LOG"

# nice 10 keeps the desktop responsive if anyone uses the machine.
nohup "${INHIBIT[@]}" nice -n 10 bash -c '
  failed=0
  for S in '"${SCREENS[*]}"'; do
    echo "######## $S starting $(date -Is)"
    Rscript scripts/07_discovery.R "$S"
    rc=$?
    if [ $rc -ne 0 ]; then
      failed=1
      echo "######## $S EXITED WITH CODE $rc at $(date -Is)"
    else
      echo "######## $S finished $(date -Is)"
    fi
  done
  echo "######## all done $(date -Is)"
  exit $failed
' >> "$LOG" 2>&1 &

PID=$!
echo "started  pid $PID"
echo "log      $LOG"
echo
echo "  tail -f $LOG"
echo "  cat results/STATUS_GWAS.txt"
echo
if [ "$WAIT" -eq 1 ]; then
  echo "waiting for discovery to finish (hours) ..."
  if wait "$PID"; then echo "discovery finished"
  else echo "discovery FAILED - see $LOG" >&2; exit 1; fi
else
  echo "It is safe to close the terminal. To stop: pkill -f 07_discovery.R"
fi
