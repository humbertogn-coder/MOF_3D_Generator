#!/bin/bash
# Build the POTCARs and submit the branches of the magnetic controls (one job per branch).
# Usage (on Grace, in this folder):
#   ACCOUNT=<account> bash submit_all.sh            every branch
#   ACCOUNT=<account> TIER=1 bash submit_all.sh     only the branches of tier 1 (batch.csv)
#   ACCOUNT=<account> bash submit_all.sh cds__Cu-N409__short-F4/afm_ud_du_m1     named branches
# Branches that are done, queued or running are skipped. The plan allows one attempt per branch:
# a branch with an OUTCAR that did not finish is NOT submitted again unless RETRY=1 is given,
# and a second attempt has to be recorded as a deviation from the plan.
# Slurm account: ACCOUNT variable or a file .account in this folder (list yours with `myproject`).
# Cluster: an optional file sbatch_extra overrides the #SBATCH defaults of run_static.slrm (Grace:
# medium, 48 cores), e.g. for TAMU FASTER:  echo "--partition=cpu --ntasks=64 --mem=240G" > sbatch_extra
# /scratch is shared by Grace and FASTER. Jobs of two clusters must never write in the same folder:
# a second cluster needs its own copy of this folder (README.txt). The cluster of the first
# submission is kept in the file .cluster and a submission from another cluster is refused.
# POTCARs: built here where the PAW library exists (Grace); for FASTER build them first on Grace
# in the copy of the folder:  bash make_potcars_all.sh
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
cd "$ROOT"
ACCOUNT=${ACCOUNT:-$(cat "$ROOT/.account" 2>/dev/null || true)}
acct=(); [ -n "$ACCOUNT" ] && acct=(--account="$ACCOUNT")
echo "Slurm account: ${ACCOUNT:-<default of your user>}"
extra=(); [ -s "$ROOT/sbatch_extra" ] && read -r -a extra < "$ROOT/sbatch_extra"
[ ${#extra[@]} -gt 0 ] && echo "sbatch options: ${extra[*]}"
here=$(scontrol show config 2>/dev/null | awk '/^ClusterName/ {print $3}' || true)
if [ -n "$here" ]; then
  if [ -f "$ROOT/.cluster" ] && [ "$(cat "$ROOT/.cluster")" != "$here" ]; then
    echo "This folder was submitted on $(cat "$ROOT/.cluster") and this cluster is $here."
    echo "Nothing submitted: use a separate copy of the folder for $here (README.txt)."; exit 1
  fi
  echo "$here" > "$ROOT/.cluster"
fi
running=$(squeue -u "${USER:-$(whoami)}" -h -o "%j" 2>/dev/null || true)
targets=("$@")
if [ ${#targets[@]} -eq 0 ]; then
  mapfile -t targets < <(awk -F, -v t="${TIER:-}" 'NR>1 && (t=="" || $4==t) {print $1}' batch.csv)
fi
for b in "${targets[@]}"; do
  b=${b%/}
  [ -f "$b/INCAR" ] || { echo "[no such branch] $b"; continue; }
  job="mc__${b//\//__}"
  if [ -f "$b/STATIC_DONE" ]; then echo "[done]     $b"; continue; fi
  if echo "$running" | grep -qx "${job:0:60}"; then echo "[queued]   $b"; continue; fi
  if { [ -f "$b/OUTCAR" ] || [ -f "$b/step1/OUTCAR" ]; } && [ "${RETRY:-0}" != "1" ]; then
    echo "[stopped]  $b has an OUTCAR that did not finish; one attempt per branch (RETRY=1 to submit again)"; continue; fi
  if [ ! -s "$b/POTCAR" ]; then
    bash "$ROOT/make_potcar.sh" "$b" > /dev/null || { echo "[no POTCAR] $b: run 'bash make_potcars_all.sh' on Grace first"; continue; }
  fi
  wt=$(cat "$b/walltime" 2>/dev/null || echo 08:00:00)
  (cd "$b" && sbatch "${acct[@]}" "${extra[@]}" --time="$wt" --job-name="${job:0:60}" "$ROOT/run_static.slrm")
done
