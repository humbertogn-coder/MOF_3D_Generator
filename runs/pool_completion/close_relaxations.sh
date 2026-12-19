#!/bin/bash
# Close the relaxations of the pool-completion batch that used their two periods, so that the
# static calculations can run on the accepted geometry. Nothing is submitted and nothing is
# deleted: files of the rounds that are not used are moved to relax/later_rounds/.
#
# Usage (on Grace, in the pool_completion folder, with the CONTCAR_round1_* files copied there):
#   bash close_relaxations.sh <name> [<name> ...]
#
#   cds__Co-N317__short-NH2  rule of docs/POOL_COMPLETION_PLAN.md: largest force 0.077 eV/A
#                            (<= 0.25) and gap within 0.016 eV over the last 50 ionic steps
#   cds__Co-N317__long-F8    the first round of the second period met the force criterion
#                            (0.048 eV/A, "reached required accuracy"); the confirming restart
#                            did not converge electronically. Its files and geometry are used.
#   cds__Co-N317__short-H    the first round of the first period met the force criterion
#                            (0.043 eV/A); every later restart did not converge or reached a
#                            state 0.62 eV higher. Its files and geometry are used.
#   cds__Co-N317__short-Nring1  rule of the plan, on the last round of the first period (93
#                            steps; largest force 0.061 eV/A; gap within 0.002 eV over the last
#                            50 steps); the restart of the second period did not converge
#                            electronically in any step. Needs period1_cds__Co-N317__short-Nring1.tar.gz
#                            in this folder (files of that round, recovered from the first copy
#                            of the results; its geometry equals relax/POSCAR_end_round1).
set -euo pipefail
cd "$(dirname "$0")"
running=$(squeue -u "${USER:-$(whoami)}" -h -o "%j" 2>/dev/null || true)

use_round1() {   # $1 = framework, $2 = note
  local n=$1 r=$1/relax
  [ -f "CONTCAR_round1_$n" ] || { echo "[skip] $n: CONTCAR_round1_$n is not in this folder"; return; }
  [ -f "$r/OUTCAR.round1" ] && [ -f "$r/vasprun.round1.xml" ] || { echo "[skip] $n: round-1 files missing"; return; }
  mkdir -p "$r/later_rounds"
  for f in OUTCAR OSZICAR vasprun.xml CONTCAR XDATCAR OUTCAR.round2 vasprun.round2.xml; do
    [ -f "$r/$f" ] && mv -n "$r/$f" "$r/later_rounds/"
  done
  cp "$r/OUTCAR.round1" "$r/OUTCAR"
  cp "$r/vasprun.round1.xml" "$r/vasprun.xml"
  cp "CONTCAR_round1_$n" "$r/CONTCAR"
  echo "$2" > "$r/RELAX_DONE"
  echo "[ready]  $n: round-1 geometry in relax/CONTCAR; later rounds in relax/later_rounds/"
}

for n in "$@"; do
  n=${n%/}
  [ -d "$n/relax" ] || { echo "[skip] $n: no such folder"; continue; }
  if echo "$running" | grep -qx "${n:0:60}"; then echo "[skip] $n: still in the queue (scancel it first)"; continue; fi
  if [ -f "$n/relax/RELAX_DONE" ] || [ -f "$n/EXCLUDED" ]; then echo "[skip] $n: already closed"; continue; fi
  case $n in
    cds__Co-N317__short-NH2)
      echo "stopped: two relaxation periods used; largest force 0.077 eV/A; gap 0.042-0.058 eV over the last 50 ionic steps; rule of docs/POOL_COMPLETION_PLAN.md" > "$n/relax/RELAX_DONE"
      echo "[ready]  $n: relaxation closed under the rule of the plan" ;;
    cds__Co-N317__long-F8)
      use_round1 "$n" "stopped: round 1 of the second period reached the force criterion (0.048 eV/A); the confirming restart (round 2) did not converge electronically in any step; round-1 geometry used" ;;
    cds__Co-N317__short-H)
      use_round1 "$n" "stopped: round 1 of the first period reached the force criterion (0.043 eV/A); later restarts did not converge electronically or reached a state 0.62 eV higher; round-1 geometry used" ;;
    cds__Co-N317__short-Nring1)
      r=$n/relax; t=period1_$n.tar.gz
      [ -f "$t" ] || { echo "[skip] $n: $t is not in this folder"; continue; }
      tar xzf "$t" -C "$r"
      cmp -s "$r/period1/CONTCAR" "$r/POSCAR_end_round1" || { echo "[skip] $n: period-1 geometry differs from POSCAR_end_round1, nothing changed"; continue; }
      mkdir -p "$r/later_rounds"
      for f in OUTCAR OSZICAR vasprun.xml CONTCAR XDATCAR; do [ -f "$r/$f" ] && mv -n "$r/$f" "$r/later_rounds/"; done
      for f in OUTCAR OSZICAR vasprun.xml CONTCAR; do cp "$r/period1/$f" "$r/$f"; done
      echo "stopped: two relaxation periods used; last valid round is round 2 of the first period (93 steps); largest force 0.061 eV/A; gap 0.181-0.183 eV over the last 50 ionic steps; the second period did not converge electronically in any step; rule of docs/POOL_COMPLETION_PLAN.md" > "$r/RELAX_DONE"
      echo "[ready]  $n: relaxation closed under the rule of the plan (period-1 files restored)" ;;
    *) echo "[skip] $n: no rule for this framework" ;;
  esac
done
echo
echo "Then submit only the ones marked [ready], by name:"
echo "  ACCOUNT=\${ACCOUNT:-<account>} bash submit_all.sh <name> [<name> ...]"
