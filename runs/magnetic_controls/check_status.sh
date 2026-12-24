#!/bin/bash
# Status of every branch of the magnetic controls.
# Usage:  bash check_status.sh
cd "$(dirname "$0")"
printf "%-46s %-4s %-12s %-5s %-9s %-14s %-9s %s\n" BRANCH TIER STATE SCF CONVERGED "E0(eV)" "MAG(muB)" NOTE
tail -n +2 batch.csv | cut -d, -f1,4 | while IFS=, read -r b tier; do
  st="not started"; scf=""; conv=""; e=""; mag=""; note=""
  [ -f "$b/INCAR.step1" ] && note="two steps"
  if [ -f "$b/INCAR.step1" ] && [ -f "$b/step1/OUTCAR" ] && [ ! -f "$b/OUTCAR" ]; then st="step 1"; fi
  if [ -f "$b/OUTCAR" ]; then
    st="running"
    scf=$(grep -c "^DAV:\|^RMM:\|^CG :\|^CGA:\|^DIA:\|^SDA:" "$b/OSZICAR" 2>/dev/null); scf=${scf:-0}
    e=$(grep "E0=" "$b/OSZICAR" 2>/dev/null | tail -1 | awk '{print $5}')
    mag=$(grep "E0=" "$b/OSZICAR" 2>/dev/null | tail -1 | awk '{print $NF}')
    if grep -q "General timing" "$b/OUTCAR"; then
      st="finished"
      if grep -q "aborting loop because EDIFF is reached" "$b/OUTCAR"; then conv="yes"; else conv="NO"; fi
    fi
  fi
  printf "%-46s %-4s %-12s %-5s %-9s %-14s %-9s %s\n" "$b" "$tier" "$st" "$scf" "$conv" "${e:-}" "${mag:-}" "$note"
done
echo; squeue -u "$USER" -o "%.10i %.50j %.8T %.10M %.10L" 2>/dev/null
