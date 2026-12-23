#!/bin/bash
# Pack the outputs of the magnetic controls (no WAVECAR, CHG*, POTCAR) into one archive.
# Usage (on Grace, in this folder):  bash collect_results.sh   -> magnetic_controls_results.tar.gz
set -euo pipefail
cd "$(dirname "$0")"
files=$(tail -n +2 batch.csv | cut -d, -f1 | while read -r b; do
  for f in OUTCAR vasprun.xml OSZICAR DOSCAR EIGENVAL INCAR INCAR.step1 KPOINTS POSCAR STATIC_DONE vasp.log \
           step1/OUTCAR step1/vasprun.xml step1/OSZICAR step1/INCAR step1/STEP1_DONE step1/vasp.log \
           attempt1/OUTCAR attempt1/OSZICAR attempt1/vasp.log; do
    [ -f "$b/$f" ] && echo "$b/$f"
  done; done)
tar czf magnetic_controls_results.tar.gz batch.csv $files
ls -lh magnetic_controls_results.tar.gz
tar tzf magnetic_controls_results.tar.gz | grep -c -i "potcar\|chgcar\|wavecar" || true
