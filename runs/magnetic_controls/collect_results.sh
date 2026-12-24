#!/bin/bash
# Pack the outputs of the magnetic controls (no WAVECAR, CHG*, POTCAR) into one archive.
# Usage (in this folder):  bash collect_results.sh   -> <folder name>_results.tar.gz
set -euo pipefail
cd "$(dirname "$0")"
files=$(tail -n +2 batch.csv | cut -d, -f1 | while read -r b; do
  for f in OUTCAR vasprun.xml OSZICAR DOSCAR EIGENVAL INCAR INCAR.step1 KPOINTS POSCAR STATIC_DONE vasp.log \
           step1/OUTCAR step1/vasprun.xml step1/OSZICAR step1/INCAR step1/STEP1_DONE step1/vasp.log \
           attempt1/OUTCAR attempt1/OSZICAR attempt1/vasp.log; do
    if [ -f "$b/$f" ]; then echo "$b/$f"; fi   # not "[ -f ] && echo": a missing last file would end the script (set -e)
  done; done)
out=$(basename "$PWD")_results.tar.gz
tar czf "$out" batch.csv $files
ls -lh "$out"
echo "POTCAR, CHGCAR or WAVECAR files in the archive (must be 0): $(tar tzf "$out" | grep -c -i "potcar\|chgcar\|wavecar" || true)"
