Magnetic controls at fixed geometry (static runs, TAMU Grace). Prepared 2026-12-23.
Plan, rules and expectations fixed beforehand: docs/MAGNETIC_CONTROLS_PLAN.md.

What it is: 19 static runs on 7 frameworks (batch.csv). Five labels of the study come from a spin
state that is not uniform over the cell, and one selected framework has no label. Each branch
repeats the static run of the label at the same geometry, starting from initial moments that
were not used before. The INCAR of a branch is the archived INCAR with a new MAGMOM, ISYM = 0,
ISTART = 0 and ICHARG = 2; KPOINTS and POSCAR are the archived files. Nothing here changes a
label of the study; the results are reported next to the archived labels.

Tiers (column tier of batch.csv), estimate from the archived static runs:
  1  Cu2 F4-BDC (3), Co4 bcu F4-BDC (2), Cu2 BDC positive control (2)     about  330 core-hours
  2  Cu2 N2-ring-BPDC (3), Co2 N-ring-BPDC (3)                           about  780 core-hours
  3  Cu2 N-ring-BPDC (4), Fe2 BDC (2)                                    about 1120 core-hours
Budget fixed in the plan: 3,000 core-hours. Walltime requested if every job used all of it: 5,520.

1) Copy magnetic_controls.tar.gz to Grace scratch, then:
     cd /scratch/user/$USER && tar xzf magnetic_controls.tar.gz && cd magnetic_controls
     myproject                                        # allocations and balance
     ACCOUNT=<account> TIER=1 bash submit_all.sh      # builds the POTCARs, submits the 7 jobs of tier 1
   To test with one job first (about 20 minutes on 48 cores):
     ACCOUNT=<account> bash submit_all.sh cds__Cu-N409__short-H/afm_ud_ud_m1
   Later tiers:  ACCOUNT=<account> TIER=2 bash submit_all.sh     (then TIER=3)
2) bash check_status.sh           # state of every branch and the queue
3) One attempt per branch. A static run cannot resume: a branch stopped by the walltime or by a
   node failure is submitted once more with RETRY=1 and the same inputs, and the repetition is
   written in the section "Deviations" of the plan. A branch that reaches NELM = 300 without
   converging is NOT repeated: it is reported as not converged.
     ACCOUNT=<account> RETRY=1 bash submit_all.sh <framework>/<branch>
4) When the tiers that were submitted show "finished":
     bash collect_results.sh      # -> magnetic_controls_results.tar.gz (no WAVECAR, CHG*, POTCAR)
   (The first copy of collect_results.sh, of 2026-12-23, stopped without writing the archive when
   the last branch of batch.csv had no attempt1/ folder. Corrected on 2026-12-24; in a folder
   that holds the first copy:  sed -i 's/^set -euo pipefail/set -uo pipefail/' collect_results.sh)
     sacct -u $USER -S 2026-12-23 -P --format=JobID,JobName%70,Start,Elapsed,NCPUS,State > magnetic_controls_sacct.txt
   Copy both files back.
5) On the PC, in the repository (results unpacked in <results>):
     python scripts/32_magnetic_controls.py --parse <results>
   -> data/dft/magnetic_controls.csv and results/magnetic_controls/ (branches.csv, summary.csv,
      counts.json). data/dft/dft_results.csv and data/dft/pool_completion_results.csv are not changed.

Replicates on FASTER (deviation 1 of the plan, 2026-12-24): tiers 1 and 2 are also run on FASTER
(64 cores), in a SEPARATE copy of this folder. /scratch is shared by Grace and FASTER: never
submit from FASTER in the folder used on Grace, two jobs would write the same files.
  a) Copy magnetic_controls_faster.tar.gz to scratch. It unpacks as magnetic_controls_faster/ and
     holds the same inputs plus the file sbatch_extra ("--partition=cpu --ntasks=64 --mem=240G").
  b) On Grace (the PAW library is there):
       cd /scratch/user/$USER && tar xzf magnetic_controls_faster.tar.gz
       cd magnetic_controls_faster && bash make_potcars_all.sh       # 19 POTCARs
  c) On FASTER:
       cd /scratch/user/$USER/magnetic_controls_faster
       ACCOUNT=<FASTER account> TIER=1 bash submit_all.sh
       ACCOUNT=<FASTER account> TIER=2 bash submit_all.sh
       bash check_status.sh
  d) bash collect_results.sh       # -> magnetic_controls_faster_results.tar.gz
  e) On the PC:  python scripts/32_magnetic_controls.py --parse <results of FASTER> --cluster FASTER
     (the rows of Grace are kept; every run of both clusters is reported)
  SUs reserved on FASTER at submission: 74 h x 64 = 4,736; estimate of use about 1,100.

The two branches with INCAR.step1 (hs_nup24, hs_nup16) run VASP twice in one job: step 1 with the
total moment fixed, then the run that counts, started from the density of step 1 with no
constraint. step1/CHGCAR stays on scratch.

POTCAR files are built on Grace by make_potcar.sh from POTCAR.spec. They are licensed: do not
copy them to the PC, to GitHub or to Zenodo. collect_results.sh leaves them out.
