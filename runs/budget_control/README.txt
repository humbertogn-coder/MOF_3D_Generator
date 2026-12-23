Second walltime period of the selected Fe2 framework with NH2-BDC of iteration 2 (TAMU Grace).
Prepared 2026-12-23, not run. Part B of docs/MAGNETIC_CONTROLS_PLAN.md. Optional: it is run only
if the group asks for it, and it is independent of the magnetic controls.

What it is: in iteration 2 this framework had one period of 12 h and no label; the 18 frameworks
of the pool completion were allowed two periods. Here the relaxation continues from the last
geometry of iteration 2 (relax/CONTCAR of the Zenodo archive, copied to relax/POSCAR) with the
INCAR, KPOINTS and job script of iteration 2, for one period of 12 h on 48 cores.

1) Copy budget_control.tar.gz to Grace scratch, then:
     cd /scratch/user/$USER && tar xzf budget_control.tar.gz && cd budget_control
     ACCOUNT=<account> bash submit_all.sh
2) bash check_status.sh
3) The relaxation gets this one period. If the job ends by walltime during the static runs (the
   relaxation is marked done: relax/RELAX_DONE exists), submit once more with the same command:
   it resumes at the static run. If the relaxation did not meet the force criterion, it may be
   closed by hand only under the rule of docs/POOL_COMPLETION_PLAN.md (largest force at most
   0.25 eV/A and gap stable to within 0.05 eV over the last 50 ionic steps); otherwise the
   framework stays without a label.
4) bash collect_results.sh        # -> budget_control_results.tar.gz (no WAVECAR, CHG*, POTCAR)
5) On the PC, in the repository (results unpacked in <results>):
     python scripts/32_magnetic_controls.py --parse-budget <results>
   -> data/dft/budget_control_results.csv. data/dft/dft_results.csv keeps the record of
      iteration 2 (one period, no label).

Estimate: 600 to 700 core-hours (576 for the period, the rest for the two static runs).
POTCAR files are built on Grace and stay there.
