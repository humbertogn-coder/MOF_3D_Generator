Completion of the eligible pool of iteration 2 (protocol v2, TAMU Grace).
Prepared 2026-12-16. Plan and analysis fixed beforehand: docs/POOL_COMPLETION_PLAN.md.

What it is: the 18 frameworks that were eligible in iteration 2 (26 candidates) and were not in its
batch of 8. Not a ranked selection: all of them are computed, so that the selected batch can be
compared with every possible batch of 8 and with the exact expectation of random selection, with
real costs and failures. 15 M2 paddlewheel cds frameworks (Co 7, Fe 5, Cu 3) and 3 Zn4O pcu
frameworks, 53 to 108 atoms. CHGNet pre-relaxed (all 18 converged, no compressed bond left);
paddlewheels also run static_bs. Inputs identical in settings to iteration 2.
Predictions recorded before the run: data/al/pool_completion/predictions_before_dft.csv.

Walltime requests: 7 jobs of 24 h (more than 100 atoms) and 11 jobs of 12 h, on 48 cores:
SUs reserved at submission 7 x 1152 + 11 x 576 = 14,400 (charged: time actually used).
Estimate of the SUs used, from iteration 2 (about 470 core-hours per framework): 8,500,
budget 12,000.

1) Copy pool_completion.tar.gz to Grace scratch, then:
     cd /scratch/user/$USER && tar xzf pool_completion.tar.gz && cd pool_completion
     myproject                      # shows the allocations and their balance
     ACCOUNT=<account> bash submit_all.sh        # builds the POTCARs and submits 18 jobs
   To test with one job first:  ACCOUNT=<account> bash submit_all.sh pcu__Zn-N16__short-F4
2) bash check_status.sh             # stage of every framework and the queue
3) A job that reaches its walltime is resubmitted once with the same command (it resumes).
   A relaxation gets at most two walltime periods; see the stopping rules in the plan.
4) When everything shows "done" (or is closed under the rules):
     bash collect_results.sh        # -> pool_completion_results.tar.gz (no WAVECAR, CHG, POTCAR)
     sacct -u $USER -S 2026-12-16 -P --format=JobID,JobName%60,Start,Elapsed,NCPUS,State > pool_completion_sacct.txt
   Copy both files back.
5) On the PC, in the repository (results unpacked in <results>):
     python scripts/08_parse_dft.py --runs <results> --iteration 3 --out data/dft/pool_completion_results.csv
     # accounting -> data/dft/pool_completion_compute_log.csv (same columns as data/dft/compute_log.csv)
     python scripts/29_pool_completion.py
   data/dft/dft_results.csv (the three iterations) is not changed.
