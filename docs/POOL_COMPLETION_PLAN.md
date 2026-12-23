# Completing the eligible pool of iteration 2: plan written before the calculations

Written on 2026-12-16, before any of the 18 frameworks below was computed. It fixes the
question, the frameworks, the protocol and the analysis in advance, so that the result cannot
shape the way it is evaluated.

## Question

The retrospective benchmark on QMOF compares the acquisition rule with random selection for the
same number of labels, at no cost per label. A reviewer asked for a comparison that includes the
real cost and the failed calculations. That needs DFT results for frameworks that the rule did
not select.

In iteration 2 the rule chose 8 frameworks out of 26 eligible candidates
(`data/al/iter2/acquisition_ranking.csv`). Computing the other 18 completes that pool. With all
26 known, the outcome of every possible batch of 8 is known, so the expectation of random
selection is exact and the place of the selected batch among all batches can be stated. No
random draw is needed, and no sampling noise enters the baseline.

## Frameworks

The 18 frameworks of `data/al/pool_completion/selected_batch.csv`: every candidate that was eligible in
iteration 2 and was not selected. Fifteen are M2(CO2)4 paddlewheel frameworks on the cds net (Co 7,
Fe 5, Cu 3) and three are Zn4O frameworks on the pcu net; 53 to 108 atoms per cell. They are not
ranked or filtered further. The eligibility rules are those of iteration 2 (no M3(CO2)6 family, no
Zn or Mn paddlewheel on cds, no Fe4 bcu, at most 160 atoms).

## Protocol

The same as for iterations 1 and 2 (protocol v2): pre-relaxation with CHGNet, spin-polarized
PBE-D3(BJ) relaxation from the ferromagnetic start, static calculation, and a broken-symmetry
static calculation for every paddlewheel framework. Inputs are written by
`scripts/07_prepare_vasp.py` with no change to `src/mofal/vasp.py`. Results are parsed by
`scripts/08_parse_dft.py` with the same acceptance rules (volume change within 20 %, cell angles
within 10°, quality control of the relaxed structure, no ligand moment above 0.3 muB, converged
relaxation and static calculation). The cluster is Grace (48 cores per node); iterations 1 and 2
ran on FASTER (64 cores per node), so core-hours are compared with that difference stated.

The results are kept apart from the archive of the three iterations: the parsed table goes to
`data/dft/pool_completion_results.csv` and the accounting to
`data/dft/pool_completion_compute_log.csv`. `data/dft/dft_results.csv` (37 rows, 18 labels) is not
changed, so every table of the study as it was run stays reproducible. The model is not retrained
with the new labels for any result of this test.

Rules for stopping, fixed in advance:

- A relaxation gets at most two walltime periods (12 h up to 100 atoms, 24 h above), as before.
- A relaxation that has not met the force criterion after the second period may be stopped by
  hand only under the rule already used: largest residual force at most 0.25 eV/A and a gap
  stable to within 0.05 eV over the last 50 ionic steps. Otherwise the framework gets no label.
- A framework that collapses or shears is not restarted.
- Budget: 12,000 core-hours. If the budget is reached, the frameworks still running are
  reported as "not finished within the budget" and count as frameworks without a label.

## Predictions recorded before the calculations

`data/al/pool_completion/predictions_before_dft.csv` holds, for each of the 18 frameworks: the prediction
and tree spread of the model that ranked the pool (iteration 2), the prediction of the model
trained with all 18 labels (iteration 3), the QMOF median gap of the metal, and the periodic
GFN1-xTB gap at the pre-relaxed geometry. The chemistry rule (model for frameworks with Fe, Co
or Cu, GFN1-xTB for Zn4O) is evaluated on these frameworks as a prospective test.

## Analysis (`scripts/29_pool_completion.py`)

A hit is a framework with an accepted PBE-D3(BJ) gap below 0.5 eV. A framework without an accepted
label is not a hit, whatever the reason. The same analysis is repeated with a threshold of 1 eV and
with "accepted label" as the outcome.

Primary result. K is the number of hits among the 26 frameworks of the pool and k the number
among the 8 selected ones (k = 3 is already known). The expectation of random selection is
8 K / 26. The probability that a random batch of 8 has at least k hits is the upper tail of the
hypergeometric distribution. Both are reported, whatever they turn out to be.

Cost. Core-hours per framework and per accepted label for the selected batch and for the other
18, from the SLURM accounting; hits per 1,000 core-hours for the selected batch and the expectation
for a random batch of 8 (mean over all batches, computed exactly from the per-framework costs and
outcomes by enumeration or, if that is too slow, by 10^6 random batches with a fixed seed).

Secondary results. Rank correlation between the acquisition score and the gap over the labelled
frameworks of the pool; hits of the 8 lowest predicted gaps (greedy) and of the 8 lowest
lower-confidence bounds; errors of the four recorded predictions on the new labels, by group.

What would count against the rule. If the probability above is not small, the result is that, inside
a pool already restricted by the eligibility rules, the ranking did not do better than chance in
this iteration. That outcome is as reportable as the opposite one. Fifteen of the 18 remaining
frameworks are Co, Fe and Cu paddlewheels with predicted gaps below 1 eV, so this outcome is
plausible.

## What this test does not cover

It concerns one iteration, one pool of 26 and one batch of 8. It does not test selection from the
whole catalogue, where the eligibility rules and the choice of the metal do part of the work, and it
does not replace the retrospective benchmark. The selected batch contains two Zn4O frameworks that
the caps placed there as closed-shell checks; they cannot be hits, and this is part of the rule being
tested.

## What happened (written on 2026-12-19, after the calculations)

The sections above were written before any of the 18 frameworks was computed and are unchanged.
This section records how the run departed from them.

All 18 frameworks gave an accepted label. The jobs ran on Grace from 2026-12-17 to 2026-12-19:
33 jobs, 13,400 core-hours (`data/dft/pool_completion_compute_log.csv`, from `sacct`).

Budget. The 12,000 core-hours were reached at 10:23 CST on 2026-12-18 (cumulative core-hours over
the job start and wall times). Five frameworks finished after that moment: Co short-H, Co short-NH2,
Co short-Nring1, Co long-F8 and Fe short-H. The primary result is reported as the plan states,
with these five counted as frameworks without a label (`with_budget_cap` in
`results/pool_completion/pool_summary.json`). Because the allocation allowed it, they were
completed, and the result for the complete pool is reported as well (`complete_pool`), as a
deviation from the plan.

Restarts. Each relaxation round and each job restarts from the CONTCAR with the initial moments of
the INCAR, since no WAVECAR is kept. For four Co frameworks the restart after a converged or nearly
converged round did not converge electronically (NELM reached in every ionic step, energies far too
high) or reached a spin state higher in energy. They were closed by `runs/pool_completion/close_relaxations.sh`:

- Co short-NH2 and Co short-Nring1 were stopped under the rule above, on their last valid round:
  largest force 0.077 and 0.061 eV/A, gap within 0.016 and 0.002 eV over the last 50 ionic steps,
  every SCF converged. For Co short-Nring1 that round had been overwritten on Grace by the failed
  restart and was recovered from the first copy of the results.
- Co long-F8 and Co short-H use a round that reached the force criterion of the relaxation
  ("reached required accuracy", 0.048 and 0.043 eV/A) but whose confirming round failed as
  described. This departs from the two-round convergence check of `run.slrm` and is stated as
  such. Their geometries are `CONTCAR_round1_<name>` in the same folder.

Walltimes. To shorten the queue, the static calculations of the five frameworks above were
submitted with 6 h (12 h, then 8 h, for Co long-F8) instead of 12 h or 24 h. All finished within
their limits.

Spin solutions. For Co long-Nring1 the broken-symmetry start reached a state with 2 muB, 0.22 eV
above the ferromagnetic solution, not the non-magnetic low-spin state that is the lowest for the
other six Co frameworks; its label (0.026 eV) may therefore not be the lowest state. For Fe long-H
and Fe short-H the broken-symmetry calculation did not converge and the label is the ferromagnetic
solution, as for Fe short-Nring1 in iteration 2.

Results files: `data/dft/pool_completion_results.csv`, `data/dft/pool_completion_spin_solutions.csv`,
`results/pool_completion/` (`scripts/29_pool_completion.py`). `data/dft/dft_results.csv` and
`data/dft/spin_solutions.csv` are unchanged.

Record of the plan. The plan and the predictions were committed in the local repository
(commit 119d83d, 16 December 2026) before the first job started (17 December 2026, 01:49 CST,
`data/dft/pool_completion_compute_log.csv`). They reached GitHub only on 19 December 2026 with
the results, so the public history does not date them independently of the authors.

Caps. Lifting the cap per metal alone, or the cap per net alone, leaves the selected batch with
three hits below 0.5 eV; lifting both lets four Co and four Fe frameworks in and gives five
(`cap_sensitivity` in `results/pool_completion/pool_summary.json`). The two caps together, not the
cap per metal alone, kept the Fe and Co frameworks out.

## Checks added on 2026-12-23, after two internal reviews

Nothing above was changed. These points qualify the comparison and are reported with it
(`scripts/31_review_checks.py`; Tables S26 to S28 of the Supporting Information).

Walltime. The plan says "at most two walltime periods, as before". In iteration 2 the selected
Fe2 framework with NH2-BDC had received one 12 h period and was not restarted, so it has no label.
In the completion six frameworks needed their second period (Co long-F8, Co long-Nring2, Co short-H,
Co short-NH2, Co short-Nring1, Fe short-H). The unselected frameworks therefore had more time than
that selected one.

Spin states. Read atom by atom, three labels of the completion come from a state that is not
uniform over the cell: Cu long-Nring2 (0.462 eV; one Cu2 unit ferromagnetic, one antiferromagnetic),
Co long-Nring1 (0.026 eV; one Co near high spin, three low spin) and Fe short-H (0.165 eV; one Fe2
unit high spin, one intermediate spin). All three are hits below 0.5 eV. The selected Cu
long-Nring1 reached the same kind of mixed state from the broken-symmetry start (0.62 eV) and has no
label because its static run from the ferromagnetic start did not converge; the rule was applied
as written, but the two frameworks were not treated alike.

Other ways of counting (`results/pool_completion/pool_sensitivity.csv`): hits in the pool, hits in
the selected batch, probability that a random batch of 8 does at least as well.

| Treatment | Pool | Batch | Probability |
|---|---|---|---|
| as computed, complete pool | 10 | 3 | 0.69 |
| budget fixed beforehand | 9 | 3 | 0.59 |
| one walltime period for every framework | 9 | 3 | 0.59 |
| selected Fe2 NH2-BDC counted as a hit | 11 | 4 | 0.46 |
| labels in a mixed spin state not counted as hits | 7 | 3 | 0.36 |
| both of the last two | 8 | 4 | 0.17 |

Batches allowed by the caps (`results/pool_completion/cap_feasible_batches.csv`). Of the 1,562,275
batches of 8 from the pool, 2,022 satisfy the caps of iteration 2 (4 per net, 2 per metal, 4 per
substituent). Every one of them holds the two Co4 bcu frameworks, two Fe2, two Cu2 and two Zn4O
frameworks. They contain 3, 4 or 5 hits below 0.5 eV (352, 1,079 and 591 batches; mean 4.12). The
selected batch has 3. Within the caps the ranking chose among the Fe2, Cu2 and Zn4O frameworks
only, and its choice was not better than a random one.

