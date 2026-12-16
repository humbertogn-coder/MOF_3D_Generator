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
