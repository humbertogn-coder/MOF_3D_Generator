# Magnetic controls at fixed geometry: plan written before the calculations

Written on 2026-12-23, before any of the calculations below was run. It fixes the question, the
frameworks, the initial moments, the protocol and the way the results are read, so that the
result cannot shape the way it is evaluated. The inputs are in `runs/magnetic_controls/` and
`runs/budget_control/`; they are written by `scripts/32_magnetic_controls.py --prepare`.

Status on 2026-12-23: prepared, not run. The group decides which tiers are run.

## Question

`scripts/31_review_checks.py` read the magnetic moment of every metal atom of every static run
(`results/checks/spin_state_moments.csv`). Five of the 28 open-shell labels come from a state that
is not the same in all the metal units of the cell ("mixed"), and one selected framework has no
label because its static run from the ferromagnetic start did not converge. Two things are not
known for these six frameworks:

1. Is the mixed state the lowest solution at that geometry, or is it a solution in which the
   self-consistent cycle stopped because of the initial moments that were used?
2. If a lower solution exists, how far is its gap from the label, and does that move the
   framework across 0.5 eV?

The answer matters for two statements of the manuscript: the number of open-shell labels of the
three iterations below 0.5 eV (eight of 13), and the number of frameworks below 0.5 eV in the
completed pool of iteration 2 (10 of 26, of which 3 are in the selected batch). Table S27 of the
Supporting Information already gives the pool comparison under the assumption that the mixed
labels are not hits. The controls replace that assumption by a calculation.

## What was already tried

Moments in muB, metal atoms in POSCAR order. In the cds frameworks the two M2 units are atoms
(1, 2) and (3, 4). Both static runs of a framework use the same geometry.

| Framework (archive folder) | Run | Initial moments of the metals | Final moments | Gap (eV) | Energy (eV) |
|---|---|---|---|---|---|
| Cu2 F4-BDC (`iter1/cds__Cu-N409__short-F4`) | static | 1 1 1 1 | -0.54 +0.54 0.00 0.00 | 0.272 | -473.4093 |
| | static_bs | 2 -2 2 -2 | 0.00 0.00 +0.54 -0.54 | 0.339 (label) | -473.4247 |
| Cu2 N2-ring-BPDC (`pool_completion/cds__Cu-N409__long-Nring2`) | static | 1 1 1 1 | 0 0 0 0 | 0.171 | -710.7408 |
| | static_bs | 2 -2 2 -2 | +0.55 +0.55 -0.53 +0.53 | 0.462 (label) | -711.0395 |
| Cu2 N-ring-BPDC (`iter2/cds__Cu-N409__long-Nring1`) | static | 1 1 1 1 | not converged | no label | |
| | static_bs | 2 -2 2 -2 | -0.53 +0.54 -0.57 -0.57 | 0.623 | -731.7685 |
| Co2 N-ring-BPDC (`pool_completion/cds__Co-N317__long-Nring1`) | static | 3 3 3 3 | +1.19 +2.44 +1.00 +1.00 | 0.026 (label) | -746.6142 |
| | static_bs | 3 -3 3 -3 | +0.25 -1.94 0.00 0.00 | 0.231 | -746.3930 |
| Fe2 BDC (`pool_completion/cds__Fe-N355__short-H`) | static | 4 4 4 4 | +3.50 +3.50 +1.93 +1.93 | 0.165 (label) | -494.1240 |
| | static_bs | 4 -4 4 -4 | not converged | | |
| Co4 bcu F4-BDC (`iter0/bcu__Co-N35__short-F4`) | static | 3 on each of the eight Co | seven Co at 2.52 to 2.57, one at 1.03 | 0.533 (label) | -975.0155 |
| Cu2 BDC (`pool_completion/cds__Cu-N409__short-H`), positive control | static | 1 1 1 1 | +0.56 +0.56 0.00 0.00 | 0.159 | -472.8246 |
| | static_bs | 2 -2 2 -2 | +0.51 -0.51 +0.54 -0.54 | 0.893 (label) | -473.1475 |

Three observations from these archived runs motivate the new initial moments:

- In Cu2 F4-BDC each of the two runs made one unit antiferromagnetic, a different unit in each
  run, and left the other one without moments. A solution with both units antiferromagnetic
  was never reached and never excluded.
- A Cu2 unit without moments costs energy. In Cu2 BDC the solution with one ferromagnetic unit
  and one unit without moments is 0.32 eV above the antiferromagnetic label; in Cu2 N2-ring-BPDC
  the solution without moments is 0.30 eV above the label.
- A start without moments was never used for a Co2 framework, although the non-magnetic
  solution is the label of the other seven Co2 frameworks (reached from the broken symmetry start
  in six of them and from the ferromagnetic start in one). In those six the ferromagnetic start
  gave 1 muB per Co, 0.22 to 0.26 eV above the non-magnetic solution. In Co2 N-ring-BPDC the
  relaxation ended with forces of 0.04 eV/A, and the static run at that geometry has forces of
  0.52 eV/A: the static run reached a state that is not the state in which the structure was
  relaxed.

## Part A: static runs with new initial moments

Seven frameworks, 19 branches (`runs/magnetic_controls/batch.csv`). Each branch is one static run
at the geometry of the label: the `static/POSCAR` of the Zenodo archive, byte for byte. A new
initial moment is one that is not in the table above.

| Tier | Framework | Branch | Initial moments | Reason |
|---|---|---|---|---|
| 1 | Cu2 F4-BDC | `afm_ud_du_m1` | +1 -1 -1 +1 | antiparallel in both units, the other relative orientation of the two units, magnitude 1 (the converged moment is 0.54) |
| | | `afm_ud_ud_m1` | +1 -1 +1 -1 | the earlier pattern with magnitude 1 instead of 2 |
| | | `afm_ud_du_m1_O` | +1 -1 -1 +1, and 0.1 of the same sign on the four O atoms bound to each Cu | part of the spin density of a Cu(II) carboxylate lies on the O atoms |
| 1 | Co4 bcu F4-BDC | `fm_m4` | 4 on each Co | larger high spin start |
| | | `hs_nup24` | 3 on each Co; step 1 with the total moment fixed at 24 muB, step 2 free | 24 muB is the total moment of the three uniform Co4 labels |
| 1 | Cu2 BDC (positive control) | `afm_ud_du_m1`, `afm_ud_ud_m1` | as above | the label of this framework is antiferromagnetic in both units; the new initial moments must give it back |
| 2 | Cu2 N2-ring-BPDC | `afm_ud_du_m1`, `afm_ud_ud_m1`, `afm_ud_du_m1_O` | as for Cu2 F4-BDC | |
| 2 | Co2 N-ring-BPDC | `nm` | 0 on every atom | the non-magnetic solution of the other Co2 frameworks |
| | | `fm_m1` | 1 on each Co | the uniform solution with 1 muB per Co that the ferromagnetic start gave in six other Co2 frameworks |
| | | `afm_ud_ud_m1` | +1 -1 +1 -1 | the earlier pattern with magnitude 1 instead of 3 |
| 3 | Cu2 N-ring-BPDC | `nm`, `afm_ud_du_m1`, `afm_ud_ud_m1`, `afm_ud_du_m1_O` | as above | `nm` gives the reference that the ferromagnetic start reaches in other Cu2 frameworks |
| 3 | Fe2 BDC | `fm_m5` | 5 on each Fe | larger high spin start |
| | | `hs_nup16` | 4 on each Fe; step 1 with the total moment fixed at 16 muB, step 2 free | 16 muB is the total moment of the six uniform Fe2 labels |

Tier 1 holds the two labels of the three iterations that can change the count of eight below
0.5 eV, and the positive control. Tier 2 holds the two other mixed labels of the pool that are
below 0.5 eV. Tier 3 holds the framework without a label and Fe2 BDC. For Fe2 BDC a control at
fixed geometry is weak: the two Fe2 units of the relaxed structure have different Fe-Fe distances
(2.38 and 2.16 A), so the relaxation itself ended with two unlike units, and a uniform state at
this geometry says little about a structure relaxed in that state. It is included for
completeness and is the first to be dropped if the budget is short.

### Protocol

- The INCAR of a branch is the INCAR of the static run of that framework in the archive, with
  these differences and no other: `MAGMOM` (the new initial moments), `ISYM = 0`, `ISTART = 0`,
  `ICHARG = 2`, and the `SYSTEM` line. `ISYM = 0` was already used in the broken symmetry runs of
  the study; the structures have no symmetry operation besides the identity and the number of
  k-points is the same with and without it. All other settings are unchanged: PBE-D3(BJ), 520 eV,
  `EDIFF = 1E-6`, `NELM = 300`, `LASPH`, `LMAXMIX = 4`, `LORBIT = 11`; for Cu `ALGO = Normal` and
  `ISMEAR = -5`; for Fe and Co `ALGO = All`, `ISMEAR = 0`, `SIGMA = 0.01`. KPOINTS is the file of
  the archive. No WAVECAR or CHGCAR of an earlier run is used.
- The two branches with a fixed total moment run in two steps. Step 1 has `NUPDOWN` and writes
  its density (`LCHARG = .TRUE.`). Step 2 starts from that density (`ICHARG = 1`) with no
  `NUPDOWN`. Only step 2 is a solution; step 1 is reported as a diagnostic. If step 1 does not
  finish, step 2 is not run.
- POTCAR files are built on the cluster from the same PAW library and the same mapping as before
  (`make_potcar.sh`: Cu_pv, Fe_pv, Co, C, H, N, O, F of potpaw_PBE.52). They are not copied to the
  repository, to Zenodo or to the PC.
- VASP 6.3.2 on Grace, 48 cores, one job per branch. The archived runs of Cu2 F4-BDC, Co4 F4-BDC
  and Cu2 N-ring-BPDC were made on FASTER with 64 cores and the same VASP version; the other four
  frameworks on Grace. Energies of the two clusters are compared directly (see rule 2).
- No relaxation. The largest force at each solution is reported. A control solution is a
  solution at the geometry of the label, as the broken symmetry solutions of the study are.

### Rules fixed in advance

1. **The labels of the study do not change.** `data/dft/dft_results.csv`,
   `data/dft/pool_completion_results.csv` and every table and figure built from them stay as they
   are. The results of the controls go to `data/dft/magnetic_controls.csv` and
   `results/magnetic_controls/`, and are reported next to the archived labels, not in their place.
2. **Control solution.** For each framework it is the lowest converged solution among the
   archived ones and the new ones. A new solution replaces the archived one only if it is lower by
   more than 0.001 eV per cell, the rule of `scripts/08_parse_dft.py`. A solution with a moment
   above 0.3 muB on an atom that is not a metal is not a label, as in the study. If the lowest
   new solution of a framework whose archived runs were made on FASTER is a different state and
   lies within 0.005 eV of the archived label, the archived input of the label is first repeated
   on Grace, so that the two energies come from the same cluster; that run is recorded in
   "Deviations" before it is made.
3. **One attempt per branch.** A branch that reaches `NELM = 300` without converging is reported as
   not converged and gives no solution. Mixing parameters, algorithm and smearing are not changed
   to make it converge. A branch stopped by the walltime or by a node failure is run once more
   with the same inputs; both attempts count in the budget and the repetition is recorded.
4. **No initial moments are added after the results are seen.** If the group wants one more, it
   is written in the section "Deviations" below, with date and reason, before it is run. The
   number of hits is not a reason.
5. **Positive control.** It passes if at least one of the two branches of Cu2 BDC converges to
   the state that is antiferromagnetic in both units, with a gap within 0.02 eV of the label
   (0.893 eV) and an energy within 0.005 eV of it. If it does not pass, the new initial moments
   are not shown to work, and the Cu results are reported as inconclusive.
6. **Both counts are reported, whatever the result**: with the archived labels and with the
   control solutions, for (a) the open-shell labels of the three iterations below 0.5 eV and
   below 1 eV, and (b) the pool of iteration 2 (frameworks below 0.5 eV in the pool and in the
   selected batch, expectation of a random batch, probability that a random batch does at least
   as well). The prospective comparison of the manuscript stays the one with the archived labels,
   as fixed in `docs/POOL_COMPLETION_PLAN.md`; the control is a sensitivity analysis.
7. **Cu2 N-ring-BPDC keeps "no label"** in the record of iteration 2. If the controls give a
   converged solution, the pool comparison is also given with that solution as its label, as a
   third row.
8. **Budget: 3,000 core-hours.** Estimate from the archived static runs of the same frameworks:
   about 330 (tier 1), 780 (tier 2) and 1,120 (tier 3), 2,230 in total. Walltime requested if every
   job used all of it: 5,520. Tiers are submitted in order. If the budget is reached, the branches
   not started are reported as not run.
9. **Reading of the outcomes.** If the control solution of a framework is uniform and lower than
   its mixed label, the label is reported as a solution in which the self-consistent cycle had
   stopped, with both gaps. If no new branch is lower, the mixed state stays as the lowest
   solution found at that geometry, and the text says that five initial moments were tried. If
   the new branches do not converge, the framework is reported as not settled.

### Expectations recorded before the calculations

They come from the archived values only and are written here so that they can be compared with
the results.

| Framework | Expected control solution | Expected gap (eV) | Effect on the counts if it holds |
|---|---|---|---|
| Cu2 F4-BDC | antiferromagnetic in both units, 0.1 to 0.3 eV below the label | 0.69 to 0.90, the range of the five uniform Cu2 labels | leaves the set below 0.5 eV |
| Co4 bcu F4-BDC | all eight Co high spin, 24 muB | 0.33 to 0.38, the range of the three uniform Co4 labels | enters the set below 0.5 eV |
| Cu2 BDC | the label, within 0.005 eV | 0.893 | none |
| Cu2 N2-ring-BPDC | antiferromagnetic in both units, less than 0.1 eV below the label | 0.69 to 0.90 | pool: 10 to 9 below 0.5 eV |
| Co2 N-ring-BPDC | non-magnetic | 0.64 to 0.76, the range of the seven uniform Co2 labels | pool: one fewer below 0.5 eV |
| Cu2 N-ring-BPDC | antiferromagnetic in both units | 0.69 to 0.90 | none (above 0.5 eV, as the archived broken symmetry solution) |
| Fe2 BDC | no expectation of a uniform state: the two units differ in geometry | | |

If all of these hold, the open-shell labels of the three iterations below 0.5 eV stay eight of
13 with one member exchanged (Cu2 F4-BDC out, Co4 F4-BDC in), and the pool has 8 frameworks below
0.5 eV instead of 10, with 3 in the selected batch (expectation of a random batch 2.46,
probability that a random batch does at least as well 0.48, against 3.08 and 0.69 with the
archived labels). Table S27 of the Supporting Information already brackets the pool comparison
for 7 to 11 frameworks below 0.5 eV (probability 0.17 to 0.69). The conclusion of the prospective
test, that the selected batch did no better than chance, is not expected to change. The controls
would change how the five mixed labels are described.

### Files

| File | Content |
|---|---|
| `runs/magnetic_controls/batch.csv` | the 19 branches: framework, tier, initial moments, walltime, estimate |
| `runs/magnetic_controls/<framework>/<branch>/` | POSCAR, INCAR, KPOINTS, POTCAR.spec, walltime; INCAR.step1 for the two-step branches |
| `runs/magnetic_controls/README.txt` | commands for Grace |
| `data/dft/magnetic_controls.csv` | one row per branch after `--parse`: convergence, energy, gap, moments, state, largest force, core-hours |
| `results/magnetic_controls/branches.csv` | archived and new solutions of each framework, energy relative to the label |
| `results/magnetic_controls/summary.csv` | label and control solution of each framework |
| `results/magnetic_controls/counts.json` | the counts of rule 6, the positive control and the core-hours used |

## Part B: the second walltime period of the selected Fe2 framework with NH2-BDC

In iteration 2 the selected Fe2 framework with NH2-BDC had one walltime period of 12 h (235 ionic
steps, largest force 0.233 eV/A at the end) and was not restarted, so it has no label. The 18
frameworks of the pool completion were allowed two periods, and six of them used the second one.
`docs/POOL_COMPLETION_PLAN.md` already reports the pool comparison with one period for every
framework. Part B does the opposite: it gives this framework its second period.

- Folder `runs/budget_control/cds__Fe-N355__short-NH2`. The relaxation continues from the last
  geometry of iteration 2 (`relax/CONTCAR` of the Zenodo archive) with the INCAR, KPOINTS and job
  script of iteration 2, on Grace with 48 cores. One period of 12 h for the relaxation. The static
  and broken symmetry static runs may need one more job; they do not relax the geometry.
- Stopping rule of `docs/POOL_COMPLETION_PLAN.md`: if the force criterion is not met at the end of
  the period, the relaxation may be closed by hand only with a largest force of at most
  0.25 eV/A and a gap stable to within 0.05 eV over the last 50 ionic steps. Otherwise the
  framework stays without a label.
- Parsed with `scripts/08_parse_dft.py` and the same acceptance rules, into
  `data/dft/budget_control_results.csv` (`scripts/32_magnetic_controls.py --parse-budget`).
  `data/dft/dft_results.csv` keeps the record of iteration 2: one period, no label.
- Reported as one more row of the sensitivity table of the pool: if the framework gets a label,
  the pool comparison is repeated with it (the framework is one of the 8 of the selected batch).
  Estimate 600 to 700 core-hours, not part of the budget of Part A.
- This is an independent test of the walltime asymmetry. It is run only if the group asks for it.

## What is not done

No hybrid functional and no Hubbard U: they answer another question (how the gaps depend on the
functional) and would change the level of theory of the labels. No relaxation in a different
spin state. No calculation for frameworks whose label is a uniform state.

## Deviations

None on 2026-12-23. Anything that departs from this plan is added here with its date and reason
before it is done.
