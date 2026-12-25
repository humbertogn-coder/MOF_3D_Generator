# Magnetic controls at fixed geometry: plan written before the calculations

Written on 2026-12-23, before any of the calculations below was run. It fixes the question, the
frameworks, the initial moments, the protocol and the way the results are read, so that the
result cannot shape the way it is evaluated. The inputs are in `runs/magnetic_controls/` and
`runs/budget_control/`; they are written by `scripts/32_magnetic_controls.py --prepare`.

Status on 2026-12-23: prepared, not run. The group decides which tiers are run.

Status on 2026-12-24 (morning): tiers 1 and 2 submitted on Grace on 2026-12-23 (see "Record of
the runs"); one deviation recorded before it was made (see "Deviations").

Status on 2026-12-24 (afternoon): the 13 runs of tiers 1 and 2 on FASTER are finished and analysed
(see "Results on FASTER"). The replicates on Grace are not finished; the numbers of this file are
those of FASTER alone until they are.

Status on 2026-12-24 (evening): the 13 replicates on Grace are finished and analysed (see "Results
on Grace and comparison of the replicates"). Tiers 1 and 2 are complete on both clusters. Tier 3
and Part B were not run.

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
| `results/magnetic_controls/replicates.csv` | branches run on two clusters (deviation 1): state and gap on each, and the energy difference |
| `results/magnetic_controls/counts.json` | the counts of rule 6, the positive control, the replicates and the core-hours used |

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

## Record of the runs

Times are those of the cluster (Central time), from `squeue`.

- 2026-12-23, before the tiers: one job on Grace as a test of the scripts, the branch
  `afm_ud_ud_m1` of the positive control (Cu2 BDC). Seen before anything else was submitted:
  finished, converged in 43 steps, energy -473.14755 eV (label -473.147548 eV), Cu moments
  +0.514 -0.514 +0.543 -0.543, total moment 0. The gap was not read at that time.
- 2026-12-23, 16:56: tiers 1 and 2 submitted on Grace in one go (12 jobs; the test branch was
  already done), so tier 2 was not decided after seeing tier 1. Tier 3 was not submitted.
- 2026-12-24: the four jobs of 2 h (Cu2 F4-BDC, three branches; Cu2 BDC, `afm_ud_du_m1`) had left
  the queue. Their outputs had not been copied from the cluster or analysed. The other eight
  jobs (6 to 10 h requested) were pending with reason "Priority", with estimated starts between
  01:03 and 11:07 on 2026-12-25. A reservation named `node_updates` was active from
  2026-12-23 20:00 to 2027-01-02 08:00; the number of nodes it holds was not read.

## Deviations

Anything that departs from this plan is added here with its date and reason before it is done.

### 1. Tiers 1 and 2 are also run on FASTER, as replicates (written on 2026-12-24)

Written before any job was submitted on FASTER. Results known at this time: the test branch of
the record above, and nothing else. (Confirmed by C. H. Guerrero Navarro on 2026-12-24: the four short jobs of
Grace had finished on 2026-12-23, and neither their status nor their outputs had been looked at
when this deviation was written; they were first collected and read on 2026-12-24 at 14:10.)

Reason. The jobs of more than 2 h wait in the queue of Grace while a reservation for node
updates is active. FASTER is the cluster on which iterations 1 and 2 and part of iteration 0
were run, and the archived labels of two of the frameworks of tier 1 (Cu2 F4-BDC and Co4 F4-BDC)
were computed there, so a run on FASTER also gives, for these two, a comparison of energies
inside one cluster.

What is done. The 13 branches of tiers 1 and 2 are run a second time on FASTER, with the same
files byte for byte (POSCAR, INCAR, KPOINTS, and POTCAR built from the same library) and the same
VASP version, on 64 cores instead of 48. The jobs on Grace are not cancelled. The scratch file
system is shared by the two clusters, so the runs of FASTER are made in a separate copy of the
folder (`magnetic_controls_faster`); two jobs never write in the same folder.

Rules, fixed now:

1. A run on FASTER is a replicate of the branch, not a second attempt to make it converge.
   Rule 3 (one attempt, `NELM = 300`, no change of settings) holds on each cluster.
2. Every run of every branch on both clusters is reported: convergence, state, energy, gap
   (`results/magnetic_controls/branches.csv` and `replicates.csv`). None is left out.
3. Rule 2 is applied to all converged solutions of both clusters: the control solution of a
   framework is the lowest one, and it replaces the archived label only if it is lower by more
   than 0.001 eV. If the two replicates of a branch reach different solutions, both are
   solutions at that geometry, and the fact is reported: it shows that the result of the
   self-consistent cycle depends on the run.
4. Where the two replicates of a branch reach the same solution (same state, metal moments
   within 0.1 muB, gap within 0.02 eV), their energy difference is the offset between the
   clusters. If the largest offset is above 0.001 eV, a change of control solution that rests on
   a comparison between the two clusters within that offset is reported as not settled.
5. The positive control (rule 5) is evaluated on each cluster. The Cu results of a cluster where
   it fails are reported as inconclusive.
6. The budget stays at 3,000 core-hours, counting both clusters. The estimate for tiers 1 and 2
   on both clusters is 2,220 core-hours. Tier 3 (1,120) does not fit and is not run: Cu2
   N-ring-BPDC and Fe2 BDC are reported as not tested.
7. The conditional repetition of rule 2 (archived input repeated on Grace) is not needed for
   Cu2 F4-BDC and Co4 F4-BDC, which now have runs on the cluster of their archived label.

## Results on FASTER (written on 2026-12-24; the replicates on Grace are pending)

Record. Deviation 1 was committed at 02:44:45 on 2026-12-24 (commit `3cadf19`) and pushed to the
public repository at 02:50:12 (time of the push in the reflog of the clone that made it). The
POTCAR files were then built on Grace in a separate copy of the folder, and the 13 branches of
tiers 1 and 2 were submitted on FASTER between 02:52:07 and 02:52:32 (jobs 3340903 to 3340915,
`data/dft/magnetic_controls_compute_log.csv`, from `sacct`). The deviation was public two minutes
before the first job. All jobs started within seconds and completed; 873 core-hours charged (871
from the OUTCAR files). The plan itself had been pushed at 16:20:37 on 2026-12-23, before any job
of the controls (commit `8d4bff5`; tiers 1 and 2 on Grace at 16:56). The eight long jobs on Grace
were still in its queue when this was written.

Checks, made by `scripts/33_magnetic_controls_checks.py` without the parser
(`results/magnetic_controls/checks/runs_FASTER.csv`):

- In all 13 runs the INCAR, POSCAR and KPOINTS are the prepared files byte for byte, and the
  POTCAR titles and SHA256 sums printed by VASP are those of the archived run of the label.
- VASP 6.3.2, build of 31 October 2022, 64 cores: the build of the archived runs on FASTER. The
  archived runs on Grace used a build of 19 March 2025 of the same version.
- Every parameter printed in the OUTCAR equals that of the archived run, except `ISYM`, `ISTART`
  and `ICHARG` (planned) and two that follow from them. `NBANDS` of Co2 N-ring-BPDC is 248 or 256
  instead of 258: VASP sets it from the initial moments and the number of cores (194 bands are
  occupied per spin). `NELMDL` is printed as 0 in the archived run of Co4 F4-BDC and as -5 in the
  new ones; in both, the first five steps keep the initial density, as the OSZICAR files show.
- 12 of the 13 runs converged. `afm_ud_du_m1` of Cu2 N2-ring-BPDC reached `NELM = 300` and is
  reported as not converged (rule 3); it was not repeated.
- The gap read directly from EIGENVAL equals the gap of the parser in all 13 runs, and the two
  occupation conventions (1e-8 and 0.5) give the same gap: none of the new solutions has
  fractionally occupied states.
- In `hs_nup24` step 1 converged with the total moment fixed at 24 muB, and step 2 read its density
  and converged without the constraint to the same solution.

Solutions (`results/magnetic_controls/branches.csv`). Energies in eV per cell relative to the
archived label; gaps as the parser gives them (four decimals); moments in muB; forces in eV/A.

| Framework | Run | Converged | Energy - label | Gap (eV) | Metal moments | State | Largest force |
|---|---|---|---|---|---|---|---|
| Cu2 F4-BDC | label (archive, FASTER) | yes | 0 | 0.3390 | 0 0 +0.54 -0.54 | mixed | 0.10 |
| | `afm_ud_du_m1` | yes | 0.0000 | 0.3390 | 0 0 -0.54 +0.54 | mixed, the state of the label | 0.10 |
| | `afm_ud_du_m1_O` | yes | 0.0000 | 0.3390 | 0 0 -0.54 +0.54 | mixed, the state of the label | 0.10 |
| | `afm_ud_ud_m1` | yes | **-0.2234** | **0.8855** | +0.54 -0.54 +0.54 -0.54 | antiferromagnetic in both units | 0.16 |
| Co4 bcu F4-BDC | label (archive, FASTER) | yes | 0 | 0.5334 | seven Co at 2.5, one at 1.03 (22 in all) | mixed | 0.13 |
| | `fm_m4` | yes | +0.4261 | 0.2299 | eight Co at 2.52 to 2.57 (24) | high spin | 1.51 (O76) |
| | `hs_nup24` | yes | +0.4261 | 0.2300 | the same | high spin | 1.51 (O76) |
| Cu2 BDC (positive control) | label (archive, Grace) | yes | 0 | 0.8934 | +0.51 -0.51 +0.54 -0.54 | antiferromagnetic | 0.24 |
| | `afm_ud_ud_m1` | yes | +0.000003 | 0.8934 | +0.51 -0.51 +0.54 -0.54 | antiferromagnetic | 0.24 |
| | `afm_ud_du_m1` | yes | -0.000014 | 0.8930 | +0.51 -0.51 -0.54 +0.54 | antiferromagnetic | 0.24 |
| Cu2 N2-ring-BPDC | label (archive, Grace) | yes | 0 | 0.4620 | +0.55 +0.55 -0.53 +0.53 | mixed | 0.44 |
| | `afm_ud_du_m1` | **no** (300 steps) | | | | not a solution | |
| | `afm_ud_ud_m1` | yes | +0.0089 | 0.5219 | +0.51 -0.51 -0.57 -0.57 | mixed (the units exchanged) | 0.43 |
| | `afm_ud_du_m1_O` | yes | **-0.0863** | **0.7880** | -0.51 +0.51 -0.53 +0.53 | antiferromagnetic in both units | 0.27 |
| Co2 N-ring-BPDC | label (archive, Grace) | yes | 0 | 0.0260 | +1.19 +2.44 +1.00 +1.00 | mixed | 0.52 |
| | `nm` | yes | -0.2272 | 0.6946 | all below 0.01 | non-magnetic | 1.27 (O93) |
| | `fm_m1` | yes | -0.2272 | 0.6969 | all below 0.01 | non-magnetic | 1.27 (O93) |
| | `afm_ud_ud_m1` | yes | **-0.2274** | **0.6957** | all below 0.01 | non-magnetic | 1.27 (O93) |

Reading with the rules of the plan:

- **Positive control: passed on FASTER.** Both new initial moments give back the label of Cu2 BDC.
  The energy of the same state differs by 0.000003 eV between the archived run on Grace and the
  new run on FASTER (different builds and core counts), and the two relative orientations of the
  Cu2 units differ by 0.00002 eV: the units are not coupled.
- **Cu2 F4-BDC: the label is not the lowest solution.** A solution that is antiferromagnetic in
  both units lies 0.223 eV below it, with a gap of 0.89 eV. Two of the three new initial moments
  gave back the mixed state of the label, to 0.000001 eV. Expectation (0.1 to 0.3 eV below, gap
  0.69 to 0.90 eV): met.
- **Cu2 N2-ring-BPDC: the label is not the lowest solution.** The solution that is
  antiferromagnetic in both units lies 0.086 eV below it, with a gap of 0.79 eV. It was reached
  from one of three initial moments. Expectation (less than 0.1 eV below, 0.69 to 0.90 eV): met.
- **Co2 N-ring-BPDC: the label is not the lowest solution.** The non-magnetic solution lies
  0.227 eV below it, with a gap of 0.70 eV; all three initial moments reached it (the three
  energies agree within 0.0002 eV and the gaps within 0.003 eV). Expectation (non-magnetic, 0.64
  to 0.76 eV): met.
- **Co4 bcu F4-BDC: the label stays.** A solution with all eight Co high spin exists at this
  geometry, but it lies 0.426 eV above the label, and its gap is 0.23 eV. Expectation (uniform
  high spin as the control solution, 0.33 to 0.38 eV): not met.
- With these three control solutions, every Cu2 cds framework whose lowest known solution is
  antiferromagnetic in both units has a gap between 0.69 and 0.90 eV (seven frameworks), and all
  eight Co2 cds frameworks are non-magnetic with gaps between 0.64 and 0.76 eV. The band edges of
  the control solutions have the character of their families
  (`results/magnetic_controls/checks/band_edges_FASTER.csv`): Cu d and carboxylate O for Cu2
  F4-BDC (as in Cu2 BDC), Co d at both edges for Co2 N-ring-BPDC; in Cu2 N2-ring-BPDC the valence
  band edge is mostly on the linker (0.53 of the weight).

Counts (rule 6; `results/magnetic_controls/counts.json`):

| | Archived labels | With the control solutions |
|---|---|---|
| Open-shell labels of the three iterations below 0.5 eV | 8 of 13 | 7 of 13 |
| Open-shell labels of the three iterations below 1 eV | 13 of 13 | 13 of 13 |
| Pool of iteration 2: frameworks below 0.5 eV | 10 of 26 | 8 of 26 |
| of them in the selected batch of 8 | 3 | 3 |
| expected in a random batch of 8 | 3.08 | 2.46 |
| probability that a random batch does at least as well | 0.69 | 0.48 |

The selected batch does no better than chance in either case. The change is in the description
of three labels: they are solutions in which the self-consistent cycle had stopped, 0.09 to
0.23 eV above a uniform solution of the same geometry.

Limits of these results:

- They are solutions at the geometry of the label. In Co2 N-ring-BPDC that geometry has one Co
  atom with longer Co-O bonds (2.00 A against 1.89 A for the other three,
  `checks/metal_oxygen_distances_label_geometries.csv`), the atom that carries 2.44 muB in the
  label. In the non-magnetic solution the four O atoms bound to it carry forces of 1.2 to
  1.3 eV/A. A relaxation in the non-magnetic state would lower its energy further and may change
  its gap. The other seven Co2 labels are also non-magnetic solutions at geometries relaxed from
  the ferromagnetic start, with forces of 0.46 to 0.66 eV/A on the Co atoms.
- In Co4 F4-BDC the geometry of the label has one Co atom with shorter Co-O bonds (1.90 A against
  1.98 to 2.03 A), the low spin one. The high spin solution carries forces of up to 1.5 eV/A on
  the O atoms bound to it. The control shows that the label is the lowest solution at its
  geometry; it cannot show what a structure relaxed with all Co high spin would give.
- The control solution of Cu2 N2-ring-BPDC was reached from one initial moment of three; the
  replicates on Grace will show whether it is reached again.
- Tier 3 was not run: Cu2 N-ring-BPDC and Fe2 BDC are not tested.

Not fixed in the plan, added after these results and reported as such
(`results/magnetic_controls/error_sensitivity.csv`): the errors of the predictions recorded before
the DFT, against the archived labels and against the control solutions. For the 13 open-shell
labels of the three iterations the mean absolute error of the model is 0.233 and 0.235 eV, and
that of the QMOF median of the metal 0.302 and 0.263 eV. For the 18 labels of the completed pool
the model gives 0.370 and 0.323 eV, the median 0.377 and 0.344 eV, and the chemistry rule 0.259
and 0.212 eV.

## Results on Grace and comparison of the replicates (written on 2026-12-24, evening)

Record (`data/dft/magnetic_controls_compute_log.csv`, from `sacct`). The test job was submitted on
Grace at 16:23:53 on 2026-12-23, three minutes after the plan was pushed. Tiers 1 and 2 were
submitted between 16:56:18 and 16:56:43. The four jobs of 2 h started at once and ended by 17:15.
The eight long jobs started between 08:02 and 08:42 on 2026-12-24 and ended by 12:13, with the
inputs submitted the day before. Their outputs were collected for the first time at 14:10 on
2026-12-24, after the results of FASTER had been analysed and committed (13:46). All 13 jobs
completed: 1,037 core-hours on Grace, 1,910 on both clusters, of a budget of 3,000.

Checks (`results/magnetic_controls/checks/runs_Grace.csv`): the same as for FASTER, with the same
outcome. Inputs are the prepared files; POTCAR titles and SHA256 sums as archived; VASP 6.3.2,
build of 19 March 2025, 48 cores; printed parameters as archived except the planned ones, the
printed `NELMDL` of Co4 F4-BDC and `NBANDS`, which follows from the number of cores (246 instead
of 248 for Cu2 F4-BDC, 462 instead of 464 for Co4 F4-BDC, 252 instead of 258 for Co2 N-ring-BPDC).
All 13 runs converged. The gap from EIGENVAL equals the gap of the parser in all of them, and no
solution has fractionally occupied states.

The same branch on the two clusters (`results/magnetic_controls/replicates.csv`). Energy in eV
relative to the archived label, gap in eV.

| Framework | Branch | FASTER, 64 cores | Grace, 48 cores | Same solution |
|---|---|---|---|---|
| Cu2 F4-BDC | `afm_ud_du_m1` | mixed (label state), 0.0000, 0.3390 | antiferromagnetic, -0.2229, 0.8807 | **no** |
| | `afm_ud_ud_m1` | antiferromagnetic, -0.2234, 0.8855 | mixed (label state), 0.0000, 0.3390 | **no** |
| | `afm_ud_du_m1_O` | mixed (label state), 0.0000, 0.3390 | mixed (label state), 0.0000, 0.3390 | yes |
| Co4 bcu F4-BDC | `fm_m4` | high spin, +0.4261, 0.2299 | high spin, +0.4261, 0.2298 | yes |
| | `hs_nup24` | high spin, +0.4261, 0.2300 | high spin, +0.4261, 0.2298 | yes |
| Cu2 BDC | `afm_ud_du_m1` | antiferromagnetic (label), 0.0000, 0.8930 | no moments, +0.4277, 0.1852 | **no** |
| | `afm_ud_ud_m1` | antiferromagnetic (label), 0.0000, 0.8934 | antiferromagnetic (label), 0.0000, 0.8934 | yes |
| Cu2 N2-ring-BPDC | `afm_ud_du_m1` | not converged | antiferromagnetic, -0.0863, 0.7882 | not comparable |
| | `afm_ud_ud_m1` | mixed, +0.0089, 0.5219 | antiferromagnetic, -0.0863, 0.7880 | **no** |
| | `afm_ud_du_m1_O` | antiferromagnetic, -0.0863, 0.7880 | mixed, +0.0087, 0.5154 | **no** |
| Co2 N-ring-BPDC | `nm` | non-magnetic, -0.2272, 0.6946 | non-magnetic, -0.2266, 0.6897 | yes |
| | `fm_m1` | non-magnetic, -0.2272, 0.6969 | ferromagnetic, 1 muB per Co, +0.0308, 0.0859 | **no** |
| | `afm_ud_ud_m1` | non-magnetic, -0.2274, 0.6957 | non-magnetic, -0.2272, 0.6895 | yes |

Reading with the rules of the plan and of deviation 1:

- **The same input does not always give the same solution.** Of the 12 branches that converged on
  both clusters, 6 reached the same solution and 6 a different one; the thirteenth converged on
  one cluster only. The files are identical; the runs differ in the number of cores, and with it
  in the number of bands and their distribution, and in the build of VASP. Which solution a run
  reaches depends on the run and not only on the initial moments (rule 3 of deviation 1).
- **Offset between the clusters.** Where the solution is the same, the energies agree within
  0.00001 eV for the Cu frameworks and for Co4 F4-BDC, and within 0.0006 eV for the non-magnetic
  solution of Co2 N-ring-BPDC, whose five runs spread over 0.0008 eV in energy and 0.007 eV in
  gap. All below the rule of 0.001 eV; the energy differences that decide the control solutions
  are 0.09 to 0.43 eV (rule 4 of deviation 1).
- **Positive control: passed on both clusters** (rule 5). Three of its four runs give back the
  label. The fourth (`afm_ud_du_m1` on Grace) converged to a solution without moments, 0.43 eV
  above the label, with a gap of 0.19 eV: also for the control a start can end in a higher
  solution.
- **Control solutions, both clusters** (`results/magnetic_controls/summary.csv`):
  - Cu2 F4-BDC: antiferromagnetic in both units, 0.223 eV below the label, gap 0.8855 eV
    (`afm_ud_ud_m1` on FASTER, the cluster of the label). Reached in 2 of 6 runs; the other one, with
    the other relative orientation of the units, is 0.0005 eV higher with a gap of 0.8807 eV. Four
    runs gave back the state of the label.
  - Cu2 N2-ring-BPDC: antiferromagnetic in both units, 0.086 eV below the label, gap 0.7880 eV
    (`afm_ud_ud_m1` on Grace, the cluster of the label). Reached in 3 of 5 converged runs, from three
    different initial moments, within 0.00002 eV. Two runs gave mixed states 0.009 eV above the
    label (gaps 0.52 eV).
  - Co2 N-ring-BPDC: non-magnetic, 0.227 eV below the label, gap 0.6957 eV (`afm_ud_ud_m1` on
    FASTER; 0.690 to 0.697 eV over the five runs that reached it). One run gave a ferromagnetic
    solution with 1 muB per Co, 0.031 eV above the label.
  - Co4 bcu F4-BDC: the label stays. All four runs gave the high spin solution, 0.426 eV above it.
- **Counts: as with FASTER alone.** Open-shell labels of the three iterations below 0.5 eV: 8 of 13
  with the archived labels, 7 of 13 with the control solutions. Pool of iteration 2: 10 and 8 of
  26, 3 in the selected batch, expectation 3.08 and 2.46, probability 0.69 and 0.48.
- The limit stated above for Cu2 N2-ring-BPDC (one initial moment of three) is lifted. The other
  limits stay: solutions at the geometry of the label, tier 3 not run.

What the replicates say about the labels of the study. Every open-shell label came from one or
two starts on one cluster, and the lower one was taken. In the three frameworks whose label
changed, 10 of the 17 converged control runs reached the uniform solution and 7 a higher one; in
the positive control, 3 of 4. A label can therefore be a higher solution, and the five mixed
labels were the ones where this was visible. The labels in uniform states were not repeated,
except the positive control. No control found a solution below a uniform label, and the three
control solutions fall in the ranges of the uniform labels of their families.

## Correction of the analysis script (written on 2026-12-24, after the results)

Found in an internal review of the repository at commit `652f89f`. No run, no control solution,
no count and no table of the Supporting Information changes.

- Cu2 N-ring-BPDC has no label, and tier 3 was not run, so no control of it exists. The analysis
  nevertheless marked its archived broken symmetry solution (0.6232 eV, a mixed state that the
  study did not accept as a label) as its "control solution" in `summary.csv` and `branches.csv`,
  and filled the third row of rule 7 in `counts.json` with it. Rule 7 gives that row only "if the
  controls give a converged solution". The numbers of that row were equal to those of the second
  row, because 0.6232 eV is above 0.5 eV, and it was not used in any table or text.
- `scripts/32_magnetic_controls.py` now gives a framework without a label a control solution only
  if a control of it finished and converged. The archived solution stays listed in `branches.csv`
  as an archived solution. In `summary.csv` the framework has `runs_finished` 0 and no control
  solution, and the third row of `counts.json` is empty. For a framework with a label, a control
  must have finished and converged to replace it, as before; all 25 converged controls had
  finished, so nothing else changes. Fe2 BDC, the other framework of tier 3, keeps its label as
  its lowest known solution, with `runs_finished` 0: it was not tested.
