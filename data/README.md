# Data files

## `pormake_audit/`
| file | content |
|---|---|
| `nodes.csv` | every PORMAKE node: metals, connection number, number of carboxylates, extra O/OH/H2O, anionic charge, implied mean metal oxidation state |
| `edges.csv` | every PORMAKE edge: composition, whether it carries carboxylate groups, angle between connection vectors |

## `catalogue/`
| file | content |
|---|---|
| `catalogue.csv` | all 168 enumerated candidates with design metadata and QC results (`passed`, `qc_reasons`) |
| `passed.csv` | the 131 QC-passed candidates |
| `cifs/` | CIFs of the QC-passed candidates (PORMAKE output, P1) |
| `zeopp.csv` | Zeo++ LCD/PLD (Å), cell volume (Å^3), density (g cm^-3) |

Naming: `<topology>__<metal>-<node_id>__<length>-<substituent>`, e.g.
`pcu__Zn-N16__short-H` = Zn4O(BDC)3 (MOF-5) in pcu.

Key columns: `node_family`, `node_id`, `metal`, `metal_ox_state`, `open_shell`,
`linker_label`, `edge_id`, `linker_family` (BDC/BPDC), `substituent`,
`node_rmsd_A`, `min_distance`, `n_overlaps`, `n_nonbonded_contacts`,
`n_components`, `composition_ok`.

## `al/iter<k>/`
| file | content |
|---|---|
| `predictions.csv` | surrogate mean `mu`, `sigma_tree` (spread over all trees), `sigma_seed` (spread of the 5 member means), OOD flag and reasons |
| `acquisition_ranking.csv` | pool ranked by acquisition score |
| `selected_batch.csv` | candidates sent to DFT in iteration k |
| `selection_rules.json` | the settings the batch was selected with: batch size, caps per net, metal and substituent, forced candidates, eligibility rules, and the number of labels per net at that time. For iteration 0 the file was written afterwards (see its note) |
| `model_info.json` | training-set size, seeds, hyperparameters, package versions |
| `training_labels.csv` (iterations 1 to 3) | the labels each model was trained with (6, 11 and 18), always the archived ones |

## `dft/`
`dft_results.csv`: one row per DFT run with PBE gap (eV), VBM/CBM, convergence flags
(`relax_converged_ionic`, `relax_converged_electronic`, `static_converged_electronic`),
final-structure QC, magnetisation summary (`mag_*`), `label_ok` and `label_reasons`.
Only rows with `label_ok == True` are used to retrain the surrogate.

| file | content | role |
|---|---|---|
| `dft_results.csv` | the 27 frameworks of the three iterations: 18 labels. The runs from other initial moments are rows of their own (`__afm`, `__afm2`, `__afmbs`; `label_ok` False); when one of them is the lowest solution, its gap is the gap in the row of the framework, and `spin_solution` names it | labels of the study |
| `spin_solutions.csv` | every converged or unconverged static solution of the frameworks that had more than one initial magnetic configuration, by `name` and `start` | which solution gave each label |
| `compute_log.csv` | SLURM accounting of the three iterations (24,604 core-hours) | cost |
| `pool_completion_results.csv`, `pool_completion_spin_solutions.csv` | the 18 frameworks of the iteration-2 pool that were not selected, computed in December 2026 (`docs/POOL_COMPLETION_PLAN.md`): 18 labels | labels of the prospective comparison; not used to select any batch |
| `pool_completion_compute_log.csv` | SLURM accounting of the completion (13,400 core-hours) | cost |
| `magnetic_controls.csv` | static runs at fixed geometry from other initial moments: 19 branches planned for seven frameworks, one row per branch and cluster; the 13 branches of five frameworks were run, on each of two clusters (`status`; `docs/MAGNETIC_CONTROLS_PLAN.md`) | **sensitivity analysis; changes no label** |
| `magnetic_controls_compute_log.csv` | SLURM accounting of the 26 control jobs (1,910 core-hours) | cost |

The archived labels stay the labels: no file of `al/`, no model and no table of the labels reads
`magnetic_controls.csv`. The control solutions enter only `results/magnetic_controls/` and
Tables S31 to S33, where they are given next to the archived values. The same framework never
appears in both label files (18 + 18 labels, no name in common).

`static_fmax` in `dft_results.csv` and `pool_completion_results.csv` is the largest force at the
end of the static run in `static/`, the ferromagnetic start. It is a check of the relaxation and
does not follow the spin solution that gave the label: for a label taken from the broken
symmetry run (`spin_solution` = `afmbs-start`) the force at the labelled solution is in the
OUTCAR of `static_bs/` in the raw outputs (`run_folder` in `scripts/31_review_checks.py` gives
the folder of each solution). `results/checks/spin_state_moments.csv` gives that force for every
static run of the open-shell frameworks (`fmax_eV_A`); for the runs from the ferromagnetic start
it equals `static_fmax`.

## `al/pool_completion/`
`predictions_before_dft.csv`: the predictions recorded on 2026-12-16, before the completion of
the pool, for its 18 frameworks: model of iteration 2 (`mu_iter2`), QMOF median gap of the metal,
GFN1-xTB at the pre-relaxed geometry, and the chemistry rule.

## `xtb/`
| file | content |
|---|---|
| `qmof_validation_subset.csv` | the 2,000 QMOF structures of the GFN1-xTB benchmark, with their PBE gap and the stratum (`tier`) they were drawn from |
| `selection_report.txt` | how the sample was drawn |
| `original_cluster_xtb_results.csv` | the first xTB screen, with the unit cell treated as a finite cluster |

The sample is **stratified by PBE band gap; it is not a random sample of QMOF**. From the
18,284 QMOF structures without lanthanides, actinides, elements heavier than Rn or
Tc, Po, At and Rn, three strata were filled at random (seed 42): 800 structures with a gap of at
most 0.5 eV, 800 between 0.5 and 1.5 eV, and 400 above 1.5 eV. Low gaps are therefore much more
frequent than in QMOF (40 % of the sample is below 0.5 eV, against 8 % of QMOF), and statistics
over the whole sample, such as a mean absolute error or the share of gaps below a threshold, do
not apply to QMOF as a whole. `results/checks/xtb_sample.csv` gives the composition.

