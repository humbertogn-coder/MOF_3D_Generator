# Where every table and figure comes from

Numbering as in the submitted manuscript and Supporting Information (SI). Every table is also
written as a CSV file in `results/tables/` by `scripts/24_paper_tables.py`, which reads the
source files listed here. Paths are relative to the repository root. "raw" marks a step that
needs the raw VASP outputs of the data archive (see "Data availability" in the README); the
tables and figures that are archived here were made from them.

## Tables of the main text

| Table | Content | File in `results/tables/` | Made from | By |
|---|---|---|---|---|
| 1 | The 18 accepted labels | `table_1_labels.csv` | `results/final/table_labels.csv` | `scripts/18_final_tables.py` |
| 2 | Evaluation per iteration | `table_2_al_eval.csv` | `results/final/table_al_evaluation.csv` | `scripts/18_final_tables.py` |
| 3 | Model, QMOF median of the metal and GFN1-xTB errors against the labels | `table_3_xtb.csv` | `results/xtb_candidates/xtb_candidates_summary.csv`, `results/revision/baseline_prospective.csv` | `scripts/16_xtb_candidates.py --summarize`, `scripts/27_revision_analyses.py` |

## Tables of the SI

| Table | Content | File in `results/tables/` | Made from | By |
|---|---|---|---|---|
| S1 | Metal nodes | `table_S01_nodes.csv` | `data/pormake_audit/nodes.csv`, `data/catalogue/catalogue.csv` | `scripts/01_audit_pormake_bbs.py`, `scripts/02_generate_catalogue.py` |
| S2 | Edge building blocks and linkers | `table_S02_linkers.csv` | `data/catalogue/catalogue.csv`, `data/catalogue/passed.csv` | `scripts/02_generate_catalogue.py` |
| S3 | Quality-control criteria and rejections | `table_S03_qc.csv` | `data/catalogue/catalogue.csv` | `scripts/02_generate_catalogue.py` |
| S4 | Composition of the catalogue (0: built and none passed; –: not built) | `table_S04_catalogue.csv` | `data/catalogue/passed.csv`, `data/catalogue/catalogue.csv` | `scripts/02_generate_catalogue.py` |
| S5 | Known frameworks reproduced; QMOF values of the entries that are the same framework | `table_S05_known.csv` | `results/validation_known_mofs.csv`, `results/validation_known_mofs_entries.csv` (the QMOF entries one by one) | `scripts/04_validate_known_mofs.py` (needs `qmof.csv`), `scripts/24_paper_tables.py` |
| S6 | QMOF benchmark, feature set C | `table_S06_benchmark.csv` | `results/benchmark/table_benchmark_feature_set_C.csv` | `scripts/00_qmof_benchmark.py` |
| S7 | Feature sets | `table_S07_feature_sets.csv` | `results/benchmark/benchmark_combined.csv` | `scripts/00_qmof_benchmark.py` |
| S8 | Hyperparameters of the model | `table_S08_hyper.csv` | `data/al/iter0/model_info.json` | `scripts/05_train_predict.py` |
| S9 | Batch selection per iteration | `table_S09_acquisition.csv` | `data/al/iter0/selection_rules.json`, `data/al/iter1/selection_rules.json`, `data/al/iter2/selection_rules.json` | `scripts/06_select_batch.py`; checked by `scripts/23_verify_archive.py` |
| S10 | VASP settings | `table_S10_vasp.csv`, `dft_settings_per_label.csv` | `src/mofal/vasp.py`, the INCAR and KPOINTS files in `runs/`, `hpc/run_relax_static.slrm` | `scripts/07_prepare_vasp.py` |
| S11 | Complete record of the 18 labels | `table_S11_labels_full.csv` | `results/final/table_labels.csv` (QMOF gap: mean of the entries of the same framework, `results/validation_known_mofs_entries.csv`) | `scripts/18_final_tables.py` (from `data/dft/dft_results.csv`: `scripts/08_parse_dft.py`, raw) |
| S12 | Spin solutions of the paddlewheel frameworks | `table_S12_spin.csv` | `results/final/table_spin_solutions.csv` | `scripts/18_final_tables.py` (from `data/dft/spin_solutions.csv`: `scripts/08_parse_dft.py`, raw) |
| S13 | Frameworks computed without a label | `table_S13_excluded.csv` | `results/final/table_excluded.csv` | `scripts/18_final_tables.py` |
| S14 | Robustness to the convergence exceptions | `table_S14_robust.csv` | `results/final/table_labels.csv`, `data/dft/dft_results.csv` | `scripts/24_paper_tables.py` |
| S15 | Band-edge character of the 18 labels | `table_S15_band_edges.csv` | `results/band_edges/band_edge_character.csv` | `scripts/17_band_edge_character.py` (raw) |
| S16 | Computational cost | `table_S16_compute.csv` | `results/final/table_compute.csv`, `data/dft/compute_log.csv` | `scripts/18_final_tables.py` |
| S17 | GFN1-xTB on 2,000 QMOF structures (a sample stratified by PBE gap: `data/xtb/selection_report.txt`) | `table_S17_xtb_qmof.csv` | `results/xtb/xtb_summary.csv` | `scripts/13_xtb_validation.py`, `scripts/14_xtb_analysis.py` |
| S18 | GFN1-xTB gaps of the 18 labels | `table_S18_xtb_cand.csv` | `results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv` | `scripts/16_xtb_candidates.py` |
| S19 | Frontier orbitals of the Zn4O frameworks, xTB against DFT | `table_S19_xtb_edges.csv` | `results/band_edges/xtb_vs_dft_band_edges.csv` (six decimals, so that the table is rounded once; DFT columns from `band_edge_character.csv`, as in Table S15) | `scripts/17_band_edge_character.py` (raw; tblite 0.7.0) |
| S20 | Retrospective benchmark on QMOF | `table_S20_retro.csv` | `results/retro_al/retro_al_headline.csv` (per repeat: `results/retro_al/retro_al_runs.csv`) | `scripts/15_retrospective_al.py` |
| S21 | PBE against HSE06 in QMOF | `table_S21_hse.csv` | `results/qmof_pbe_vs_hse06/by_shell.csv`, `results/qmof_pbe_vs_hse06/by_metal.csv` | `scripts/12_qmof_pbe_vs_hse06.py` |
| S22 | Every framework of the eligible pool of iteration 2 | `table_S22_pool.csv` | `results/pool_completion/pool_outcomes.csv` | `scripts/29_pool_completion.py` |
| S23 | Selected batch against random selection from the pool | `table_S23_pool_vs_random.csv` | `results/pool_completion/pool_summary.json` | `scripts/29_pool_completion.py` |
| S24 | Other selections of 8 from the pool | `table_S24_pool_strategies.csv` | `results/pool_completion/pool_summary.json` (also `cap_sensitivity`) | `scripts/29_pool_completion.py` |
| S25 | Predictions recorded before the pool completion against its labels | `table_S25_pool_predictions.csv` | `results/pool_completion/pool_predictions.csv`, `data/al/pool_completion/predictions_before_dft.csv` | `scripts/29_pool_completion.py` |
| S26 | Batches of 8 from the pool that satisfy the caps of iteration 2 | `table_S26_cap_feasible.csv` | `results/pool_completion/cap_feasible_batches.csv` | `scripts/31_review_checks.py` |
| S27 | Selected batch against random selection under other ways of counting | `table_S27_pool_sensitivity.csv` | `results/pool_completion/pool_sensitivity.csv` | `scripts/31_review_checks.py` |
| S28 | Spin state of every open-shell label, atom by atom | `table_S28_spin_states.csv` | `results/checks/spin_state_moments.csv` | `scripts/31_review_checks.py --raw <raw>` |
| S29 | Model against the QMOF median gap of the metal, by metal | `table_S29_baseline_by_metal.csv` | the labels and the recorded predictions, at full precision; `results/revision/baseline_by_metal.csv` holds the same values with three decimals (the table is rounded once, not from that file) | `scripts/31_review_checks.py` |
| S30 | Band-edge character of the 18 labels of the completed pool | `table_S30_pool_band_edges.csv` | `results/pool_completion/pool_band_edges.csv` | `scripts/31_review_checks.py --raw <raw>` |
| S31 | Magnetic controls: label and lowest solution of each framework | `table_S31_control_solutions.csv` | `results/magnetic_controls/summary.csv`, `branches.csv` | `scripts/32_magnetic_controls.py` |
| S32 | Magnetic controls: every branch on the two clusters | `table_S32_control_runs.csv` | `results/magnetic_controls/branches.csv`, `replicates.csv` | `scripts/32_magnetic_controls.py` |
| S33 | Counts and errors with the archived labels and with the control solutions | `table_S33_control_counts.csv` | `results/magnetic_controls/counts.json`, `error_sensitivity.csv` | `scripts/32_magnetic_controls.py` |
| S34 | Every model of the campaign and the simple estimates on the same 18 later labels | `table_S34_same_set_predictions.csv` | `results/checks/same_set_predictions.csv`, `node_mean_baseline.csv` | `scripts/34_closing_checks.py` |
| S35 | Later labels against the mean of the earlier labels of the same node | `table_S35_node_baseline.csv` | `results/checks/node_mean_baseline.csv` | `scripts/34_closing_checks.py` |
| S36 | Selected batch, random batches and batches allowed by the caps under three ways of counting | `table_S36_cap_feasible_by_treatment.csv` | `results/pool_completion/cap_feasible_batches_by_treatment.csv` | `scripts/34_closing_checks.py` |
| S37 | Largest force at the geometry of the labels, by family | `table_S37_label_forces.csv` | `results/checks/label_forces.csv` | `scripts/34_closing_checks.py` |
| S38 | Band-edge projection with a single occupation threshold | `table_S38_projection_convention.csv` | `results/checks/projection_convention.csv` | `scripts/34_closing_checks.py --raw <raw>` |
| S39 | Dimensionality and metal coordination of the label geometries | `table_S39_label_geometry.csv` | `results/checks/label_geometry_coordination.csv` | `scripts/34_closing_checks.py --raw <raw>` |

## Figures of the main text

| Figure | Content | File in `results/figures/` | By |
|---|---|---|---|
| 1 | Workflow | `fig_workflow.pdf` | `scripts/20_workflow_figure.py`. The figure printed in the manuscript is a redrawn version of this one with the same text; it was not made by the script |
| 2 | Descriptor distributions, catalogue against QMOF | `fig_feature_distributions.pdf` | `scripts/11_make_figures.py --only dist` (needs `qmof.csv`) |
| 3 | Predicted gap by net and metal | `fig_surrogate_topology_metal.pdf` | `scripts/11_make_figures.py --only topology` |
| 4 | Relaxed structures and two collapses | `fig_structures.pdf` | `scripts/22_structure_figures.py` |
| 5 | Gaps of the 18 labels by family | `fig_family_series.pdf` | `scripts/18_final_tables.py` |
| 6 | Band-edge character | `fig_band_edge_character.pdf` | `scripts/17_band_edge_character.py` (raw; `--figure` redraws from the archived table) |
| 7 | Density of states, one framework per family | `fig_dos_representative.pdf` | `scripts/19_dos_figures.py` (raw; curves in `results/band_edges/dos_curves/`) |
| 8 | Prospective parity plot | `fig_al_prospective.pdf` | `scripts/18_final_tables.py` |
| 9 | Retrospective benchmark | `fig_retrospective_al.pdf` | `scripts/15_retrospective_al.py --summarize` |
| 10 | Model and GFN1-xTB against the labels | `fig_xtb_candidates.pdf` | `scripts/16_xtb_candidates.py --summarize` |
| Graphical abstract | | `graphical_abstract.pdf` | `scripts/21_graphical_abstract.py` |

## Figures of the SI

| Figure | Content | File in `results/figures/` | By |
|---|---|---|---|
| S1 | Parity plot on the QMOF hold-out set | `fig_parity_qmof_holdout.pdf` | `scripts/11_make_figures.py --only parity` (needs `qmof.csv`) |
| S2 | SHAP importances | `fig_shap_feature_importance.pdf` | `scripts/11_make_figures.py --only shap` (needs `qmof.csv`) |
| S3 | Predicted gap by metal and linker | `fig_surrogate_heatmap.pdf` | `scripts/11_make_figures.py --only heatmap` |
| S4 | Acquisition landscape of iteration 0 | `fig_acquisition_landscape_iter0.pdf` | `scripts/11_make_figures.py --only acq` |
| S5 | The 18 labelled frameworks | `fig_S_structures_all.pdf` | `scripts/22_structure_figures.py` |
| S6 | Density of states of the 18 labels | `fig_S_dos_all.pdf` | `scripts/19_dos_figures.py` (raw) |
| S7 | Periodic against finite-cluster GFN1-xTB | `fig_xtb_periodic_vs_cluster.pdf` | `scripts/14_xtb_analysis.py` |
| S8 | HSE06 against PBE in QMOF | `fig_qmof_pbe_vs_hse06.pdf` | `scripts/12_qmof_pbe_vs_hse06.py` |

## Numbers quoted in the text

| Number | File |
|---|---|
| Counts of the catalogue, errors by group, core-hours, retrospective hits | `results/tables/numbers_in_text.json` |
| Mean predicted and calculated gaps, largest single errors (model and GFN1-xTB) | `results/checks/error_summary.csv` |
| Core-hours with and without a label, per iteration; core-hours per label | `results/checks/cost_summary.csv` |
| State reached from each initial magnetic configuration | `results/checks/paddlewheel_spin_states.csv` |
| Synthesised and hypothetical QMOF entries in the training and hold-out sets; hold-out error on each | `results/checks/qmof_provenance.csv`, `results/checks/qmof_holdout_by_provenance.csv` |
| Composition of the xTB sample by stratum, against QMOF | `results/checks/xtb_sample.csv` |
| GFN1-xTB against the PBE-D3(BJ) labels at the DFT geometry: MAE 0.14 eV (five Zn₄O labels); MAE 0.52 eV and Spearman −0.45 (13 open-shell labels) | `results/xtb_candidates/xtb_candidates_summary.csv`, `xtb_vs_dft_vs_surrogate.csv`, `results/revision/paired_model_xtb_labels.csv` |
| GFN1-xTB at the pre-relaxed geometry against the prediction μ of the initial model, two predictors and no DFT gap: Spearman 0.59 (33 closed-shell) and 0.16 (23 open-shell), the 56 frameworks of the catalogue of 131 with an xTB gap at that geometry | `results/xtb_candidates/catalogue_xtb_vs_surrogate.csv` (printed by `scripts/16_xtb_candidates.py --summarize`; μ from `data/al/iter0/predictions.csv`) |
| Largest force at a label taken from another start than the ferromagnetic one (13 labels): 0.66 eV Å⁻¹, Co₂ cds with F₄-BDC; the forces of all 54 static runs of open-shell frameworks | `results/checks/review_numbers.json`, `results/checks/spin_state_moments.csv` (`fmax_eV_A`; `scripts/31_review_checks.py --raw <raw>`). `static_fmax` of the label files is the force at the ferromagnetic start |
| Core-hours: 24,604 (three iterations) + 13,400 (completion of the pool) + 1,910 (magnetic controls) = about 39,914 | `data/dft/compute_log.csv`, `data/dft/pool_completion_compute_log.csv`, `data/dft/magnetic_controls_compute_log.csv`; the 1,905.7 of `results/magnetic_controls/counts.json` are the control runs timed from their OUTCAR files, the same stage and not a further cost |
| Open-shell labels below 0.5 eV, archived and with the control solutions: 8 and 7 of the 13 of the three iterations; 15 and 12 of all 28; all 28 below 1 eV either way | `data/dft/dft_results.csv`, `data/dft/pool_completion_results.csv`, `results/magnetic_controls/summary.csv` (`changed`, `control_gap_eV`), `counts.json` |
| Hits of every strategy in each of the 20 repeats | `results/retro_al/retro_al_runs.csv` |

## Completion of the iteration-2 pool (18 new DFT calculations, 2026-12)

Plan written before the calculations, and what happened afterwards: `docs/POOL_COMPLETION_PLAN.md`.

| Content | Files | By |
|---|---|---|
| Parsed labels and spin solutions of the 18 frameworks | `data/dft/pool_completion_results.csv`, `data/dft/pool_completion_spin_solutions.csv` | `scripts/08_parse_dft.py --iteration 3` on the raw outputs |
| SLURM accounting of the completion | `data/dft/pool_completion_compute_log.csv` | `sacct` on Grace |
| Predictions recorded before the calculations | `data/al/pool_completion/predictions_before_dft.csv` | written on 2026-12-16 |
| Outcome of every framework of the pool, hits against random selection with and without the budget cap, strategies, cost, errors of the recorded predictions | `results/pool_completion/pool_outcomes.csv`, `pool_summary.json`, `pool_predictions.csv` | `scripts/29_pool_completion.py` |
| Gaps of the 36 labels with occupation thresholds of 10⁻⁸ (used for the labels) and 0.5 | `results/checks/gap_occupation_convention.csv` | `scripts/30_gap_occupation_check.py --raw <raw>` (needs the Zenodo archives) |
| Metal moments, spin state and largest force of the 54 static runs of open-shell frameworks; five labels are in a state that is not uniform over the cell | `results/checks/spin_state_moments.csv` | `scripts/31_review_checks.py --raw <raw>` (needs the Zenodo archives) |
| Band-edge character of the 18 labels of the completed pool | `results/pool_completion/pool_band_edges.csv` | `scripts/31_review_checks.py --raw <raw>` |
| Batches allowed by the caps, other ways of counting the comparison with random selection, gap ranges per family over the 36 labels, numbers quoted in the text | `results/pool_completion/cap_feasible_batches.csv`, `results/pool_completion/pool_sensitivity.csv`, `results/checks/family_gap_ranges_all_labels.csv`, `results/checks/review_numbers.json` | `scripts/31_review_checks.py` |
| Model against the QMOF median gap of the metal, by metal, for the 18 labels and for the 18 later labels | `results/revision/baseline_by_metal.csv` | `scripts/31_review_checks.py` |
| Labels each model was trained with (6, 11 and 18) | `data/al/iter1/training_labels.csv`, `data/al/iter2/training_labels.csv`, `data/al/iter3/training_labels.csv` | recorded on 2026-12-23 from `model_info.json` and `runs/iter2/README.txt`; `scripts/05_train_predict.py --labels` |
| Magnetic controls, the 13 branches of tiers 1 and 2 on FASTER and on Grace (26 runs): every run, the control solution of each framework (the label, unless a control that finished and converged is lower by more than 0.001 eV; the two frameworks of tier 3 had no control, so the label of Fe₂ BDC stays and Cu₂ N-ring-BPDC, which has no label, has no control solution: its archived solution stays an archived solution in `branches.csv`), the same branch on the two clusters, the counts with archived labels and with control solutions, errors of the recorded predictions both ways | `data/dft/magnetic_controls.csv`, `results/magnetic_controls/branches.csv`, `summary.csv`, `counts.json`, `replicates.csv`, `error_sensitivity.csv` | `scripts/32_magnetic_controls.py --parse <results> --cluster FASTER`, then `--cluster Grace` |
| SLURM accounting of the jobs of the controls (26 jobs, 1,910 core-hours) | `data/dft/magnetic_controls_compute_log.csv` | `sacct` on each cluster, `scripts/32_magnetic_controls.py --sacct <file> --cluster FASTER` (and `Grace`) |
| Checks of those runs without the parser | `results/magnetic_controls/checks/runs_FASTER.csv`, `runs_Grace.csv`, `band_edges_FASTER.csv`, `band_edges_Grace.csv`, `metal_oxygen_distances_label_geometries.csv` | `scripts/33_magnetic_controls_checks.py --results <results> --raw <raw> --cluster FASTER` (and `Grace`) |
| Magnetic controls and second walltime period: plan and inputs, prepared on 2026-12-23 | `docs/MAGNETIC_CONTROLS_PLAN.md`, `runs/magnetic_controls/` (19 static runs, `batch.csv`), `runs/budget_control/` | `scripts/32_magnetic_controls.py --prepare --raw <raw>` |

## Analyses added after the first submission (no new DFT)

These analyses use the archived results, QMOF and inexpensive model fits. Their numbering depends on
the version of the manuscript, so they are listed by file.

| Content | Files in `results/revision/` | By |
|---|---|---|
| Retrospective benchmark: bootstrap intervals, paired differences between strategies, exact expectation of random selection, change of the test MAE | `retro_hits_ci.csv`, `retro_paired_differences.csv`, `retro_test_mae_change.csv` | `scripts/27_revision_analyses.py --only A` (from `results/retro_al/retro_al_runs.csv`) |
| Structures selected by every strategy and the diversity of the selections; check that the second run reproduces the archived hits | `retro_selected.csv`, `retro_diversity.csv`, `retro_rerun_check.txt` | `scripts/26_retro_selections.py`, then `scripts/27_revision_analyses.py --only A` |
| Chemistry baselines on the QMOF hold-out set and on the 18 labels | `baseline_holdout.csv`, `baseline_prospective.csv`, `qmof_metal_medians.csv` | `scripts/27_revision_analyses.py --only B` |
| Duplicates between training and hold-out sets, grouped cross-validation, leave-one-metal-out, out-of-fold predictions for all of QMOF | `holdout_duplicates.csv`, `grouped_cv.csv`, `leave_one_metal_out.csv`, `qmof_oof_predictions.csv` | `scripts/27_revision_analyses.py --only C` |
| Model and GFN1-xTB on the same labels | `paired_residuals_labels.csv`, `paired_model_xtb_labels.csv`, `paired_model_xtb_differences.csv` | `scripts/27_revision_analyses.py --only D` |
| Linker series within node families; spin solutions relative to the lowest | `matched_linker_series.csv`, `family_gap_ranges.csv`, `spin_solutions_relative.csv` | `scripts/27_revision_analyses.py --only E` |
| Tree spread against the absolute error | `uncertainty_summary.csv`, `uncertainty_bins.csv` | `scripts/27_revision_analyses.py --only F` (after C) |
| Chemistry rule (model for open-shell 3d metals, GFN1-xTB otherwise) on the QMOF xTB sample | `routing_qmof.csv`, `routing_qmof_differences.csv`, `routing_weight_check.csv`, `routing_by_stratum.csv`, `routing_qmof_per_structure.csv`, `routing_prospective_labels.csv` | `scripts/27_revision_analyses.py --only G` (after C) |
| Figures | `rev_*.pdf` and `rev_*.png` in the figures folder | `scripts/28_revision_figures.py` |

`qmof_oof_predictions.csv` holds QMOF identifiers and predictions only. QMOF itself is not copied into the
repository. `results/revision/revision_numbers.json` collects the single numbers.
