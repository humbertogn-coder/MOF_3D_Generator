# Active learning for low-band-gap 3D metal–organic frameworks

Code and data for the manuscript *"Active-learning-guided screening of three-dimensional
metal-organic frameworks: Prospective validation and limits of band-gap prediction"*
(C. H. Guerrero Navarro, M. Ghotbi, P. B. Balbuena; Texas A&M University).

The labels of the study are the archived ones: `data/dft/dft_results.csv` (18 labels of the three
iterations) and `data/dft/pool_completion_results.csv` (18 labels of the completed pool). Every
model, batch, table and figure is built from them. The magnetic controls of December 2026
(`data/dft/magnetic_controls.csv`, `results/magnetic_controls/`) are a sensitivity analysis and
are kept apart: they change no label, and their counts are always given next to the archived ones.

The checks of 25 December 2026 (`scripts/34_closing_checks.py`, Tables S34 to S39) add no
calculation and change no label either. They were written after all labels were known and are
reported as such: the 18 later labels against the mean of the earlier labels of the same node,
the batches allowed by the caps under three ways of counting, the largest force at every label,
the band-edge projection with a single occupation threshold, and the metal coordination of the
geometry of every label.

Every table and figure of the manuscript and of its Supporting Information is listed in
[docs/RESULTS_MAP.md](docs/RESULTS_MAP.md) with the script that makes it and the file it is
made from. `python scripts/23_verify_archive.py` checks that the archived batches and labels
follow from the archived inputs.

The workflow:

1. assemble a chemically audited catalogue of hypothetical 3D MOFs with PORMAKE;
2. apply structural quality control (QC);
3. compute Zeo++ pore descriptors;
4. predict PBE band gaps with an ExtraTrees ensemble trained on QMOF;
5. select DFT candidates with a multi-objective acquisition function;
6. validate them with VASP (PBE-D3(BJ));
7. feed accepted labels back to the surrogate.

> **Status:** catalogue v3 and three DFT iterations (0–2) are complete: 27
> frameworks computed, 18 labels accepted (`data/dft/dft_results.csv`). The final
> surrogate (all 18 labels) is in `data/al/iter3/`.

## Repository layout

```
src/mofal/             library code
  catalogue.py         building-block design (nodes, linkers, topologies)
  qc.py                structural QC (overlaps, non-bonded contacts, fragments, valence)
  features.py          descriptor sets A-E (set C = surrogate features)
  surrogate.py         ExtraTrees ensemble, uncertainty, out-of-distribution flags
  acquisition.py       LCB + topology novelty + OOD penalty, diversity caps
  vasp.py              VASP inputs (no POTCAR) and output parsing
  pdos.py              band-edge (VBM/CBM) orbital character from PDOS
scripts/               numbered pipeline steps (see below)
docs/RESULTS_MAP.md    every table and figure of the paper: script and source file
hpc/                   SLURM driver and POTCAR helper for the cluster
data/
  external/            QMOF csv (not redistributed; see data/external/README.md)
  pormake_audit/       audit of all PORMAKE nodes/edges (charge balance, carboxylates)
  catalogue/           catalogue.csv (all), passed.csv (QC-passed), cifs/, zeopp.csv
  al/iter<k>/          predictions, acquisition ranking, selection rules and selected batch per iteration
  dft/                 dft_results.csv (gaps, convergence, QC, label_ok), spin_solutions.csv, compute_log.csv
results/               benchmark, surrogate analysis, xTB, retro_al, band_edges, final tables, figures (PDF/PNG)
  tables/              every table of the paper and SI as CSV (scripts/24_paper_tables.py)
  checks/              errors, cost, spin states and QMOF provenance (scripts/25_supplementary_checks.py)
```

## Installation

```bash
conda env create -f environment.yml      # or: pip install -r requirements.txt
conda activate mofal
```

Tested with Python 3.13. Key packages: PORMAKE 0.2.3, ASE, pymatgen, scikit-learn,
pyzeo (Zeo++ bindings), xgboost, lightgbm, shap; tblite 0.7.0 for the xTB scripts (the version
that reproduces the archived xTB values; other versions change the gaps by up to 0.03 eV, see
`requirements.txt`) and chgnet for the pre-relaxation (separate, see `requirements.txt` and
`requirements-prerelax.txt`).

## Reproducing the results

| Step | Command | Produces |
|---|---|---|
| QMOF benchmark (Tables S6 and S7) | `python scripts/00_qmof_benchmark.py --qmof data/external/qmof.csv --out results/benchmark` | `results/benchmark/*.csv` |
| PORMAKE audit (Tables S1 and S2) | `python scripts/01_audit_pormake_bbs.py --out data/pormake_audit` | `nodes.csv`, `edges.csv` |
| Catalogue + QC | `python scripts/02_generate_catalogue.py --out data/catalogue` | `catalogue.csv`, `passed.csv`, `cifs/` |
| Pore descriptors | `python scripts/03_zeopp.py` | `data/catalogue/zeopp.csv` |
| Surrogate, iteration k | `python scripts/05_train_predict.py --iteration k [--dft data/dft/dft_results.csv]` | `data/al/iter<k>/predictions.csv` |
| Batch selection (Table S9; the settings of each iteration are in `data/al/iter<k>/selection_rules.json`) | `python scripts/06_select_batch.py --iteration k --n N [--dft ...]`; see "Batch selection" below for the three commands | `selected_batch.csv`, `selection_rules.json` |
| VASP inputs | `python scripts/07_prepare_vasp.py --batch data/al/iter<k>/selected_batch.csv --out runs/iter<k>` | `runs/iter<k>/<name>/` |
| Parse DFT | `python scripts/08_parse_dft.py --runs runs/iter<k> --iteration k` | `data/dft/dft_results.csv` |
| Surrogate trends | `python scripts/10_surrogate_analysis.py --iteration 0` | `results/surrogate/*.csv` |
| Figures | `python scripts/11_make_figures.py --iteration k` | `results/figures/*.pdf` |
| QMOF PBE vs HSE06 | `python scripts/12_qmof_pbe_vs_hse06.py` | `results/qmof_pbe_vs_hse06/*.csv` |
| GFN1-xTB gaps of 2,000 QMOF MOFs, a sample stratified by PBE gap (~13 CPU h) | `python scripts/13_xtb_validation.py --cifs data/external/qmof_xtb_subset/cifs --mode periodic` | `results/xtb/xtb_gfn1_gaps.csv` |
| Periodic vs cluster xTB analysis | `python scripts/14_xtb_analysis.py` | `results/xtb/xtb_summary.csv`, `fig_xtb_periodic_vs_cluster.pdf` |
| xTB on candidates (DFT, CHGNet, PORMAKE geometries) | `python scripts/16_xtb_candidates.py --geometry dft|chgnet|pormake` then `--summarize` | `results/xtb_candidates/*.csv`, `fig_xtb_candidates.pdf` |
| Retrospective AL benchmark on QMOF (20 repeats, ~45 min on 2 cores) | `python scripts/15_retrospective_al.py` then `--summarize` | `results/retro_al/*.csv`, `fig_retrospective_al.pdf` |
| Band-edge character (DFT projections, 18 labels; xTB vs DFT for Zn4O) | `python scripts/17_band_edge_character.py` | `results/band_edges/*.csv`, `fig_band_edge_character.pdf` |
| Final tables and figures of the DFT campaign | `python scripts/18_final_tables.py` | `results/final/*.csv`, `fig_al_prospective.pdf`, `fig_family_series.pdf` |
| DOS / PDOS figures of the 18 labels | `python scripts/19_dos_figures.py` | `fig_dos_representative.pdf`, `fig_S_dos_all.pdf`, `results/band_edges/dos_curves/` |
| Workflow schematic and graphical abstract | `python scripts/20_workflow_figure.py`, `python scripts/21_graphical_abstract.py` | `fig_workflow.pdf`, `graphical_abstract.png` |
| Structure drawings (six families, two collapses; all 18 labels) | `python scripts/22_structure_figures.py` | `fig_structures.pdf`, `fig_S_structures_all.pdf` |
| Tables of the paper and SI as CSV | `python scripts/24_paper_tables.py` | `results/tables/*.csv` |
| Errors, cost, spin states, QMOF provenance | `python scripts/25_supplementary_checks.py --qmof data/external/qmof.csv` | `results/checks/*.csv` |
| Check batches, relaxation inputs and (with the raw outputs) labels | `python scripts/23_verify_archive.py [--raw DIR]` | printed report, exit code |
| Spin state of every static run atom by atom, band edges of the later 18 labels, batches allowed by the caps, other ways of counting the pool comparison, model against the metal median by metal | `python scripts/31_review_checks.py [--raw DIR]` | `results/checks/spin_state_moments.csv`, `results/pool_completion/cap_feasible_batches.csv`, `pool_sensitivity.csv`, `pool_band_edges.csv`, `results/revision/baseline_by_metal.csv` |
| Magnetic controls at fixed geometry and the second walltime period of one relaxation: inputs, parser and analysis (prepared on 2026-12-23; tiers 1 and 2 run on two clusters; `docs/MAGNETIC_CONTROLS_PLAN.md`) | `python scripts/32_magnetic_controls.py [--prepare --raw DIR \| --parse RESULTS [--cluster FASTER] \| --parse-budget RESULTS]` | `runs/magnetic_controls/`, `runs/budget_control/`; after the runs `data/dft/magnetic_controls.csv`, `results/magnetic_controls/` |
| Checks of the magnetic controls without the parser: inputs, POTCAR titles, printed parameters, gap from EIGENVAL, forces, band edges, metal-oxygen distances | `python scripts/33_magnetic_controls_checks.py --results RESULTS --raw DIR [--cluster FASTER]` | `results/magnetic_controls/checks/` |

All random seeds are fixed. The benchmark split is `train_test_split(test_size=0.2,
stratify=gap<1 eV, random_state=42)`; the surrogate ensemble uses seeds
42, 123, 456, 789 and 2024. Trained models are not distributed (≈1.5 GB each); they
are rebuilt deterministically by the scripts in a few minutes.

## Methods summary (defaults in code)

- **Catalogue.**
  - Nodes are native PORMAKE carboxylate clusters, charge balanced for M²⁺. The metal label is read from the building block.
  - Edges are carboxylate-free spacers, so the assembled linkers are BDC, NH₂-BDC, F₄-BDC, pyridine-2,5-dicarboxylate, BPDC, F₈-BPDC, phenylpyridine- and bipyridine-dicarboxylate.
  - Node families and topologies:

    | Node family | Topology | Metals |
    |---|---|---|
    | M₃(CO₂)₆ | pcu | Mn, Fe, Co, Zn, Mg |
    | Zn₄O(CO₂)₆ | pcu | Zn |
    | M₂(CO₂)₄ paddlewheel | nbo, cds | Mn, Fe, Co, Cu, Zn |
    | M₂(CO₂)₄ tetrahedral | dia | Co, Ni, Zn |
    | M₄(CO₂)₈ | bcu | Fe, Co |

- **QC** (`src/mofal/qc.py`). A structure is rejected for any of:
  - a pair of atoms closer than 0.70 Å;
  - a heavy–heavy or H–H pair closer than 1.00 Å;
  - a non-bonded contact shorter than 0.8 × the sum of covalent radii;
  - more than one connected component, or any isolated atom;
  - an H atom that does not have exactly one neighbour, or a C atom with an organic coordination number outside 2–4;
  - a composition different from the building-block sum;
  - density outside 0.20–3.0 g cm⁻³, a cell length below 5 Å, more than 600 atoms, or a node RMSD above 0.30 Å.
- **Descriptors.** Feature set C (64 descriptors): geometry plus composition plus element fractions. PLD and LCD come from Zeo++ (`-ha OCC -res`, CCDC radii).
- **Surrogate.** Five ExtraTrees regressors (300 trees, `max_features="sqrt"`, `min_samples_leaf=2`). μ is the ensemble mean; σ is the spread over all trees of all members (`sigma_tree`). The spread of the five member means (`sigma_seed`) is also reported.
- **Acquisition.**
  - Score: `mu - kappa*sigma - alpha/max(1, N_topo) + beta*I_ood`, with κ = 1.0, α = 0.3 and β = 0.5.
  - I_ood = 1 if density, PLD, n_atoms, metal fraction or C/atom lies outside the 5–95 % range of QMOF.
  - Selection walks the ranking and keeps at most a given number of candidates per net, per metal and per
    substituent in a batch. The caps were set per iteration (see "Batch selection" below); the
    defaults in `src/mofal/acquisition.py` (2, 2, 3) were not used for any batch of the paper.
- **DFT** (VASP 6.3.2, protocol v2; details in `hpc/README.md`).
  - Settings: PBE-D3(BJ), 520 eV cutoff, spin polarised with a high-spin ferromagnetic initial guess, Γ-centred k-mesh with n_i = round(25 Å / a_i) (Γ only for relaxations when all lattice vectors are ≥ 12 Å), ALGO = All for Fe, Co and Ni.
  - Starting geometry: CHGNet pre-relaxation (iterations 1–2; `scripts/09_prerelax_chgnet.py`).
  - Relaxation: full cell (ISIF = 3, EDIFFG = −0.05 eV/Å, NSW = 300 per round, at most 6 rounds per job), restarted until a restarted round reports "reached required accuracy" (or a round converges within three ionic steps; `hpc/run_relax_static.slrm`).
  - Two labels of iteration 0 (MOF-5 and the Cu₂ cds framework with the N-ring linker) were relaxed before protocol v2, with EDIFFG = −0.03 eV/Å, NELM = 200 and the full k-mesh. The settings of every label are in `results/tables/dft_settings_per_label.csv`.
  - Static run: EDIFF = 10⁻⁶ eV, LORBIT = 11. M₂ paddlewheels also get a broken-symmetry static (±m per M₂ unit); the lowest-energy converged spin solution gives the label (`data/dft/spin_solutions.csv`), and no label is given when the static run from the ferromagnetic start does not converge. The M₄ bcu frameworks were computed from the high-spin start only.
  - Spin state of every static run, atom by atom (`results/checks/spin_state_moments.csv`, `scripts/31_review_checks.py --raw <raw>`): five of the 28 open-shell labels come from a state that is not uniform over the cell ("mixed": Cu₂ cds with F₄-BDC and with N₂-ring-BPDC, Co₂ cds with N-ring-BPDC, Fe₂ cds with BDC, Co₄ bcu with F₄-BDC). They are the lowest converged solution found and are marked in Tables 1, S12 and S28; their gaps are probably not those of the uniform state. The solution of the Co₂ paddlewheels reached from the ferromagnetic start has 1 μB per Co (low spin); a high-spin Co₂ state was not obtained.
  - Acceptance rules (`scripts/08_parse_dft.py`): converged relaxation and static SCF, final structure passes QC, no ligand moment above 0.3 μB, no collapse (|ΔV| ≤ 20 %, Δangle ≤ 10°). A relaxation stopped by hand is accepted if Fmax ≤ 0.25 eV/Å; the parser does not check the gap window, which is recorded in each `RELAX_DONE` note (0.002 to 0.056 eV over the last 50 ionic steps for the five stopped relaxations of the three iterations).
  - Band gaps are read from `vasprun.xml` with pymatgen (`eigenvalue_band_properties`), which counts a state as occupied when its occupation exceeds 10⁻⁸. Seven frameworks (six with Fe, one with Co) have fractionally occupied states at the Fermi level. With a threshold of 0.5 the six Fe gaps change by 0.01 to 0.15 eV (five decrease, the Fe₂ cds framework with N-ring-BDC increases from 0.035 to 0.048 eV) and the Co gap by less than 0.001 eV; none crosses 0.5 or 1 eV (`results/checks/gap_occupation_convention.csv`, `scripts/30_gap_occupation_check.py`).

## What the headline numbers measure

- **2.9 times the low-gap frameworks expected from random selection** (13.35 against 4.65
  below 0.5 eV after 27 labels, `results/revision/retro_hits_ci.csv`) is an enrichment at a fixed
  number of labels, in a replay on QMOF where every label is known. The exact expectation of
  random selection (4.65, hypergeometric mean over the 20 pools) is the reference; the 20 random
  runs of the replay found 3.65 on average, and the ratio to them (3.7) is quoted only as such.
  The enrichment comes from the ranking of the model: with the initial model kept fixed the count
  is 13.30. It is not a gain from retraining and it is not a saving of computing time: the replay
  has no failed runs and no cost per label. In the prospective campaign 9 of 27 frameworks gave
  no label and used 48.3 % of the core-hours (`results/checks/cost_summary.csv`).
- **The completion of the iteration-2 pool** (`docs/POOL_COMPLETION_PLAN.md`,
  `results/pool_completion/`) computed the 18 eligible frameworks that were not selected. Within
  that pool of 26 the selected batch of 8 found 3 gaps below 0.5 eV against 3.08 expected from a
  random batch (probability 0.69 that a random batch does at least as well; 2.77 and 0.59 with
  the budget fixed beforehand). Below 1 eV it found 4 against 5.85 expected (probability 0.99).
  Per 1,000 core-hours it found 0.80 gaps below 0.5 eV against 0.60 for random batches; the two
  sets ran on different clusters, so this is not a comparison at equal computing cost.
  The caps of iteration 2 leave 2,022 of the 1,562,275 batches of 8, each with the two Co₄, two
  Fe₂, two Cu₂ and two Zn₄O frameworks; they hold 3 to 5 gaps below 0.5 eV (mean 4.12) and the
  selected batch is among the 17 % with 3 (`results/pool_completion/cap_feasible_batches.csv`).
  The comparison is not fully symmetric: the selected Fe₂ framework with NH₂-BDC had one 12 h
  period and gave no label, while six frameworks of the completion needed a second period, and
  three hits of the pool come from mixed spin states. Counting these differently gives
  probabilities from 0.17 to 0.69 (`results/pool_completion/pool_sensitivity.csv`,
  `scripts/31_review_checks.py`); in none of them does the batch beat random selection.
- **Magnetic controls (tiers 1 and 2 complete on two clusters).** `docs/MAGNETIC_CONTROLS_PLAN.md` was written on
  2026-12-23, before any calculation. It prepares static runs with initial moments that were not
  used before for the five frameworks whose label is a mixed spin state, for the selected Cu₂
  framework that has no label, and for one positive control (19 runs, `runs/magnetic_controls/`),
  and, apart from them, the second walltime period of the selected Fe₂ framework with NH₂-BDC
  (`runs/budget_control/`). The plan fixes the rules beforehand: the labels of the study do not
  change, and the counts are reported both with the archived labels and with the control
  solutions. Tiers 1 and 2 (13 runs) were submitted on 2026-12-23; a deviation written on
  2026-12-24, before it was made, runs them a second time on another cluster as replicates.
  The 13 branches are finished on both clusters (`data/dft/magnetic_controls.csv`,
  `results/magnetic_controls/`; sections "Results on FASTER" and "Results on Grace and comparison
  of the replicates" of the plan). Three of the mixed
  labels are not the lowest solution at their geometry: a uniform solution lies 0.22 eV (Cu₂
  F₄-BDC, gap 0.89 instead of 0.34 eV), 0.09 eV (Cu₂ N₂-ring-BPDC, 0.79 instead of 0.46 eV) and
  0.23 eV (Co₂ N-ring-BPDC, 0.70 instead of 0.03 eV) below them. For Co₄ F₄-BDC the uniform high
  spin solution is 0.43 eV higher and the label stays. With the control solutions 7 instead of 8
  of the 13 open-shell labels of the three iterations are below 0.5 eV, and the pool of
  iteration 2 holds 8 instead of 10 such frameworks (selected batch 3; expected 2.46; probability
  0.48 that a random batch does at least as well). The labels of the study are not changed.
  The same input did not always give the same solution: of the 12 branches that converged on both
  clusters, 6 reached the same solution and 6 a different one
  (`results/magnetic_controls/replicates.csv`; Tables S31 to S33 of the Supporting Information
  are `results/tables/table_S31_control_solutions.csv`, `table_S32_control_runs.csv` and
  `table_S33_control_counts.csv`); where the solution is the same the energies agree
  within 0.0006 eV. The control solution of a framework is its label unless a control that
  finished and converged lies lower by more than 0.001 eV. Tier 3 (Cu₂ N-ring-BPDC, Fe₂ BDC) and
  the second walltime period were not run, so four of the five mixed labels were tested; Fe₂ BDC
  was not, and its label stays for want of a control (`summary.csv`: `runs_finished` 0).
  Cu₂ N-ring-BPDC (`cds__Cu-N409__long-Nring1`) has no label and had no control: its archived
  broken symmetry solution (0.62 eV) is listed in `results/magnetic_controls/branches.csv` as an
  archived solution and is not a control solution (`summary.csv`: `runs_finished` 0, no
  `control_run`), and the row of `counts.json` that would count it as labelled is empty. Over the
  28 open-shell labels, 15 are below 0.5 eV with the archived labels and 12 with the control
  solutions; all 28 are below 1 eV either way.
- **0.23 eV** for the open-shell frameworks is a mean absolute error over 13 labels (mean
  predicted gap 0.499 eV, mean calculated gap 0.405 eV, largest single error 0.57 eV;
  `results/checks/error_summary.csv`). The QMOF median gap of the metal gives 0.30 eV on the same
  labels, and 0.40 eV against 0.43 eV for the model over all 18. By metal the model errs by
  0.06 eV (Co, n = 5), 0.23 eV (Cu, n = 4) and 0.46 eV (Fe, n = 4)
  (`results/revision/baseline_by_metal.csv`).
- **The GFN1-xTB benchmark on QMOF** uses 2,000 structures stratified by PBE gap, in which low
  gaps are over-represented (see `data/README.md`). Its statistics describe that sample.
- **GFN1-xTB on the generated frameworks: what each number is compared with**
  (`results/xtb_candidates/`, `scripts/16_xtb_candidates.py --summarize`).
  - Against the PBE-D3(BJ) labels, at the DFT geometry: MAE 0.14 eV for the five Zn₄O labels; MAE
    0.52 eV and a Spearman correlation of −0.45 (n = 13, p = 0.13) for the 13 open-shell labels
    of the three iterations (`xtb_candidates_summary.csv`, `xtb_vs_dft_vs_surrogate.csv`,
    `results/revision/paired_model_xtb_labels.csv`).
  - Against the prediction μ of the initial model, at the pre-relaxed (CHGNet) geometry: Spearman
    0.59 for 33 closed-shell and 0.16 for 23 open-shell frameworks
    (`catalogue_xtb_vs_surrogate.csv`). These two numbers measure the agreement between two
    predictors, not an accuracy: no DFT gap enters them. They cover the 56 frameworks of the
    catalogue of 131 that have an xTB gap at a pre-relaxed geometry, not the whole catalogue.
- **Computing time.** Three iterations 24,604 core-hours (`data/dft/compute_log.csv`), completion
  of the pool 13,400 (`data/dft/pool_completion_compute_log.csv`), magnetic controls 1,910
  (`data/dft/magnetic_controls_compute_log.csv`, SLURM accounting of the 26 jobs): about 39,914
  in all. The 1,905.7 core-hours in `results/magnetic_controls/counts.json` are the same control
  runs timed from their OUTCAR files, a second estimate of the same stage and not a cost to add.

## Batch selection

The three batches of the paper were selected with these settings (Table S9). Each is
reproduced from its archived ranking by `python scripts/23_verify_archive.py`.

| Iteration | Command | Caps per net / metal / substituent | Forced | Eligibility |
|---|---|---|---|---|
| 0 | `python scripts/06_select_batch.py --iteration 0 --n 11 --max_per_topology 3 --forced pcu__Zn-N16__short-H cds__Zn-N153__short-H` | 3 or more / 2 / 3 | MOF-5 and the Zn₂ cds framework with BDC (closed-shell references) | all 131 |
| 1 | `python scripts/06_select_batch.py --iteration 1 --n 8 --dft data/dft/dft_results.csv --max_per_topology 4 --max_per_substituent 4 --forced cds__Mn-N288__short-F4 --exclude_family "M3(CO2)6" --exclude_combo "M2(CO2)4-paddlewheel:cds:Zn" --max_atoms 160` | 4 / 2 / 4 | Mn₂ cds with F₄-BDC | 42 of 120 |
| 2 | `python scripts/06_select_batch.py --iteration 2 --n 8 --dft data/dft/dft_results.csv --max_per_topology 4 --max_per_substituent 4 --exclude_family "M3(CO2)6" --exclude_combo "M2(CO2)4-paddlewheel:cds:Zn" "M2(CO2)4-paddlewheel:cds:Mn" "M4(CO2)8:bcu:Fe" --max_atoms 160` | 4 / 2 / 4 | none | 26 |

The file `selection_rules.json` of iteration 0 was written afterwards (the script did not record
its settings yet when that batch was selected); its note says so. The cap per net of iteration 0
is not known: 3, 4, 5 or no cap per net give the same batch, and 3 is stored. The first README
(8 October 2026) said 2 per net, which does not give the batch. The batch itself is in the first
commit (8 October 2026, 20:48), before the first DFT job (9 October, 00:06). Three of the 27
frameworks were placed in a batch by hand: the two closed-shell references of iteration 0 and the
Mn₂ cds framework with F₄-BDC in iteration 1; they count toward the caps. With `--dft`, the
commands read the DFT table as it is now, which holds more labels than when iterations 1 and 2
were run; the archived rankings are the ones the batches were selected from, and
`data/al/iter<k>/training_labels.csv` lists the labels each model was trained with (11 for
iteration 2, because the Co₂ label of iteration 1 was accepted later; `scripts/05_train_predict.py
--labels`).

## Data availability

The CIFs, QC tables, predictions, selection rules and DFT summary tables are in this
repository, together with the inputs (INCAR, KPOINTS, POSCAR, POTCAR.spec) and the OSZICAR
and EIGENVAL files of the runs.

The raw VASP outputs of every run (`OUTCAR`, `vasprun.xml`, `DOSCAR`, `OSZICAR`, `CONTCAR`; all
spin solutions; POTCAR files excluded for licence reasons) are in a separate data archive,
because of their size (9.8 GB, 600 MB compressed), on Zenodo. Version 1.0 of the record,
https://doi.org/10.5281/zenodo.25217915, holds one archive per iteration (`iter0`, `iter1`,
`iter2`, with the same structure as `runs/`) and one for the completion of the iteration-2 pool
(`docs/POOL_COMPLETION_PLAN.md`). Version 1.1, https://doi.org/10.5281/zenodo.25618593
(published on 2026-12-25), holds the same four archives, unchanged, and the two archives of the
magnetic controls; it is the version to download. Its README gives the commands that unpack them. With the
archives unpacked in a folder `raw/` (`raw/iter0`, `raw/iter1`, `raw/iter2`, `raw/pool_completion`):

```bash
# parses every run again in a temporary folder and compares with data/dft/: the three iterations
# (dft_results.csv by name, spin_solutions.csv by name and initial moments) and the completed pool
# (pool_completion_results.csv and pool_completion_spin_solutions.csv, in the same way)
python scripts/23_verify_archive.py --raw raw
python scripts/30_gap_occupation_check.py --raw raw   # gaps of the 36 labels with two occupation thresholds
python scripts/31_review_checks.py --raw raw          # spin state of every static run, band edges of the pool
python scripts/34_closing_checks.py --raw raw         # one occupation threshold in the projection, geometry of the labels
git status --short                                    # nothing changes: the archived tables are reproduced
cp -rn raw/iter0/. runs/iter0/ && cp -rn raw/iter1/. runs/iter1/ && cp -rn raw/iter2/. runs/iter2/
python scripts/17_band_edge_character.py           # band-edge character from the projections
python scripts/19_dos_figures.py                   # DOS figures
```

Scripts 17 and 19 write figures, whose files differ from one computer to another in fonts and
metadata; do the comparison with `git status` before them, and run the block in a copy of the
repository if the working copy must stay clean. With tblite 0.7.0, script 17 reproduces
`results/band_edges/band_edge_character.csv` and `xtb_vs_dft_band_edges.csv` exactly.

The EIGENVAL file of a broken-symmetry static run (`static_bs/`) was not collected from the
cluster; the eigenvalues of those runs are in their `vasprun.xml`.

The outputs of the magnetic controls are the two further archives of version 1.1 of the
record, one per cluster (`mof_al_vasp_outputs_magnetic_controls_FASTER.tar.gz` and
`mof_al_vasp_outputs_magnetic_controls_Grace.tar.gz`). With them unpacked in `controls/FASTER` and
`controls/Grace`:

```bash
python scripts/32_magnetic_controls.py --parse controls/FASTER --cluster FASTER
python scripts/32_magnetic_controls.py --parse controls/Grace --cluster Grace
python scripts/33_magnetic_controls_checks.py --results controls/FASTER --raw raw --cluster FASTER
python scripts/33_magnetic_controls_checks.py --results controls/Grace --raw raw --cluster Grace
git status --short      # data/dft/magnetic_controls.csv and results/magnetic_controls/ are regenerated unchanged
```

QMOF is available from https://doi.org/10.6084/m9.figshare.13147324 (cite Rosen et al.,
Matter 2021). Of its 20,372 structures, 16,881 are marked as synthesised and 3,491 as
hypothetical (`info.synthesized`); `results/checks/qmof_provenance.csv` gives the split of the
training and hold-out sets.

## License

Code: MIT. Data produced in this work: CC-BY-4.0.
