# Active learning for low-band-gap 3D metal–organic frameworks

Code and data for the manuscript *"Active learning guided screening of three-dimensional
metal-organic frameworks: prospective DFT validation and the limits of band gap prediction"*
(C. H. Guerrero Navarro, M. Ghotbi, P. B. Balbuena; Texas A&M University).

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
pyzeo (Zeo++ bindings), xgboost, lightgbm, shap; tblite for the xTB scripts and chgnet for
the pre-relaxation (separate, see `requirements.txt` and `requirements-prerelax.txt`).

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
  - Static run: EDIFF = 10⁻⁶ eV, LORBIT = 11. M₂ paddlewheels also get a broken-symmetry static (±m per M₂ unit); the lowest-energy converged spin solution gives the label (`data/dft/spin_solutions.csv`).
  - Acceptance rules (`scripts/08_parse_dft.py`): converged relaxation and static SCF, final structure passes QC, no ligand moment above 0.3 μB, no collapse (|ΔV| ≤ 20 %, Δangle ≤ 10°). A relaxation stopped by hand is accepted if Fmax ≤ 0.25 eV/Å; the parser does not check the gap window, which is recorded in each `RELAX_DONE` note (0.002 to 0.056 eV over the last 50 ionic steps for the five stopped relaxations of the three iterations).
  - Band gaps are read from `vasprun.xml` with pymatgen (`eigenvalue_band_properties`), which counts a state as occupied when its occupation exceeds 10⁻⁸. Six Fe frameworks have fractionally occupied states at the Fermi level; with a threshold of 0.5 their gaps are smaller, none crossing 0.5 or 1 eV (`results/checks/gap_occupation_convention.csv`, `scripts/30_gap_occupation_check.py`).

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
  the budget fixed beforehand). Per 1,000 core-hours it found 0.80 such gaps against 0.60 for
  random batches; the two sets ran on different clusters, so this is not a comparison at equal
  computing cost.
- **0.23 eV** for the open-shell frameworks is a mean absolute error over 13 labels (mean
  predicted gap 0.499 eV, mean calculated gap 0.405 eV, largest single error 0.57 eV;
  `results/checks/error_summary.csv`).
- **The GFN1-xTB benchmark on QMOF** uses 2,000 structures stratified by PBE gap, in which low
  gaps are over-represented (see `data/README.md`). Its statistics describe that sample.

## Batch selection

The three batches of the paper were selected with these settings (Table S9). Each is
reproduced from its archived ranking by `python scripts/23_verify_archive.py`.

| Iteration | Command | Caps per net / metal / substituent | Forced | Eligibility |
|---|---|---|---|---|
| 0 | `python scripts/06_select_batch.py --iteration 0 --n 11 --max_per_topology 3 --forced pcu__Zn-N16__short-H cds__Zn-N153__short-H` | 3 / 2 / 3 | MOF-5 and the Zn₂ cds framework with BDC (closed-shell references) | all 131 |
| 1 | `python scripts/06_select_batch.py --iteration 1 --n 8 --dft data/dft/dft_results.csv --max_per_topology 4 --max_per_substituent 4 --forced cds__Mn-N288__short-F4 --exclude_family "M3(CO2)6" --exclude_combo "M2(CO2)4-paddlewheel:cds:Zn" --max_atoms 160` | 4 / 2 / 4 | Mn₂ cds with F₄-BDC | 42 of 120 |
| 2 | `python scripts/06_select_batch.py --iteration 2 --n 8 --dft data/dft/dft_results.csv --max_per_topology 4 --max_per_substituent 4 --exclude_family "M3(CO2)6" --exclude_combo "M2(CO2)4-paddlewheel:cds:Zn" "M2(CO2)4-paddlewheel:cds:Mn" "M4(CO2)8:bcu:Fe" --max_atoms 160` | 4 / 2 / 4 | none | 26 |

The file `selection_rules.json` of iteration 0 was written afterwards (the script did not record
its settings yet when that batch was selected); its note says so. The two closed-shell references
of iteration 0 are forced and count toward the caps. With `--dft`, the commands read the DFT table
as it is now, which holds more labels than when iterations 1 and 2 were run; the archived rankings
are the ones the batches were selected from.

## Data availability

The CIFs, QC tables, predictions, selection rules and DFT summary tables are in this
repository, together with the inputs (INCAR, KPOINTS, POSCAR, POTCAR.spec) and the OSZICAR
and EIGENVAL files of the runs.

The raw VASP outputs of every run (`OUTCAR`, `vasprun.xml`, `DOSCAR`, `OSZICAR`, `CONTCAR`; all
spin solutions; POTCAR files excluded for licence reasons) are in a separate data archive,
because of their size (9.8 GB, 600 MB compressed), on Zenodo:
https://doi.org/10.5281/zenodo.25217915. It holds one archive per iteration (`iter0`, `iter1`,
`iter2`, with the same structure as `runs/`) and one for the completion of the iteration-2 pool
(`docs/POOL_COMPLETION_PLAN.md`); its README gives the commands that unpack them. With the
archives unpacked in a folder `raw/`:

```bash
python scripts/23_verify_archive.py --raw raw      # parses every run again and compares with data/dft/
cp -rn raw/iter0/. runs/iter0/ && cp -rn raw/iter1/. runs/iter1/ && cp -rn raw/iter2/. runs/iter2/
# completion of the iteration-2 pool: parse again and compare with the archived table
python scripts/08_parse_dft.py --runs raw/pool_completion --iteration 3 --out /tmp/pool_check.csv
diff <(sort /tmp/pool_check.csv) <(sort data/dft/pool_completion_results.csv) && echo identical
python scripts/17_band_edge_character.py           # band-edge character from the projections
python scripts/19_dos_figures.py                   # DOS figures
```

The EIGENVAL file of a broken-symmetry static run (`static_bs/`) was not collected from the
cluster; the eigenvalues of those runs are in their `vasprun.xml`.

QMOF is available from https://doi.org/10.6084/m9.figshare.13147324 (cite Rosen et al.,
Matter 2021). Of its 20,372 structures, 16,881 are marked as synthesised and 3,491 as
hypothetical (`info.synthesized`); `results/checks/qmof_provenance.csv` gives the split of the
training and hold-out sets.

## License

Code: MIT. Data produced in this work: CC-BY-4.0.
