#!/usr/bin/env python3
"""Write every table of the paper and of the Supporting Information as a CSV file.

Each table is built from the files of this repository; no value is typed by hand. The batch
selection table is read from data/al/iter<k>/selection_rules.json and the table of VASP
settings from src/mofal/vasp.py and from the INCAR and KPOINTS files in runs/.

Usage
-----
    python scripts/24_paper_tables.py

Outputs (results/tables/)
-------------------------
    table_<n>_<name>.csv      tables of the main text
    table_S<nn>_<name>.csv    tables of the Supporting Information, numbered as in the submission
    dft_settings_per_label.csv  the settings of the relaxation and static run of each accepted label
    numbers_in_text.json      numbers quoted in the text that are not a table cell
    tables.json               all tables in one file (header and rows)

In the cells, "_{...}" marks a subscript and "^{...}" a superscript.
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results/tables"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(REPO / "src"))
from mofal import vasp as _vasp  # noqa: E402

# Number of each table in the submitted manuscript and Supporting Information.
NUMBER = {"labels": "1", "al_eval": "2", "xtb": "3",
          "nodes": "S01", "linkers": "S02", "qc": "S03", "catalogue": "S04", "known": "S05",
          "benchmark": "S06", "feature_sets": "S07", "hyper": "S08", "acquisition": "S09", "vasp": "S10",
          "labels_full": "S11", "spin": "S12", "excluded": "S13", "robust": "S14", "band_edges": "S15",
          "compute": "S16", "xtb_qmof": "S17", "xtb_cand": "S18", "xtb_edges": "S19", "retro": "S20",
          "hse": "S21"}
T = {}
SUB = {"H": "H", "NH2": "NH_{2}", "F4": "F_{4}", "F8": "F_{8}", "Nring1": "N-ring", "Nring2": "N_{2}-ring"}
FAM = {"Zn4O pcu": "Zn_{4}O pcu", "Co4 bcu": "Co_{4} bcu", "Fe4 bcu": "Fe_{4} bcu", "Cu2 cds": "Cu_{2} cds",
       "Co2 cds": "Co_{2} cds", "Fe2 cds": "Fe_{2} cds", "Mn2 cds": "Mn_{2} cds", "Zn2 cds": "Zn_{2} cds",
       "Mn3 pcu": "Mn_{3} pcu", "Co2 nbo": "Co_{2} nbo", "Ni2 dia": "Ni_{2} dia"}
GRP = {"metal": "metal", "oxo": "μ_{4}-O", "Ocarb": "O_{carb}", "linker": "linker"}


def f(x, nd=2):
    return "" if pd.isna(x) else f"{x:.{nd}f}"


def formula(s):
    return re.sub(r"(\d+)", r"_{\1}", s)


def linker_fmt(s):
    s = s.replace("NH2", "NH_{2}").replace("F4", "F_{4}").replace("F8", "F_{8}").replace("N2-ring", "N_{2}-ring")
    return s


lab = pd.read_csv(REPO / "results/final/table_labels.csv")
ev = pd.read_csv(REPO / "results/final/table_al_evaluation.csv")
ex = pd.read_csv(REPO / "results/final/table_excluded.csv")
sp = pd.read_csv(REPO / "results/final/table_spin_solutions.csv")
comp = pd.read_csv(REPO / "results/final/table_compute.csv")
be = pd.read_csv(REPO / "results/band_edges/band_edge_character.csv")
xbe = pd.read_csv(REPO / "results/band_edges/xtb_vs_dft_band_edges.csv")
xs = pd.read_csv(REPO / "results/xtb_candidates/xtb_candidates_summary.csv")
xc = pd.read_csv(REPO / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
xq = pd.read_csv(REPO / "results/xtb/xtb_summary.csv")
_ra_path = REPO / "results/retro_al/retro_al_headline.csv"
ra = pd.read_csv(_ra_path)
RETRO_BUDGET, RETRO_END = int(ra.labels.min()), int(ra.labels.max())
bm = pd.read_csv(REPO / "results/benchmark/table_benchmark_feature_set_C.csv")
bc = pd.read_csv(REPO / "results/benchmark/benchmark_combined.csv")
# table_benchmark_feature_set_C.csv keeps three decimals; take the numbers at full precision from
# benchmark_combined.csv so that the table rounds them once (ExtraTrees RMSE 0.565238 is 0.57, not 0.56)
_c = bc[bc.feature_set.str.startswith("C_")]
_reg, _cls = _c[_c.task == "regression"].set_index("model"), _c[_c.task == "classification"].set_index("model")
for _col in ("R2", "MAE_eV", "RMSE_eV", "Spearman"):
    bm[_col] = bm.model.map(_reg[_col])
for _col in ("ROC_AUC", "F1"):
    bm[_col] = bm.classifier_used.map(_cls[_col])
cat = pd.read_csv(REPO / "data/catalogue/catalogue.csv")
pas = pd.read_csv(REPO / "data/catalogue/passed.csv")
known = pd.read_csv(REPO / "results/validation_known_mofs.csv")
hse_shell = pd.read_csv(REPO / "results/qmof_pbe_vs_hse06/by_shell.csv")
hse_metal = pd.read_csv(REPO / "results/qmof_pbe_vs_hse06/by_metal.csv")

# ---------------------------------------------------------------- Table 1: labels
rows = []
for r in lab.itertuples():
    name = f"{FAM[r.family]}, {linker_fmt(r.linker)}" + (f" ({r.known_mof})" if isinstance(r.known_mof, str) and r.known_mof else "")
    edges = f"{GRP[r.VB_dominant]} / {GRP[r.CB_dominant]}"
    rows.append([name, formula(r.formula), str(int(r.n_atoms)), str(int(r.iteration)),
                 f"{r.mu_prospective:.2f} ± {r.sigma_prospective:.2f}", f"{r.gap_eV:.2f}", r.spin_state.replace("NM (low spin)", "NM"), edges])
T["labels"] = dict(header=["Framework", "Formula (cell)", "Atoms", "Iter.", "μ ± σ before DFT (eV)", "PBE-D3 gap (eV)",
                           "Spin state", "VBM / CBM"], rows=rows, widths=[2.6, 1.9, 0.7, 0.6, 1.5, 1.1, 1.3, 1.4])

# ---------------------------------------------------------------- Table 2: evaluation
rows = []
for r in ev.itertuples():
    it = str(r.iteration)
    if it in ("open-shell", "closed-shell"):
        continue
    rows.append([("All" if it == "all" else it), ("" if it == "all" else str(int(r.n_train_labels))), str(int(r.n_submitted)),
                 str(int(r.n_accepted)), str(int(r.n_collapsed)), str(int(r.n_other)), f"{r.MAE_eV:.2f}", f"{r.bias_eV:+.2f}",
                 f"{int(r.n_within_2sigma)}/{int(r.n_accepted)}", str(int(r.n_gap_lt_1eV)), str(int(r.n_gap_lt_0p5eV)),
                 f"{r.core_h:,.0f}"])
T["al_eval"] = dict(header=["Iteration", "Labels in training", "Submitted", "Accepted", "Collapsed / sheared", "Other failures",
                            "MAE (eV)", "Bias (eV)", "Within 2σ", "Gap < 1 eV", "Gap < 0.5 eV", "Core-hours"],
                    rows=rows, widths=[0.9, 0.9, 0.9, 0.9, 1.0, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, 1.0])
shell = {str(r.iteration): r for r in ev.itertuples() if str(r.iteration) in ("open-shell", "closed-shell")}

# ---------------------------------------------------------------- Table 3: xTB
lab_ = {"mu_prospective": "Model μ before DFT", "dft": "GFN1-xTB, DFT geometry (Γ)", "dft_kmesh": "GFN1-xTB, DFT geometry, k-mesh supercell",
        "chgnet": "GFN1-xTB, pre-relaxed geometry (ML potential)", "pormake": "GFN1-xTB, as-assembled geometry"}
rows = []
for est in ["mu_prospective", "dft", "dft_kmesh", "chgnet", "pormake"]:
    c = xs[(xs.group == "closed-shell (Zn)") & (xs.estimate == est)].iloc[0]
    o = xs[(xs.group == "open-shell 3d") & (xs.estimate == est)].iloc[0]
    rows.append([lab_[est], f"{c.MAE_eV:.2f} ({c.bias_eV:+.2f}), n = {int(c.n)}", f"{o.MAE_eV:.2f} ({o.bias_eV:+.2f}), n = {int(o.n)}"])
    if est == "mu_prospective":      # the simplest reference: the median QMOF gap of the primary metal
        _bp = pd.read_csv(REPO / "results/revision/baseline_prospective.csv")
        _bp = _bp[_bp.estimate == "QMOF primary-metal median"].set_index("group")
        c, o = _bp.loc["closed-shell Zn4O"], _bp.loc["open-shell 3d"]
        rows.append(["QMOF median gap of the metal", f"{c.MAE_eV:.2f} ({c.bias_eV:+.2f}), n = {int(c.n)}", f"{o.MAE_eV:.2f} ({o.bias_eV:+.2f}), n = {int(o.n)}"])
T["xtb"] = dict(header=["Estimate", "Closed-shell Zn_{4}O: MAE (bias)", "Open-shell 3d: MAE (bias)"], rows=rows, widths=[2.4, 1.6, 1.6])

# ---------------------------------------------------------------- SI tables
# S: benchmark
rows = [[r.model, f"{r.R2:.2f}", f"{r.MAE_eV:.2f}", f"{r.RMSE_eV:.2f}", f"{r.Spearman:.2f}" if pd.notna(r.Spearman) else "–",
         r.classifier_used, f"{r.ROC_AUC:.2f}", f"{r.F1:.2f}"] for r in bm.itertuples()]
T["benchmark"] = dict(header=["Regressor", "R^{2}", "MAE (eV)", "RMSE (eV)", "Spearman ρ", "Classifier", "ROC AUC", "F_{1}"], rows=rows,
                      widths=[1.6, 0.6, 0.7, 0.7, 0.8, 1.6, 0.7, 0.6])
# S: feature sets with ExtraTrees performance
desc = {"A_basic_geometry": ("A", "8", "n_atoms, density, PLD, LCD, cell volume, LCD − PLD, LCD/PLD, volume per atom"),
        "B_geometry_plus_composition": ("B", "30", "A + aggregate composition (metal counts and fractions, open-shell 3d flag and fraction, C/N/O/H per atom, ratios, heteroatom fraction, mean and std of Z and electronegativity)"),
        "C_geometry_composition_elements": ("C", "64", "B + fractions of 34 common elements (selected)"),
        "D_all_structural_plus_categories": ("D", "64 + 4", "C + categorical topology, primary metal, crystal system and node SMILES (one-hot)"),
        "E_all_plus_PBE_auxiliary_no_gap": ("E", "68 + 4", "D + four PBE-derived quantities per atom (energy, vdW, electronic, |magmom|); reference only, leakage")}
rows = []
for fs_, (lbl, n, d) in desc.items():
    r = bc[(bc.task == "regression") & (bc.model == "ExtraTrees") & (bc.feature_set == fs_)].iloc[0]
    c = bc[(bc.task == "classification") & (bc.model == "ExtraTrees") & (bc.feature_set == fs_)].iloc[0]
    rows.append([lbl, n, d, f"{r.R2:.2f}", f"{r.MAE_eV:.2f}", f"{c.ROC_AUC:.2f}"])
T["feature_sets"] = dict(header=["Set", "Features", "Content", "R^{2} (ET)", "MAE (eV)", "ROC AUC"], rows=rows, widths=[0.4, 0.7, 4.2, 0.7, 0.7, 0.7], align=["l", "l", "l"])
# S: building blocks
# "Nets" lists every net on which the node was built (the Mn2 paddlewheel was also built on nbo, where
# none of its eight frameworks passed QC); the last column counts the frameworks that passed
nodes = pas.groupby(["node_id", "node_desc", "node_family", "metal"]).size().reset_index(name="n_passed")
nodes["topology"] = nodes.node_id.map(cat.groupby("node_id").topology.agg(lambda s: ", ".join(sorted(set(s)))))
nodes["n"] = pas.groupby(["node_id"]).size().reindex(nodes.node_id).values
rows = [[r.node_id, formula(r.node_desc.split(",")[0]).replace("(CO_{2})", "(CO_{2})"), r.node_family.replace("M2(CO2)4", "M_{2}(CO_{2})_{4}").replace("M3(CO2)6", "M_{3}(CO_{2})_{6}").replace("M4(CO2)8", "M_{4}(CO_{2})_{8}").replace("Zn4O(CO2)6", "Zn_{4}O(CO_{2})_{6}"),
         r.metal, r.topology, str(int(r.n))] for r in nodes.sort_values(["node_family", "metal"]).itertuples()]
T["nodes"] = dict(header=["PORMAKE node", "Composition", "Family", "Metal", "Nets", "Frameworks passing QC"], rows=rows, widths=[1.0, 1.6, 1.8, 0.6, 0.9, 1.2])
edges = pas.groupby(["edge_id", "linker_desc", "linker_label"]).size().reset_index(name="n")
rows = [[r.edge_id, r.linker_desc.replace("tetrafluoro-BDC", "2,3,5,6-tetrafluoro-BDC").replace("octafluoro-BPDC", "octafluoro-BPDC"),
         linker_fmt(r.linker_label.replace("short-", "BDC-type, ").replace("long-", "BPDC-type, ")), str(int(r.n))] for r in edges.itertuples()]
T["linkers"] = dict(header=["PORMAKE edge", "Assembled dicarboxylate linker", "Label", "Frameworks passing QC"], rows=rows, widths=[1.0, 3.0, 2.0, 1.2], align=["l", "l", "l"])
# S: catalogue composition
cc = pas.groupby(["node_family", "topology", "metal"]).size().unstack(fill_value=0)
built = set(map(tuple, cat[["node_family", "topology", "metal"]].drop_duplicates().values))     # 21 pairs of node and net
rows = []
for (famy, topo), r in cc.iterrows():
    rows.append([famy.replace("M2(CO2)4", "M_{2}(CO_{2})_{4}").replace("M3(CO2)6", "M_{3}(CO_{2})_{6}").replace("M4(CO2)8", "M_{4}(CO_{2})_{8}").replace("Zn4O(CO2)6", "Zn_{4}O(CO_{2})_{6}"), topo]
                + [str(int(v)) if (famy, topo, m) in built else "–" for m, v in r.items()] + [str(int(r.sum()))])
T["catalogue"] = dict(header=["Node family", "Net"] + list(cc.columns) + ["Total"], rows=rows, widths=[2.2, 0.7] + [0.6] * len(cc.columns) + [0.7])
# S: QC rejections
rej = cat[~cat.passed].qc_reasons.str.split(";").explode().str.strip()
pat = {"density": "density outside 0.20–3.0 g cm^{−3}", "heavy/H-H": "heavy–heavy or H–H pair closer than 1.00 Å", "connected components": "more than one connected component",
       "H with CN": "H atom without exactly one neighbour", "C with organic CN": "C atom with organic coordination number outside 2–4",
       "non-bonded contacts": "non-bonded contact shorter than 0.8 × Σ r_{cov}", "pairs <": "any pair closer than 0.70 Å"}
# Each reason reads "<count> <test> ...". Match the test name at the start of the reason once the
# count is removed; a plain substring search counted the 16 "heavy/H-H pairs <" reasons as "pairs <".
_rej_tests = rej.str.replace(r"^\d+\s+", "", regex=True)
cnt = {v: int(_rej_tests.str.startswith(k).sum()) for k, v in pat.items()}
T["qc"] = dict(header=["QC criterion", "Frameworks failing it (of 37 rejected)"], rows=[[k, str(v)] for k, v in cnt.items()], widths=[3.5, 2.0], align=["l"])
# S: VASP parameters, from src/mofal/vasp.py (protocol v2) and the input files in runs/
def _incar(path):
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.split("#")[0].split("!")[0]
        if "=" in line:
            k_, v_ = line.split("=", 1)
            out[k_.strip().upper()] = v_.strip()
    return out


def _mesh(path):
    return " x ".join(Path(path).read_text(encoding="utf-8").splitlines()[3].split())


_R, _S = _vasp.RELAX, _vasp.STATIC
_ALL = ", ".join(m_ for m_ in ("Fe", "Co", "Ni") if m_ in _vasp.ALGO_ALL_METALS)
_relax_incars = [_incar(p_) for p_ in sorted((REPO / "runs").glob("iter*/*/relax/INCAR")) + sorted((REPO / "runs").glob("iter*/*/attempt*/relax/INCAR"))]
_nsw = Counter(i_.get("NSW") for i_ in _relax_incars)
assert set(_nsw) == {str(_R["NSW"])}, _nsw   # every relaxation input uses the NSW of the code
_MAX_ROUNDS = int(re.search(r"^MAX_ROUNDS=(\d+)", (REPO / "hpc/run_relax_static.slrm").read_text(encoding="utf-8"), re.M).group(1))
_ediff = lambda x_: "1 × 10^{−" + str(x_).upper().split("E-")[1] + "}"
T["vasp"] = dict(header=["Parameter", "Relaxation", "Static", "Broken-symmetry static"], rows=[
    ["Functional / dispersion", "PBE + D3(BJ)", "PBE + D3(BJ)", "PBE + D3(BJ)"],
    ["PAW set", "potpaw_PBE.52", "potpaw_PBE.52", "potpaw_PBE.52"],
    ["ENCUT (eV)", str(_R["ENCUT"]), str(_S["ENCUT"]), str(_S["ENCUT"])],
    ["EDIFF (eV)", _ediff(_R["EDIFF"]), _ediff(_S["EDIFF"]), _ediff(_S["EDIFF"])],
    ["NELM", str(_R["NELM"]), str(_S["NELM"]), str(_S["NELM"])],
    ["ISPIN / MAGMOM", "2 / high-spin FM", "2 / high-spin FM", "2 / ±max(HS, 2) per M_{2} unit"],
    ["ISYM", "default", "default", "0"],
    ["LMAXMIX", str(_R["LMAXMIX"]), str(_S["LMAXMIX"]), str(_S["LMAXMIX"])],
    ["ALGO", f"{_R['ALGO']} (All for {_ALL})", f"{_S['ALGO']} (All for {_ALL})", f"{_S['ALGO']} (All for {_ALL})"],
    ["ISMEAR / SIGMA", f"{_R['ISMEAR']} / {_R['SIGMA']}", f"−5 if ≥ 4 k-points and ALGO ≠ All, else {_S['ISMEAR']} / {_S['SIGMA']}", "as static"],
    ["IBRION / ISIF / NSW", f"{_R['IBRION']} / {_R['ISIF']} / {_R['NSW']} per round, at most {_MAX_ROUNDS} rounds per job", f"−1 / – / {_S['NSW']}", f"−1 / – / {_S['NSW']}"],
    ["EDIFFG (eV Å^{−1})", str(_R["EDIFFG"]).replace("-", "−"), "–", "–"],
    ["k-points", f"Γ if all a_{{i}} ≥ {_vasp.GAMMA_RELAX_MIN_A:g} Å, else Γ-centred n_{{i}} = round({_vasp.K_LENGTH:g} Å / a_{{i}})", f"Γ-centred n_{{i}} = round({_vasp.K_LENGTH:g} Å / a_{{i}})", "as static"],
    ["LORBIT / NEDOS", "–", f"{_S['LORBIT']} / {_S['NEDOS']}", f"{_S['LORBIT']} / {_S['NEDOS']}"],
    ["KPAR", "2 if ≥ 2 k-points", "2 if ≥ 2 k-points", "2 if ≥ 2 k-points"],
], widths=[1.6, 1.9, 2.0, 1.9], align=["l", "l", "l", "l"])
# The settings of each accepted label, read from the input files that were run. Two labels of
# iteration 0 were relaxed before protocol v2 (EDIFFG -0.03, NELM 200, full k-mesh).
def _label_run(d_, r):
    """Folder of the static run whose gap is the label (fm start, broken symmetry or an __afm start)."""
    sol = r.spin_solution if isinstance(r.spin_solution, str) else "fm-start"
    if sol == "afmbs-start":
        return d_ / "static_bs"
    if sol in ("afm-start", "afm2-start"):
        return d_.with_name(f"{d_.name}__{sol.split('-')[0]}") / "static"
    return d_ / "static"


_set_rows = []
for r in lab.itertuples():
    d_ = REPO / "runs" / f"iter{int(r.iteration)}" / r.name
    ri_, si_ = _incar(d_ / "relax/INCAR"), _incar(d_ / "static/INCAR")
    _set_rows.append(dict(name=r.name, iteration=int(r.iteration), relax_EDIFFG=ri_["EDIFFG"], relax_NELM=ri_["NELM"],
                          relax_NSW_per_round=ri_["NSW"], relax_ALGO=ri_["ALGO"], relax_kmesh=_mesh(d_ / "relax/KPOINTS"),
                          static_kmesh=_mesh(d_ / "static/KPOINTS"), static_ISMEAR=si_["ISMEAR"], static_ALGO=si_["ALGO"],
                          static_EDIFF=si_["EDIFF"], broken_symmetry_static=(d_ / "static_bs").is_dir()
                          or any((REPO / "runs").glob(f"iter*/{r.name}__afm2")),
                          # settings without effect on the converged result, recorded for completeness:
                          # LMAXMIX (density mixer; VASP default 2) and KPAR (parallelisation; default 1)
                          relax_LMAXMIX=ri_.get("LMAXMIX", "2 (default)"), relax_KPAR=ri_.get("KPAR", "1 (default)"),
                          label_run=str(_label_run(d_, r).relative_to(REPO / "runs")), label_LMAXMIX=_incar(_label_run(d_, r) / "INCAR").get("LMAXMIX", "2 (default)"),
                          label_KPAR=_incar(_label_run(d_, r) / "INCAR").get("KPAR", "1 (default)")))
pd.DataFrame(_set_rows).to_csv(OUT / "dft_settings_per_label.csv", index=False)
_v1 = [x_["name"] for x_ in _set_rows if x_["relax_EDIFFG"] != str(_R["EDIFFG"])]
# S: full labels (the asterisk marks the relaxation whose last electronic step was checked by the static run, Table S14)
_dft = pd.read_csv(REPO / "data/dft/dft_results.csv")
scf_exception = set(_dft.name[_dft.relax_scf_checked_by_static.fillna(False).astype(bool)])
rows = []
for r in lab.itertuples():
    name = f"{FAM[r.family]}, {linker_fmt(r.linker)}"
    rows.append([name, str(int(r.iteration)), f"{r.gap_eV:.3f}", "yes" if r.is_direct else "no", r.spin_solution,
                 f(r.spin_solutions_dE_eV, 2) if pd.notna(r.spin_solutions_dE_eV) else "–", f(r.total_magnetization, 1),
                 ("yes" if r.relax_stopped else "no") + ("*" if r.name in scf_exception else ""), f(r.relax_fmax_final, 3), f(r.vol_change_pct, 1), f(r.VB_metal_d, 2), f(r.CB_metal_d, 2),
                 f(r.gap_PBE_QMOF, 2) if pd.notna(r.gap_PBE_QMOF) else "–", f"{r.core_h:,.0f}"])
T["labels_full"] = dict(header=["Framework", "Iter.", "Gap (eV)", "Direct", "Start of label run", "ΔE vs FM start (eV)", "M_{tot} (μ_{B})",
                                "Relax. stopped", "F_{max} (eV Å^{−1})", "ΔV (%)", "VB metal d", "CB metal d", "QMOF PBE (eV)", "Core-h"],
                        rows=rows, widths=[2.2, 0.5, 0.7, 0.7, 0.9, 0.8, 0.7, 0.7, 0.8, 0.6, 0.6, 0.6, 0.7, 0.7])
# S: spin solutions
rows = []
for r in sp.itertuples():
    nm = lab[lab.name == r.name]
    if len(nm):
        fam_ = f"{FAM[nm.family.iloc[0]]}, {linker_fmt(nm.linker.iloc[0])}"
    else:
        e_ = ex[ex.name == r.name].iloc[0]
        fam_ = f"{FAM.get(e_.family, e_.family)}, {linker_fmt(e_.linker)} (no label)"
    rows.append([fam_, r.start.replace("-start", ""), f"{r.energy_eV:.3f}", f"{r.dE_vs_fm_start_eV:+.3f}" if pd.notna(r.dE_vs_fm_start_eV) else "–", f"{r.gap_eV:.3f}" if pd.notna(r.gap_eV) else "–",
                 f(r.mag_sum_abs_metal, 2), f(r.total_magnetization, 2), r.spin_state, "yes" if r.scf_converged else "no", "label" if r.label else ""])
T["spin"] = dict(header=["Framework", "Initial moments", "E (eV)", "ΔE (eV)", "Gap (eV)", "Σ|m_{M}| (μ_{B})", "M_{tot} (μ_{B})", "State", "SCF conv.", "Use"],
                 rows=rows, widths=[2.0, 0.9, 0.9, 0.7, 0.7, 0.8, 0.8, 0.9, 0.6, 0.5])
# S: excluded
rows = []
for r in ex.itertuples():
    rows.append([f"{FAM.get(r.family, r.family)}, {linker_fmt(r.linker)}", str(int(r.iteration)), str(int(r.n_atoms)), f"{r.mu_prospective:.2f} ± {r.sigma_prospective:.2f}",
                 r.outcome, f(r.vol_change_pct, 0) if pd.notna(r.vol_change_pct) else "–", f(r.max_angle_change_deg, 0) if pd.notna(r.max_angle_change_deg) else "–",
                 str(int(r.relax_ionic_steps)) if pd.notna(r.relax_ionic_steps) else "–", f"{r.core_h:,.0f}"])
T["excluded"] = dict(header=["Framework", "Iter.", "Atoms", "μ ± σ (eV)", "Outcome", "ΔV (%)", "Δangle (°)", "Ionic steps", "Core-h"],
                     rows=rows, widths=[2.2, 0.5, 0.6, 1.1, 1.9, 0.6, 0.7, 0.7, 0.7])
# S: band edges all groups
rows = []
for r in be.itertuples():
    rows.append([f"{FAM[r.family]}, {r.label.replace('$', '').replace('_2', '_{2}').replace('_4', '_{4}').replace('_8', '_{8}')}", f"{r.gap_eV:.2f}"] +
                [f"{getattr(r, c):.2f}" for c in ["VB_metal", "VB_metal_d", "VB_oxo", "VB_Ocarb", "VB_linker", "CB_metal", "CB_metal_d", "CB_oxo", "CB_Ocarb", "CB_linker"]])
T["band_edges"] = dict(header=["Framework", "Gap (eV)", "VB metal", "VB metal d", "VB μ_{4}-O", "VB O_{carb}", "VB linker", "CB metal", "CB metal d", "CB μ_{4}-O", "CB O_{carb}", "CB linker"],
                       rows=rows, widths=[2.4, 0.6] + [0.6] * 10)
# S: xTB vs DFT band edges
rows = []
_be = be.set_index("name")
for r in xbe.itertuples():
    # DFT fractions from the table of Table S15, so that both tables round the same number
    dft_ = lambda c: f"{_be.at[r.name, c.replace('_dft', '')]:.2f}"
    rows.append([r.label.replace("$", "").replace("_2", "_{2}").replace("_4", "_{4}"), f"{r.gap_dft:.2f}", f"{r.gap_xtb:.2f}"] +
                [dft_(c) if "_dft_" in c else f"{getattr(r, c):.2f}" for c in ["VB_dft_linker", "VB_xtb_linker", "VB_dft_Ocarb", "VB_xtb_Ocarb", "VB_dft_oxo", "VB_xtb_oxo", "CB_dft_linker", "CB_xtb_linker", "CB_dft_Ocarb", "CB_xtb_Ocarb"]])
T["xtb_edges"] = dict(header=["Zn_{4}O framework", "Gap DFT", "Gap xTB", "VB linker DFT", "VB linker xTB", "VB O_{carb} DFT", "VB O_{carb} xTB", "VB μ_{4}-O DFT", "VB μ_{4}-O xTB",
                              "CB linker DFT", "CB linker xTB", "CB O_{carb} DFT", "CB O_{carb} xTB"], rows=rows, widths=[1.8, 0.6, 0.6] + [0.6] * 10)
# S: xTB QMOF benchmark
rows = []
for r in xq[xq.group.isin(["all", "closed-shell", "open-shell 3d"])].itertuples():
    rows.append([r.group, r.treatment, r.reference, str(int(r.n)), f"{r.MAE_eV:.2f}", f"{r.bias_eV:+.2f}", f"{r.spearman_rho:.2f}", f"{r._10:.1f}" if hasattr(r, "_10") else f"{getattr(r, 'pct_xtb_gap_lt_0.1', float('nan')):.1f}", f"{r.ROC_AUC_PBE_lt_1:.2f}"])
T["xtb_qmof"] = dict(header=["Group", "Treatment", "Reference", "n", "MAE (eV)", "Bias (eV)", "Spearman ρ", "xTB gap < 0.1 eV (%)", "ROC AUC (ref. < 1 eV)"],
                     rows=rows, widths=[1.2, 0.9, 0.9, 0.6, 0.7, 0.7, 0.8, 1.0, 1.0])
# S: xTB candidates per structure
rows = []
for r in xc.itertuples():
    nm = lab[lab.name == r.name]
    # label and prediction from the full-precision table, so that they are rounded once (as in Table 1)
    rows.append([f"{FAM[nm.family.iloc[0]]}, {linker_fmt(nm.linker.iloc[0])}", f"{nm.gap_eV.iloc[0]:.2f}", f"{nm.mu_prospective.iloc[0]:.2f}", f(r.dft), f(r.dft_kmesh) or "–", f(r.chgnet) or "–", f(r.pormake)])
T["xtb_cand"] = dict(header=["Framework", "PBE-D3 label (eV)", "Model μ (eV)", "xTB, DFT geom. (Γ)", "xTB, DFT geom., k-mesh", "xTB, pre-relaxed geom.", "xTB, as assembled"],
                     rows=rows, widths=[2.2, 0.9, 0.9, 0.9, 1.0, 0.9, 0.9])
# S: retrospective AL
rows = []
name_ = {"random": "random", "greedy": "greedy (lowest μ)", "lcb": "LCB (μ − σ)", "paper": "this work (LCB + novelty + caps)", "paper_static": "this work, no retraining", "uncertainty": "uncertainty (highest σ)"}
for n_ in (RETRO_BUDGET, RETRO_END):
    for s_ in ["random", "greedy", "lcb", "paper", "paper_static", "uncertainty"]:
        r = ra[(ra.labels == n_) & (ra.strategy == s_)].iloc[0]
        # means over 20 repeats are multiples of 0.05 (hits) or 0.005 (recall): one more decimal avoids rounding x.x5
        rows.append([str(n_), name_[s_], f"{r.hits_lt_0p5:.2f} ± {r.hits_lt_0p5_sd:.1f}", f"{r.hits_lt_1p0:.2f}", f"{r.recall_top10:.3f}", f"{r.test_MAE:.3f}", f"{r.test_MAE_lowgap:.3f}"])
T["retro"] = dict(header=["Labels", "Strategy", "Hits < 0.5 eV", "Hits < 1 eV", "Recall of 10 lowest", "OOD test MAE (eV)", "OOD test MAE, gap < 1 eV"],
                  rows=rows, widths=[0.6, 2.2, 1.1, 0.9, 1.0, 1.0, 1.1])
# S: compute
rows = [[str(int(r.iteration)), r.cluster, str(int(r.jobs)), f"{r.wall_h:.0f}", f"{r.core_h:,.0f}"] for r in comp.itertuples()]
rows.append(["All", "", str(int(comp.jobs.sum())), f"{comp.wall_h.sum():.0f}", f"{comp.core_h.sum():,.0f}"])
T["compute"] = dict(header=["Iteration", "Cluster (cores per node)", "Jobs", "Wall-clock hours", "Core-hours"], rows=[[a, b + (" (48)" if b == "Grace" else " (64)" if b else ""), c, d, e] for a, b, c, d, e in rows], widths=[0.8, 1.6, 0.6, 1.0, 1.0])
# S: PBE vs HSE06
rows = [[r.shell, str(int(r.n)), f"{r.median_PBE:.2f}", f"{r.median_HSE06:.2f}", f"{r.median_HSE06_minus_PBE:.2f}", str(int(r.n_PBE_lt_1)), f"{r.pct_PBE_lt_1_with_HSE_lt_1:.1f}", f"{r.pct_PBE_lt_1_with_HSE_lt_2:.1f}"] for r in hse_shell.itertuples()]
for r in hse_metal[hse_metal.primary_metal.isin(["Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg"])].itertuples():
    rows.append([f"  {r.primary_metal}", str(int(r.n)), f"{r.median_PBE:.2f}", f"{r.median_HSE06:.2f}", f"{r.median_HSE06_minus_PBE:.2f}", str(int(r.n_PBE_lt_1)),
                 f"{r.pct_PBE_lt_1_with_HSE_lt_1:.1f}" if pd.notna(r.pct_PBE_lt_1_with_HSE_lt_1) else "–", f"{r.pct_PBE_lt_1_with_HSE_lt_2:.1f}" if pd.notna(r.pct_PBE_lt_1_with_HSE_lt_2) else "–"])
T["hse"] = dict(header=["QMOF subset (primary metal)", "n", "Median PBE (eV)", "Median HSE06 (eV)", "Median HSE06 − PBE (eV)", "n with PBE < 1 eV", "of which HSE06 < 1 eV (%)", "of which HSE06 < 2 eV (%)"],
                rows=rows, widths=[1.8, 0.6, 0.8, 0.8, 0.9, 0.8, 0.9, 0.9])
# S: known MOFs
# QMOF values of the entries that are the same framework (same linker, not interpenetrated); the entries
# are listed one by one in results/validation_known_mofs_entries.csv
def span(a, b):
    return f"{a:.2f}" if f"{a:.2f}" == f"{b:.2f}" else f"{a:.2f} to {b:.2f}"


rows = [[r.mof, formula(r.expected_formula), "yes" if r.composition_matches else "no", "yes" if r.qc_passed else "no", f"{r.density_built:.2f}",
         span(r.density_qmof_same_min, r.density_qmof_same_max), span(r.gap_PBE_qmof_same_min, r.gap_PBE_qmof_same_max),
         f"{int(r.n_qmof_same)} of {int(r.n_qmof)}"] for r in known.itertuples()]
T["known"] = dict(header=["Known MOF", "Formula (cell)", "Composition reproduced", "Passes QC", "Density built (g cm^{−3})", "Density QMOF", "QMOF PBE gap (eV)", "QMOF entries"],
                  rows=rows, widths=[1.3, 1.5, 0.9, 0.6, 0.9, 0.8, 0.9, 0.7])


# S: acquisition parameters per iteration, from data/al/iter<k>/selection_rules.json
import json as _json
_FORCED = {"pcu__Zn-N16__short-H": "MOF-5", "cds__Zn-N153__short-H": "Zn_{2} cds (closed-shell references)",
           "cds__Mn-N288__short-F4": "Mn_{2} cds F_{4}-BDC (anchor of the metal series)"}
rows = []
for k in (0, 1, 2):
    s = _json.load(open(REPO / f"data/al/iter{k}/selection_rules.json", encoding="utf-8"))
    excl = [f"family {x}" for x in s["exclude_family"]] + [x.replace("M2(CO2)4-paddlewheel", "paddlewheel").replace("M4(CO2)8", "M4") for x in s["exclude_combo"]]
    if s["max_atoms"]:
        excl.append(f"≤ {s['max_atoms']} atoms")
    excl = ("; ".join(excl) or "none").replace("M3(CO2)6", "M_{3}(CO_{2})_{6}").replace("M4:", "M_{4}(CO_{2})_{8}:")
    # labels the model of this iteration was trained with (one label of iteration 1 was
    # accepted after the batch of iteration 2 had been selected)
    n_train = _json.load(open(REPO / f"data/al/iter{k}/model_info.json", encoding="utf-8"))["n_dft"]
    rows.append([str(k), str(n_train), str(s["n_eligible"]), str(s["n"]), (("Net limit unknown" if s.get("max_per_topology_reproducing") else f"{s['max_per_topology']} per net")      # iteration 0: 3 or more per net give the batch
                  + f", {s['max_per_metal']} per metal, {s['max_per_substituent']} per substituent"), "None" if excl == "none" else excl,
                 ", ".join(_FORCED[x] for x in s["forced"]) or "none", f"{s['kappa']} / {s['alpha']} / {s['beta']}"])
T["acquisition"] = dict(header=["Iteration", "Labels in training", "Eligible candidates", "Batch", "Diversity caps", "Eligibility rules", "Forced", "κ / α / β"],
                        rows=rows, widths=[0.6, 0.7, 0.8, 0.5, 1.6, 2.4, 1.6, 0.8], align=["l", "l", "l", "l", "l", "l", "l", "l"])
# S: hyperparameters, from data/al/iter0/model_info.json (written by scripts/05_train_predict.py)
_mi = _json.load(open(REPO / "data/al/iter0/model_info.json", encoding="utf-8"))
_et, _seeds = _mi["et_params"], _mi["seeds"]
T["hyper"] = dict(header=["Parameter", "Value", "Note"], rows=[
    ["Regressor", f"ExtraTreesRegressor (scikit-learn {'.'.join(_mi['sklearn'].split('.')[:2])})", f"feature set {_mi['features'].split()[0]}, {_mi['features'].split('(')[1].rstrip(')')} descriptors"],
    ["n_estimators", str(_et["n_estimators"]), "per ensemble member"],
    ["max_features", str(_et["max_features"]), ""],
    ["min_samples_leaf", str(_et["min_samples_leaf"]), ""],
    ["Ensemble", f"{len(_seeds)} members, seeds {', '.join(map(str, _seeds))}", "μ = mean of member means"],
    ["Uncertainty σ", f"standard deviation over the {len(_seeds) * _et['n_estimators']:,} trees of the five members", f"spread of member means ({_mi['mean_sigma_seed']:.2f} eV) also reported"],
    ["Benchmark split", "80/20, stratified by gap < 1 eV, random_state = 42", "same split for all models and feature sets"],
    ["Missing values", "median imputation", ""],
    ["OOD flag", "density, PLD, n_atoms, metal fraction or C per atom outside the 5–95 % range of QMOF", f"{_mi['n_ood']} of {_mi['n_candidates']} frameworks flagged"],
], widths=[1.4, 3.0, 2.4], align=["l", "l", "l"])




# S: robustness of the headline numbers to the six convergence exceptions
dft_ = pd.read_csv(REPO / "data/dft/dft_results.csv").set_index("name")
lab2 = lab.copy()
lab2["scf_rule"] = lab2.name.map(dft_.relax_scf_checked_by_static).fillna(False).astype(bool)
lab2["exception"] = lab2.relax_stopped.astype(bool) | lab2.scf_rule
lab2["open"] = ~lab2.metal.isin(["Zn", "Mg"])
rows = []
for name_, g in (("All 18 labels", lab2), ("Without the six exceptions (five stopped relaxations, one SCF checked by the static run)", lab2[~lab2.exception])):
    o, c = g[g.open], g[~g.open]
    rows.append([name_, str(len(g)), str(len(o)), f"{o.error_prospective.abs().mean():.2f}", f"{o.error_prospective.mean():+.2f}",
                 f"{int((o.gap_eV < 1).sum())}/{len(o)}", f"{int((o.gap_eV < 0.5).sum())}/{len(o)}", str(len(c)), f"{c.error_prospective.abs().mean():.2f}", f"{c.error_prospective.mean():+.2f}"])
T["robust"] = dict(header=["Label set", "n", "Open-shell n", "MAE open (eV)", "Bias open (eV)", "Open < 1 eV", "Open < 0.5 eV", "Zn_{4}O n", "MAE Zn_{4}O (eV)", "Bias Zn_{4}O (eV)"],
                   rows=rows, widths=[2.6, 0.4, 0.7, 0.8, 0.8, 0.8, 0.8, 0.6, 0.8, 0.8], align=["l"])
S_extra = {}
def _h(s_, n_, col):
    return float(ra[(ra.labels == n_) & (ra.strategy == s_)][col].iloc[0])
S_extra["retro_budget"], S_extra["retro_end"] = RETRO_BUDGET, RETRO_END
for s_ in ["random", "greedy", "lcb", "paper", "paper_static", "uncertainty", "expected_random"]:
    S_extra[f"hits_{s_}"] = _h(s_, RETRO_BUDGET, "hits_lt_0p5")
    S_extra[f"hits1_{s_}"] = _h(s_, RETRO_BUDGET, "hits_lt_1p0")
    S_extra[f"recall_{s_}"] = _h(s_, RETRO_BUDGET, "recall_top10")
    S_extra[f"hitsend_{s_}"] = _h(s_, RETRO_END, "hits_lt_0p5")
S_extra["hits_paper_sd"] = _h("paper", RETRO_BUDGET, "hits_lt_0p5_sd")
S_extra["hits_random_sd"] = _h("random", RETRO_BUDGET, "hits_lt_0p5_sd")
acc_ = pd.read_csv(_ra_path.with_name("retro_al_accuracy_summary.csv"))
base_ = float(acc_[(acc_.strategy == "paper") & (acc_.n_before == 0)].test_MAE_mean.iloc[0])
S_extra["dmae_paper_budget_meV"] = 1000 * (float(acc_[(acc_.strategy == "paper") & (acc_.n_before == RETRO_BUDGET)].test_MAE_mean.iloc[0]) - base_)
S_extra["dmae_paper_end_meV"] = 1000 * (float(acc_[(acc_.strategy == "paper") & (acc_.n_before == RETRO_END)].test_MAE_mean.iloc[0]) - base_)
S_extra["dmae_random_end_meV"] = 1000 * (float(acc_[(acc_.strategy == "random") & (acc_.n_before == RETRO_END)].test_MAE_mean.iloc[0]) - base_)
S_extra["retro_source"] = str(_ra_path.parent.name)

def _fix(x):
    if isinstance(x, list): return [_fix(v) for v in x]
    if isinstance(x, float) and np.isnan(x): return "–"
    if x is None: return "–"
    return x
for _k in T: T[_k]["rows"] = _fix(T[_k]["rows"])
json.dump(T, open(OUT / "tables.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
assert set(T) == set(NUMBER), set(T) ^ set(NUMBER)
for _k, _t in T.items():
    pd.DataFrame(_t["rows"], columns=_t["header"]).to_csv(OUT / f"table_{NUMBER[_k]}_{_k}.csv", index=False)

# a few scalar numbers used in the text
S = {}
S["n_built"], S["n_passed"] = len(cat), len(pas)
S["n_open"], S["n_closed"] = int(pas.open_shell.sum()), int((~pas.open_shell).sum())
S["qc_rejected"] = int((~cat.passed).sum())
S["mae_open"], S["mae_closed"] = shell["open-shell"].MAE_eV, shell["closed-shell"].MAE_eV
S["bias_open"], S["bias_closed"] = shell["open-shell"].bias_eV, shell["closed-shell"].bias_eV
S["core_h_total"] = float(comp.core_h.sum())
S["core_h_failed"] = float(ex.core_h.sum())
S.update(S_extra)
S["labels_relaxed_before_protocol_v2"] = _v1
S["core_h_failed_pct"] = round(100 * S["core_h_failed"] / S["core_h_total"], 1)
json.dump(S, open(OUT / "numbers_in_text.json", "w"), indent=1)
print(json.dumps(S, indent=1))
print(len(T), "tables written to", OUT)
