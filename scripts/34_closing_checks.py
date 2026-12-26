#!/usr/bin/env python3
"""Closing checks, added on 2026-12-25 after the independent review of that date.

No electronic structure calculation is made here and no label changes. The script reads what
is already archived and writes what the review asked to see next to the labels:

  1. the 18 later labels against the mean of the earlier labels of the same node, and every
     model of the campaign on the same 18 labels (written after the labels were known: this
     comparison was not planned);
  2. the batches allowed by the caps of iteration 2 under three ways of counting: the budget
     as planned, the completed pool, and the completed pool with the control solutions;
  3. the largest force at the geometry of every label;
  4. the band-edge projection with one occupation threshold for the edges and for the states
     that are summed (needs the raw outputs, --raw);
  5. the dimensionality and the metal coordination of the geometry of every label, against
     the structure as built (needs --raw).

Usage:  python scripts/34_closing_checks.py                    (parts 1 to 3, and the tables)
        python scripts/34_closing_checks.py --raw /path/to/raw (all parts)
        raw/iter0, raw/iter1, raw/iter2 and raw/pool_completion are the four archives of the
        Zenodo record, unpacked.
Output: results/checks/node_mean_baseline.csv, same_set_predictions.csv, label_forces.csv,
        projection_convention.csv, label_geometry_coordination.csv, closing_numbers.json,
        results/pool_completion/cap_feasible_batches_by_treatment.csv,
        results/tables/table_S34 to table_S39.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
CHK, POOL, TAB = ROOT / "results/checks", ROOT / "results/pool_completion", ROOT / "results/tables"
LINKER = {("short", "H"): "BDC", ("short", "NH2"): "NH2-BDC", ("short", "Nring1"): "N-ring-BDC",
          ("short", "F4"): "F4-BDC", ("long", "H"): "BPDC", ("long", "F8"): "F8-BPDC",
          ("long", "Nring1"): "N-ring-BPDC", ("long", "Nring2"): "N2-ring-BPDC"}
FAMILY = {"bcu": "{m}4 bcu", "cds": "{m}2 cds", "pcu": "Zn4O pcu"}
ORDER = {"Zn4O pcu": 0, "Co4 bcu": 1, "Fe4 bcu": 2, "Cu2 cds": 3, "Co2 cds": 4, "Fe2 cds": 5}
METALS = {"Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg"}
N_BATCH = 8


def display(name: str) -> tuple[str, str]:
    """('Cu2 cds', 'F4-BDC') from 'cds__Cu-N409__short-F4'."""
    topo, node, link = name.split("__")[:3]
    length, sub = link.split("-", 1)
    return FAMILY[topo].format(m=node.split("-")[0]), LINKER[(length, sub)]


def write(df: pd.DataFrame, path: Path, **kw):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n", encoding="utf-8", **kw)


def labels() -> pd.DataFrame:
    """The 36 labels: 18 of iterations 0 to 2 (earlier) and 18 of the completion of the pool (later)."""
    out = []
    for f, later in (("data/dft/dft_results.csv", False), ("data/dft/pool_completion_results.csv", True)):
        d = pd.read_csv(ROOT / f)
        d = d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")].copy()
        d["later"] = later
        d["iteration"] = 3 if later else d.iteration.astype(int)
        d["start"] = d.spin_solution.where(d.spin_solution.notna(), "fm-start")
        out.append(d)
    lab = pd.concat(out, ignore_index=True)
    lab["framework"], lab["linker"] = zip(*lab.name.map(display))
    assert len(lab) == 36 and int(lab.later.sum()) == 18
    return lab


def control_gaps() -> pd.Series:
    """Gap of the lowest solution of the control calculations, for the labels that it replaces."""
    s = pd.read_csv(ROOT / "results/magnetic_controls/summary.csv").set_index("name")
    return s.control_gap_eV[s.changed.astype(bool)]


# --------------------------------------------------------------------------- 1. earlier labels of the node
def node_baseline(lab: pd.DataFrame) -> dict:
    early, late = lab[~lab.later], lab[lab.later].set_index("name")
    key = ["node_id", "topology"]
    by_node = early.groupby(key).gap_eV.agg(["mean", "median", "size"])
    by_metal = early.groupby("metal").gap_eV.mean()
    before = pd.read_csv(ROOT / "data/al/pool_completion/predictions_before_dft.csv").set_index("name")
    t = pd.DataFrame({"framework": late.framework, "linker": late.linker, "metal": late.metal, "node_id": late.node_id,
                      "gap_eV": late.gap_eV})
    idx = pd.MultiIndex.from_frame(late[key])
    t["n_earlier_labels_of_node"] = by_node["size"].reindex(idx).values
    t["mean_earlier_labels_of_node"] = by_node["mean"].reindex(idx).values
    t["median_earlier_labels_of_node"] = by_node["median"].reindex(idx).values
    t["mean_earlier_labels_of_metal"] = late.metal.map(by_metal).values
    n_train = {}
    for it in range(4):
        t[f"mu_iter{it}"] = pd.read_csv(ROOT / f"data/al/iter{it}/predictions.csv").set_index("name").mu.reindex(t.index)
        f = ROOT / f"data/al/iter{it}/training_labels.csv"
        n_train[it] = int(len(pd.read_csv(f))) if f.exists() else 0
    for c in ("mu_iter2", "mu_iter3"):        # the predictions recorded before the calculations (four decimals)
        assert np.allclose(t[c], before[c].reindex(t.index), atol=1e-4), c
    for c in ("qmof_metal_median", "xtb_prerelaxed", "chemistry_rule"):
        t[c] = before[c].reindex(t.index)
    assert t.n_earlier_labels_of_node.notna().all(), "a later label without an earlier label of its node"
    write(t.reset_index().round(6), CHK / "node_mean_baseline.csv")

    est = [("mu_iter0", f"Model, QMOF only ({n_train[0]} labels of this work)"),
           ("mu_iter1", f"Model after iteration 0 ({n_train[1]} labels)"),
           ("mu_iter2", f"Model after iteration 1 ({n_train[2]} labels)"),
           ("mu_iter3", f"Final model ({n_train[3]} labels)"),
           ("qmof_metal_median", "QMOF median of the metal"),
           ("chemistry_rule", "Model for Fe, Co, Cu; GFN1-xTB for Zn4O"),
           ("mean_earlier_labels_of_metal", "Mean of the earlier labels of the metal"),
           ("median_earlier_labels_of_node", "Median of the earlier labels of the node"),
           ("mean_earlier_labels_of_node", "Mean of the earlier labels of the node")]
    open_shell = t.metal != "Zn"
    final_err = (t.mu_iter3 - t.gap_eV).abs()
    rows = []
    for col, text in est:
        e = (t[col] - t.gap_eV)
        rows.append(dict(estimate=col, description=text, n=int(e.notna().sum()), MAE_all_eV=e.abs().mean(),
                         MAE_Fe_Co_Cu_eV=e[open_shell].abs().mean(), MAE_Zn4O_eV=e[~open_shell].abs().mean(),
                         bias_all_eV=e.mean(), closer_than_final_model=int((e.abs() < final_err).sum())))
    summ = pd.DataFrame(rows)
    write(summ.round(6), CHK / "same_set_predictions.csv")

    node = []
    for (nid, topo), g in t.groupby(["node_id", t.index.map(lambda n: n.split("__")[0])]):
        node.append(dict(framework=g.framework.iloc[0], node_id=nid, earlier_labels=int(g.n_earlier_labels_of_node.iloc[0]),
                         later_labels=len(g), mean_earlier_eV=g.mean_earlier_labels_of_node.iloc[0],
                         MAE_node_mean_eV=(g.mean_earlier_labels_of_node - g.gap_eV).abs().mean(),
                         MAE_final_model_eV=(g.mu_iter3 - g.gap_eV).abs().mean(),
                         MAE_qmof_only_model_eV=(g.mu_iter0 - g.gap_eV).abs().mean()))
    node = pd.DataFrame(node)
    node["o"] = node.framework.map(ORDER)
    node = node.sort_values("o").drop(columns="o")

    # the same comparison with the lowest solutions of the control calculations
    ctrl = control_gaps()
    g_late = t.gap_eV.copy()
    g_late.update(ctrl[ctrl.index.isin(g_late.index)])
    e2 = early.set_index("name").gap_eV.copy()
    e2.update(ctrl[ctrl.index.isin(e2.index)])
    e2 = early.assign(gap_eV=e2.reindex(early.name).values).groupby(key).gap_eV.mean().reindex(idx).values
    sens = dict(later_labels_replaced=int(ctrl.index.isin(t.index).sum()), earlier_labels_replaced=int(ctrl.index.isin(early.name).sum()),
                MAE_node_mean_later_replaced_eV=float((t.mean_earlier_labels_of_node - g_late).abs().mean()),
                MAE_final_model_later_replaced_eV=float((t.mu_iter3 - g_late).abs().mean()),
                MAE_node_mean_both_replaced_eV=float((e2 - g_late).abs().mean()))

    def confusion(col):
        p, a = t[col] < 0.5, t.gap_eV < 0.5
        return dict(true_positive=int((p & a).sum()), false_positive=int((p & ~a).sum()),
                    false_negative=int((~p & a).sum()), true_negative=int((~p & ~a).sum()))

    pool = pd.read_csv(POOL / "pool_outcomes.csv")
    pl = pool[pool.label.astype(bool)]
    rank = {"all labels of the pool": pl, "Fe, Co, Cu": pl[pl.metal != "Zn"]}
    rank.update({display(g.name.iloc[0])[0]: g for _, g in pl.groupby(["metal", "topology"]) if len(g) >= 4})
    numbers = dict(
        MAE_eV={r.estimate: round(float(r.MAE_all_eV), 4) for r in summ.itertuples()},
        MAE_Fe_Co_Cu_eV={r.estimate: round(float(r.MAE_Fe_Co_Cu_eV), 4) for r in summ.itertuples()},
        MAE_Zn4O_eV={r.estimate: round(float(r.MAE_Zn4O_eV), 4) for r in summ.itertuples()},
        node_mean_closer_than_final_model=f"{int(summ.set_index('estimate').closer_than_final_model['mean_earlier_labels_of_node'])} of {len(t)}",
        with_control_solutions={k: (round(v, 4) if isinstance(v, float) else v) for k, v in sens.items()},
        classes_below_0p5_eV=dict(model_after_iteration_1=confusion("mu_iter2"), final_model=confusion("mu_iter3")),
        spearman_acquisition_score_vs_gap={k: dict(n=int(len(g)), rho=round(float(spearmanr(g.acquisition_score, g.gap_eV)[0]), 3))
                                           for k, g in rank.items()},
        note="written after the labels were known; the comparison with the earlier labels of the node was not planned")
    return dict(table=t, summary=summ, node=node, numbers=numbers)


# --------------------------------------------------------------------------- 2. batches allowed by the caps
def feasible_by_treatment() -> pd.DataFrame:
    pool = pd.read_csv(POOL / "pool_outcomes.csv")
    caps = {k: v for k, v in json.load(open(ROOT / "data/al/iter2/selection_rules.json")).items() if k.startswith("max_per")}
    met, top, sub = pool.metal.values, pool.topology.values, pool.substituent.values
    lab, sel = pool.label.values.astype(bool), pool.selected.values.astype(bool)
    fin = pool.finished_within_budget.values.astype(bool)
    gap = pool.gap_eV.values
    ctrl = control_gaps()
    g_ctrl = pool.set_index("name").gap_eV.copy()
    g_ctrl.update(ctrl[ctrl.index.isin(g_ctrl.index)])
    g_ctrl = g_ctrl.values
    treat = {"Budget as planned (labels finished within it)": lab & fin & (gap < 0.5),
             "Completed pool, labels as archived": lab & (gap < 0.5),
             "Completed pool, control solutions": lab & (g_ctrl < 0.5)}
    dist = {k: Counter() for k in treat}
    for c in itertools.combinations(range(len(pool)), N_BATCH):
        c = list(c)
        if (max(Counter(met[c]).values()) > caps["max_per_metal"] or max(Counter(top[c]).values()) > caps["max_per_topology"]
                or max(Counter(sub[c]).values()) > caps["max_per_substituent"]):
            continue
        for k, h in treat.items():
            dist[k][int(h[c].sum())] += 1
    rows = []
    for k, h in treat.items():
        K, s, tot = int(h.sum()), int(h[sel].sum()), sum(dist[k].values())
        rv = hypergeom(len(pool), K, N_BATCH)
        rows.append(dict(treatment=k, hits_in_pool=K, hits_in_selected_batch=s, expected_random_batch=rv.mean(),
                         prob_random_at_least_selected=float(rv.sf(s - 1)), prob_random_at_most_selected=float(rv.cdf(s)),
                         batches_allowed_by_caps=tot, mean_hits_allowed_batches=sum(a * b for a, b in dist[k].items()) / tot,
                         share_allowed_with_more_hits=sum(v for a, v in dist[k].items() if a > s) / tot,
                         share_allowed_with_fewer_hits=sum(v for a, v in dist[k].items() if a < s) / tot,
                         distribution="; ".join(f"{a}: {b}" for a, b in sorted(dist[k].items()))))
    t = pd.DataFrame(rows)
    write(t.round(6), POOL / "cap_feasible_batches_by_treatment.csv")
    return t


# --------------------------------------------------------------------------- 3. forces at the labels
def label_forces(lab: pd.DataFrame) -> pd.DataFrame:
    sp = pd.read_csv(CHK / "spin_state_moments.csv")
    f_open = sp[sp.label.astype(bool)].set_index("name").fmax_eV_A
    t = lab[["name", "framework", "linker", "iteration", "start", "gap_eV", "static_fmax", "relax_converged_ionic",
             "relax_stopped"]].copy()
    t["fmax_eV_A"] = t.name.map(f_open).where(t.name.isin(f_open.index), t.static_fmax)
    same = (t.start == "fm-start") & t.name.isin(f_open.index)      # the two records agree where they are the same run
    assert (t.fmax_eV_A[same] - t.static_fmax[same]).abs().max() < 2e-3
    t["relax_stopped"] = t.relax_stopped.astype(str).str.lower().eq("true")
    t = t.drop(columns="static_fmax")
    t["o"] = t.framework.map(ORDER)
    t = t.sort_values(["o", "iteration", "name"]).drop(columns="o")
    write(t.round(6), CHK / "label_forces.csv")
    return t


# --------------------------------------------------------------------------- raw outputs
def run_folder(raw: Path, name: str, it: int, start: str) -> Path:
    base = raw / (f"iter{it}" if it < 3 else "pool_completion")
    if start == "afmbs-start":
        return base / name / "static_bs"
    if start in ("afm-start", "afm2-start"):
        return base / f"{name}__{start.split('-')[0]}" / "static"
    return base / name / "static"


# --------------------------------------------------------------------------- 4. one occupation threshold
def projection_convention(raw: Path, lab: pd.DataFrame):
    """The archived routine (mofal.pdos.band_edge_projection) takes the band edges from pymatgen, which
    counts a state as occupied above an occupation of 1e-8, and then sums the states above and below an
    occupation of 0.5. Here the projection is repeated with one threshold for both steps, 1e-8 (A) or
    0.5 (B), and with the states limited to the window on both sides."""
    from pymatgen.io.vasp import Vasprun

    from mofal.pdos import GROUPS, site_groups

    rows = []
    for r in lab.itertuples():
        vr = Vasprun(str(run_folder(raw, r.name, r.iteration, r.start) / "vasprun.xml"), parse_projected_eigen=True,
                     parse_potcar_file=False)
        _, cbm_py, vbm_py, _ = vr.eigenvalue_band_properties
        groups = np.array(site_groups(vr.final_structure))
        w = np.array(vr.actual_kpoints_weights)
        E = {s: ev[..., 0] for s, ev in vr.eigenvalues.items()}
        O = {s: ev[..., 1] for s, ev in vr.eigenvalues.items()}

        def proj(vb, cb):
            out = {}
            for edge, masks in (("VB", vb), ("CB", cb)):
                acc = np.zeros((len(groups), 9))
                for s in E:
                    pe = vr.projected_eigenvalues[s]
                    for k in range(len(w)):
                        acc += w[k] * pe[k][masks[s][k]].sum(axis=0)
                for g in GROUPS:
                    out[f"{edge}_{g}"] = acc[groups == g].sum() / acc.sum()
            return out

        row = dict(name=r.name, framework=r.framework, linker=r.linker, start=r.start, gap_label_eV=r.gap_eV,
                   n_fractional_occupations=sum(int(((o > 1e-8) & (o < 1 - 1e-8)).sum()) for o in O.values()))
        same = True
        for win, tag in ((0.25, "w0p25"), (0.10, "w0p10")):
            a = proj({s: (O[s] > 0.5) & (E[s] >= vbm_py - win) for s in E}, {s: (O[s] <= 0.5) & (E[s] <= cbm_py + win) for s in E})
            for thr, conv in ((1e-8, "A"), (0.5, "B")):
                vbm = max(E[s][O[s] > thr].max() for s in E)
                cbm = min(E[s][O[s] <= thr].min() for s in E)
                b = proj({s: (O[s] > thr) & (E[s] >= vbm - win) & (E[s] <= vbm) for s in E},
                         {s: (O[s] <= thr) & (E[s] <= cbm + win) & (E[s] >= cbm) for s in E})
                row[f"gap_{conv}_eV"] = cbm - vbm
                row[f"max_change_of_a_share_{conv}_{tag}"] = max(abs(a[k] - b[k]) for k in a)
                for edge in ("VB", "CB"):
                    ka = max(GROUPS, key=lambda g: a[f"{edge}_{g}"])
                    kb = max(GROUPS, key=lambda g: b[f"{edge}_{g}"])
                    same &= ka == kb
                    if tag == "w0p25":
                        row[f"{edge}_largest_archived"] = f"{ka} {a[f'{edge}_{ka}']:.2f}"
                        row[f"{edge}_largest_{conv}"] = f"{kb} {b[f'{edge}_{kb}']:.2f}"
        row["largest_group_unchanged"] = same
        rows.append(row)
        print("projection", r.name, flush=True)
    t = pd.DataFrame(rows)
    t.insert(5, "threshold_A", 1e-8)
    t.insert(6, "threshold_B", 0.5)
    write(t.round(6), CHK / "projection_convention.csv")


# --------------------------------------------------------------------------- 5. geometry of the labels
def label_geometry(raw: Path, lab: pd.DataFrame):
    from ase.geometry.dimensionality import analyze_dimensionality
    from ase.io import read
    from ase.neighborlist import natural_cutoffs, neighbor_list

    def describe(atoms, mult=1.15):
        """Two atoms are neighbours when their distance is below `mult` times the sum of their covalent radii."""
        dim = analyze_dimensionality(atoms, method="RDA")[0]
        i, j, d = neighbor_list("ijd", atoms, cutoff=natural_cutoffs(atoms, mult=mult))
        s = np.array(atoms.get_chemical_symbols())
        met = [k for k, x in enumerate(s) if x in METALS]
        cn_o = sorted(int(((i == k) & (s[j] == "O")).sum()) for k in met)
        mn = [(k, dd) for k, kk, dd in zip(i, j, d) if s[k] in METALS and s[kk] == "N"]
        return dim.dimtype, cn_o, len(mn), (min(x[1] for x in mn) if mn else np.nan)

    rows = []
    for r in lab.itertuples():
        built = read(ROOT / "data/catalogue/cifs" / f"{r.name}.cif")
        final = read(run_folder(raw, r.name, r.iteration, r.start) / "POSCAR")
        d0, o0, n0, _ = describe(built)
        d1, o1, n1, dmn = describe(final)
        rows.append(dict(name=r.name, framework=r.framework, linker=r.linker, iteration=r.iteration,
                         dimensionality_built=d0, dimensionality_label=d1,
                         metal_O_neighbours_built=" ".join(map(str, o0)), metal_O_neighbours_label=" ".join(map(str, o1)),
                         metal_N_bonds_built=n0, metal_N_bonds_label=n1, shortest_metal_N_label_A=dmn,
                         volume_change_pct=100 * (final.get_volume() / built.get_volume() - 1),
                         coordination_changed=(o0 != o1) or (n0 != n1),
                         **{f"coordination_changed_factor_{str(m).replace('.', 'p')}": describe(built, m)[1:3] != describe(final, m)[1:3]
                            for m in (1.10, 1.25)}))
    t = pd.DataFrame(rows)
    t["o"] = t.framework.map(ORDER)
    t = t.sort_values(["o", "iteration", "name"]).drop(columns="o")
    write(t.round(4), CHK / "label_geometry_coordination.csv")


# --------------------------------------------------------------------------- tables of the Supporting Information
def si_tables(nb: dict, feas: pd.DataFrame, forces: pd.DataFrame):
    f2 = "{:.2f}".format
    s = nb["summary"]
    write(pd.DataFrame({"Estimate": s.description, "n": s.n, "MAE, all (eV)": s.MAE_all_eV.map(f2),
                        "MAE, Fe, Co, Cu (eV)": s.MAE_Fe_Co_Cu_eV.map(f2), "MAE, Zn4O (eV)": s.MAE_Zn4O_eV.map(f2),
                        "Bias, all (eV)": s.bias_all_eV.map("{:+.2f}".format),
                        "Closer than the final model": [("–" if e == "mu_iter3" else f"{c} of {n}")
                                                        for e, c, n in zip(s.estimate, s.closer_than_final_model, s.n)]}),
          TAB / "table_S34_same_set_predictions.csv")
    n = nb["node"]
    write(pd.DataFrame({"Node": n.framework, "Earlier labels": n.earlier_labels, "Later labels": n.later_labels,
                        "Mean of the earlier labels (eV)": n.mean_earlier_eV.map(f2),
                        "MAE of that mean (eV)": n.MAE_node_mean_eV.map(f2), "MAE, final model (eV)": n.MAE_final_model_eV.map(f2),
                        "MAE, model with QMOF only (eV)": n.MAE_qmof_only_model_eV.map(f2)}), TAB / "table_S35_node_baseline.csv")
    write(pd.DataFrame({"Way of counting": feas.treatment, "Hits in pool": feas.hits_in_pool,
                        "Hits in selected batch": feas.hits_in_selected_batch,
                        "Expected in a random batch of 8": feas.expected_random_batch.map(f2),
                        "P(random >= selected)": feas.prob_random_at_least_selected.map(f2),
                        "P(random <= selected)": feas.prob_random_at_most_selected.map(f2),
                        "Mean over the batches allowed by the caps": feas.mean_hits_allowed_batches.map(f2),
                        "Allowed batches with more hits": feas.share_allowed_with_more_hits.map("{:.1%}".format),
                        "Allowed batches with fewer hits": feas.share_allowed_with_fewer_hits.map("{:.1%}".format)}),
          TAB / "table_S36_cap_feasible_by_treatment.csv")
    g = forces.groupby("framework", sort=False)
    t = pd.DataFrame({"Framework": list(g.groups), "Labels": g.size().values,
                      "Smallest (eV/Å)": g.fmax_eV_A.min().map(f2).values, "Median (eV/Å)": g.fmax_eV_A.median().map(f2).values,
                      "Largest (eV/Å)": g.fmax_eV_A.max().map(f2).values,
                      "Labels above 0.05 eV/Å": g.fmax_eV_A.apply(lambda x: int((x > 0.05).sum())).values,
                      "Labels above 0.25 eV/Å": g.fmax_eV_A.apply(lambda x: int((x > 0.25).sum())).values,
                      "Relaxation stopped by hand": g.relax_stopped.sum().astype(int).values})
    tot = pd.DataFrame([{"Framework": "All", "Labels": len(forces), "Smallest (eV/Å)": f2(forces.fmax_eV_A.min()),
                         "Median (eV/Å)": f2(forces.fmax_eV_A.median()), "Largest (eV/Å)": f2(forces.fmax_eV_A.max()),
                         "Labels above 0.05 eV/Å": int((forces.fmax_eV_A > 0.05).sum()),
                         "Labels above 0.25 eV/Å": int((forces.fmax_eV_A > 0.25).sum()),
                         "Relaxation stopped by hand": int(forces.relax_stopped.sum())}])
    write(pd.concat([t, tot], ignore_index=True), TAB / "table_S37_label_forces.csv")
    p = CHK / "projection_convention.csv"
    if p.exists():
        q = pd.read_csv(p)
        q = q[q.n_fractional_occupations > 0].copy()
        q["o"] = q.framework.map(ORDER)
        q = q.sort_values(["o", "gap_label_eV"])
        f3 = "{:.3f}".format        # three decimals: with two, 0.014 and 0.006 eV would both read 0.01
        write(pd.DataFrame({"Framework": q.framework, "Linker": q.linker, "Gap of the label (eV)": q.gap_label_eV.map(f3),
                            "Gap, threshold 0.5 (eV)": q.gap_B_eV.map(f3),
                            "States with fractional occupation": q.n_fractional_occupations,
                            "Largest change of a share, window 0.25 eV": q[["max_change_of_a_share_A_w0p25", "max_change_of_a_share_B_w0p25"]].max(axis=1).map(f2),
                            "Largest change of a share, window 0.10 eV": q[["max_change_of_a_share_A_w0p10", "max_change_of_a_share_B_w0p10"]].max(axis=1).map(f2),
                            "Largest group unchanged": q.largest_group_unchanged.map({True: "yes", False: "no"})}),
              TAB / "table_S38_projection_convention.csv")
    p = CHK / "label_geometry_coordination.csv"
    if p.exists():
        c = pd.read_csv(p)

        def counts(text):
            k = Counter(text.split())
            return ", ".join(f"{v} × {a}" for a, v in sorted(k.items()))

        rows = []
        for fam, g in c.groupby("framework", sort=False):
            if g.coordination_changed.any():
                for r in g.sort_values("name").itertuples():
                    rows.append([fam, r.linker, 1, r.dimensionality_label, counts(r.metal_O_neighbours_built),
                                 counts(r.metal_O_neighbours_label), int(r.metal_N_bonds_label), f"{r.volume_change_pct:+.1f}"])
            else:
                assert g.metal_O_neighbours_built.map(counts).nunique() <= 2
                o0 = sorted(set(" ".join(g.metal_O_neighbours_built).split()))
                o1 = sorted(set(" ".join(g.metal_O_neighbours_label).split()))
                rows.append([fam, "all", len(g), "; ".join(sorted(set(g.dimensionality_label))), "all " + ", ".join(o0),
                             "all " + ", ".join(o1), int(g.metal_N_bonds_label.max()),
                             f"{g.volume_change_pct.min():+.1f} to {g.volume_change_pct.max():+.1f}"])
        write(pd.DataFrame(rows, columns=["Framework", "Linker", "Labels", "Dimensionality of the label geometry",
                                          "O neighbours of the metal atoms, as built", "O neighbours of the metal atoms, label geometry",
                                          "Metal–N bonds, label geometry", "Volume change (%)"]),
              TAB / "table_S39_label_geometry.csv")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=None, help="folder with iter0, iter1, iter2 and pool_completion of the Zenodo record")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    lab = labels()
    if args.raw:
        label_geometry(Path(args.raw), lab)
        projection_convention(Path(args.raw), lab)
    nb = node_baseline(lab)
    feas = feasible_by_treatment()
    forces = label_forces(lab)
    numbers = dict(nb["numbers"])
    numbers["forces"] = dict(labels=int(len(forces)), above_0p05_eV_A=int((forces.fmax_eV_A > 0.05).sum()),
                             above_0p25_eV_A=int((forces.fmax_eV_A > 0.25).sum()),
                             at_or_below_0p05_eV_A=int((forces.fmax_eV_A <= 0.05).sum()),
                             relaxation_stopped_by_hand=int(forces.relax_stopped.sum()),
                             largest_eV_A=round(float(forces.fmax_eV_A.max()), 3), framework_of_the_largest=str(forces.name[forces.fmax_eV_A.idxmax()]))
    for f, key in (("projection_convention.csv", "projection"), ("label_geometry_coordination.csv", "geometry")):
        if (CHK / f).exists():
            q = pd.read_csv(CHK / f)
            if key == "projection":
                frac = q[q.n_fractional_occupations > 0]
                cols = [c for c in q.columns if c.startswith("max_change_of_a_share")]
                numbers[key] = dict(labels=int(len(q)), labels_with_fractional_occupations=int(len(frac)),
                                    largest_change_of_a_share_window_0p25=round(float(q[[c for c in cols if c.endswith("w0p25")]].max().max()), 3),
                                    largest_change_of_a_share_window_0p10=round(float(q[[c for c in cols if c.endswith("w0p10")]].max().max()), 3),
                                    largest_change_without_fractional_occupations=round(float(q.loc[q.n_fractional_occupations == 0, cols].max().max()), 6),
                                    labels_whose_largest_group_changes=int((~q.largest_group_unchanged.astype(bool)).sum()))
            else:
                numbers[key] = dict(labels=int(len(q)), three_dimensional=int((q.dimensionality_label == "3D").sum()),
                                    neighbour_criterion="distance below 1.15 times the sum of the covalent radii (ASE natural_cutoffs)",
                                    coordination_changed=sorted(q.name[q.coordination_changed.astype(bool)]),
                                    coordination_changed_factor_1p10=sorted(q.name[q.coordination_changed_factor_1p1.astype(bool)]),
                                    coordination_changed_factor_1p25=sorted(q.name[q.coordination_changed_factor_1p25.astype(bool)]))
    (CHK / "closing_numbers.json").write_text(json.dumps(numbers, indent=1) + "\n", encoding="utf-8")
    si_tables(nb, feas, forces)
    pd.set_option("display.width", 250)
    print(nb["summary"].drop(columns="estimate").round(3).to_string(index=False))
    print("\n" + nb["node"].round(3).to_string(index=False))
    print("\n" + feas.drop(columns="distribution").round(3).to_string(index=False))
    print("\n" + json.dumps({k: numbers[k] for k in numbers if k not in ("MAE_eV", "MAE_Fe_Co_Cu_eV", "MAE_Zn4O_eV")}, indent=1))


if __name__ == "__main__":
    main()
