#!/usr/bin/env python3
"""Checks added after the internal reviews of 22 December 2026.

They do not change any label. They add what the reviews asked to see next to the labels:

  1. the spin state of every static run of an open-shell framework, read atom by atom
     (needs the raw outputs, --raw);
  2. the band-edge character of the 18 labels of the completed pool (needs --raw);
  3. the batches of 8 from the pool of iteration 2 that satisfy the caps of that iteration,
     and the hits they contain;
  4. the comparison of the selected batch with random selection under other ways of counting;
  5. the model against the QMOF median gap of the metal, by metal;
  6. the range of the gaps per family over all 36 labels.

Usage:  python scripts/31_review_checks.py                    (parts 3 to 6)
        python scripts/31_review_checks.py --raw /path/to/raw (all parts)
        raw/iter0, raw/iter1, raw/iter2 and raw/pool_completion are the four archives of the
        Zenodo record, unpacked.
Output: results/checks/spin_state_moments.csv, results/pool_completion/pool_band_edges.csv,
        results/pool_completion/cap_feasible_batches.csv, results/pool_completion/pool_sensitivity.csv,
        results/revision/baseline_by_metal.csv, results/checks/family_gap_ranges_all_labels.csv,
        results/checks/review_numbers.json, results/tables/table_S26 to table_S30
        (S26 batches allowed by the caps, S27 other ways of counting, S28 spin states, S29 model
        against the median of the metal, S30 band edges of the later labels).
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
CHK, POOL, REV, TAB = (ROOT / "results/checks", ROOT / "results/pool_completion", ROOT / "results/revision",
                       ROOT / "results/tables")
METALS = ("Mn", "Fe", "Co", "Ni", "Cu")
LINKER = {("short", "H"): "BDC", ("short", "NH2"): "NH2-BDC", ("short", "Nring1"): "N-ring-BDC",
          ("short", "F4"): "F4-BDC", ("long", "H"): "BPDC", ("long", "F8"): "F8-BPDC",
          ("long", "Nring1"): "N-ring-BPDC", ("long", "Nring2"): "N2-ring-BPDC"}
FAMILY = {"bcu": "{m}4 bcu", "cds": "{m}2 cds", "pcu": "Zn4O pcu"}
N_BATCH = 8


def display(name: str) -> tuple[str, str]:
    """('Cu2 cds', 'F4-BDC') from 'cds__Cu-N409__short-F4'."""
    topo, node, link = name.split("__")[:3]
    length, sub = link.split("-", 1)
    return FAMILY[topo].format(m=node.split("-")[0]), LINKER[(length, sub)]


def write(df: pd.DataFrame, path: Path, **kw):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n", encoding="utf-8", **kw)


# --------------------------------------------------------------------------- 1. spin states
def run_folder(raw: Path, name: str, it: int, start: str) -> Path:
    base = raw / (f"iter{it}" if it < 3 else "pool_completion")
    if start == "afmbs-start":
        return base / name / "static_bs"
    if start in ("afm-start", "afm2-start"):
        return base / f"{name}__{start.split('-')[0]}" / "static"
    return base / name / "static"


def site_moments(outcar: Path) -> list[float]:
    """Total moment of every atom, from the last 'magnetization (x)' block of an OUTCAR."""
    txt = outcar.read_text(errors="ignore")
    blk = txt[txt.rindex("magnetization (x)"):].splitlines()[4:]
    out = []
    for line in blk:
        p = line.split()
        if not p or p[0].startswith("-"):
            if out:
                break
            continue
        out.append(float(p[-1]))
    return out


def last_fmax(outcar: Path) -> float:
    """Largest force on an atom (eV/A) in the last TOTAL-FORCE block of an OUTCAR, as scripts/08_parse_dft.py reads it."""
    blocks = re.findall(r"TOTAL-FORCE \(eV/Angst\)\n -+\n(.*?)\n -+", outcar.read_text(errors="ignore"), re.S)
    if not blocks:
        return float("nan")
    f = np.array([[float(x) for x in line.split()[3:6]] for line in blocks[-1].strip().splitlines()])
    return float(np.linalg.norm(f, axis=1).max())


def classify(structure, moments) -> tuple[str, str, list[float]]:
    """State of a static run from the moments of its metal atoms.

    Paddlewheel frameworks hold two M2 units per cell. Each unit is non-magnetic (both atoms below
    0.15 muB), antiferromagnetic (opposite signs) or ferromagnetic (same sign). The state is uniform
    when the units are alike and their moments agree within 0.5 muB; otherwise it is 'mixed'.
    """
    idx = [i for i, s in enumerate(structure.species) if str(s) in METALS]
    m = [moments[i] for i in idx]
    mag = np.abs(m)
    if mag.max() < 0.15:
        return "NM (low spin)", "all metal moments below 0.15 muB", m
    spread = mag.max() - mag.min()
    if len(idx) == 4:                                   # two M2 units: pair every metal with its nearest metal
        dm = structure.distance_matrix[np.ix_(idx, idx)] + np.eye(4) * 1e3
        a = 0
        b = int(dm[a].argmin())
        units = [(a, b), tuple(i for i in range(4) if i not in (a, b))]
        kinds = []
        for i, j in units:
            if max(mag[i], mag[j]) < 0.15:
                kinds.append("non-magnetic")
            elif m[i] * m[j] < 0:
                kinds.append("antiferromagnetic")
            else:
                kinds.append("ferromagnetic")
        if kinds[0] == kinds[1] and spread < 0.5:
            state = {"antiferromagnetic": "AFM", "ferromagnetic": "FM"}[kinds[0]]
            return state, f"both M2 units {kinds[0]}, {mag.mean():.2f} muB per metal", m
        if kinds[0] != kinds[1]:
            return "mixed", f"one M2 unit {kinds[0]}, one {kinds[1]}", m
        return "mixed", f"both M2 units {kinds[0]}, moments from {mag.min():.2f} to {mag.max():.2f} muB", m
    if spread < 0.5 and (np.sign(m) == np.sign(m[0])).all():
        return "FM", f"all {len(m)} metal atoms parallel, {mag.mean():.2f} muB per metal", m
    low = int((mag < mag.max() - 0.5).sum())
    return "mixed", f"{low} of {len(m)} metal atoms with a lower moment ({mag.min():.2f} against {mag.max():.2f} muB)", m


def spin_states(raw: Path):
    from pymatgen.io.vasp import Poscar
    runs = []
    main = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    main = main[~main.name.str.contains("__afm")]
    for r in pd.read_csv(ROOT / "data/dft/spin_solutions.csv").itertuples():
        it = int(main.set_index("name").iteration[r.name])
        runs.append((r.name, it, r.start, r.gap_eV, r.total_magnetization, bool(r.scf_converged)))
    for r in main[main.label_ok & main.metal.isin(METALS) & main.spin_solution.isna()].itertuples():
        runs.append((r.name, int(r.iteration), "fm-start", r.gap_eV, r.total_magnetization, True))
    for r in pd.read_csv(ROOT / "data/dft/pool_completion_spin_solutions.csv").itertuples():
        runs.append((r.name, 3, r.start, r.gap_eV, r.total_magnetization, bool(r.scf_converged)))
    labels = {}
    for f, it_fix in (("data/dft/dft_results.csv", None), ("data/dft/pool_completion_results.csv", 3)):
        d = pd.read_csv(ROOT / f)
        for r in d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")].itertuples():
            labels[r.name] = r.spin_solution if isinstance(r.spin_solution, str) else "fm-start"
    rows = []
    for name, it, start, gap, mtot, conv in runs:
        d = run_folder(raw, name, it, start)
        s = Poscar.from_file(str(d / "POSCAR")).structure
        state, detail, m = classify(s, site_moments(d / "OUTCAR"))
        fam, link = display(name)
        rows.append(dict(name=name, framework=fam, linker=link, set="pool completion" if it == 3 else f"iteration {it}",
                         start=start, label=labels.get(name) == start, scf_converged=conv, gap_eV=round(gap, 4),
                         total_magnetization=round(mtot, 2), metal_moments=" ".join(f"{x:+.2f}" for x in m),
                         state=state if conv else f"{state} (SCF not converged)", detail=detail,
                         fmax_eV_A=round(last_fmax(d / "OUTCAR"), 3)))      # force at this solution, not at the ferromagnetic start
    t = pd.DataFrame(rows)
    write(t, CHK / "spin_state_moments.csv")
    lab = t[t.label]
    print(f"spin states: {len(t)} static runs, {len(lab)} label runs, {int((lab.state == 'mixed').sum())} labels in a mixed state")
    print(lab[lab.state == "mixed"][["framework", "linker", "set", "gap_eV", "metal_moments", "detail"]].to_string(index=False))
    return t


# --------------------------------------------------------------------------- 2. band edges of the later labels
def pool_band_edges(raw: Path):
    from mofal.pdos import band_edge_projection
    d = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    rows = []
    for r in d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")].itertuples():
        sol = r.spin_solution if isinstance(r.spin_solution, str) else "fm-start"
        bp = band_edge_projection(run_folder(raw, r.name, 3, sol) / "vasprun.xml", window=0.25)
        fam, link = display(r.name)
        rows.append(dict(name=r.name, framework=fam, linker=link, spin_solution=sol, **bp))
        print("  band edges", r.name, f"VB metal d {bp['VB_metal_d']:.2f}  CB metal d {bp['CB_metal_d']:.2f}", flush=True)
    write(pd.DataFrame(rows), POOL / "pool_band_edges.csv", float_format="%.4f")


# --------------------------------------------------------------------------- 3. batches allowed by the caps
def feasible_batches(pool: pd.DataFrame, caps: dict) -> dict:
    met, top, sub = pool.metal.values, pool.topology.values, pool.substituent.values
    gap, lab, sel = pool.gap_eV.values, pool.label.values, pool.selected.values
    h05, h1 = lab & (gap < 0.5), lab & (gap < 1.0)
    n = len(pool)
    dist = {"gap_lt_0p5": Counter(), "gap_lt_1": Counter(), "accepted_label": Counter()}
    compo = Counter()
    n_feasible = 0
    for c in itertools.combinations(range(n), N_BATCH):
        c = list(c)
        if max(Counter(met[c]).values()) > caps["max_per_metal"]:
            continue
        if max(Counter(top[c]).values()) > caps["max_per_topology"]:
            continue
        if max(Counter(sub[c]).values()) > caps["max_per_substituent"]:
            continue
        n_feasible += 1
        dist["gap_lt_0p5"][int(h05[c].sum())] += 1
        dist["gap_lt_1"][int(h1[c].sum())] += 1
        dist["accepted_label"][int(lab[c].sum())] += 1
        compo[tuple(sorted(Counter(f"{m} {t}" for m, t in zip(met[c], top[c])).items()))] += 1
    chosen = {"gap_lt_0p5": int(h05[sel].sum()), "gap_lt_1": int(h1[sel].sum()), "accepted_label": int(lab[sel].sum())}
    rows, summary = [], {"n_batches_of_8": math.comb(n, N_BATCH), "n_satisfying_caps": n_feasible, "caps": caps,
                         "compositions": [dict(k) for k in compo]}
    for key, d in dist.items():
        tot = sum(d.values())
        mean = sum(k * v for k, v in d.items()) / tot
        le = sum(v for k, v in d.items() if k <= chosen[key]) / tot
        ge = sum(v for k, v in d.items() if k >= chosen[key]) / tot
        summary[key] = dict(mean=round(mean, 3), selected=chosen[key], share_with_at_most_selected=round(le, 3),
                            share_with_at_least_selected=round(ge, 3), distribution={str(k): v for k, v in sorted(d.items())})
        for k, v in sorted(d.items()):
            rows.append(dict(outcome=key, hits=k, batches=v, share=round(v / tot, 3), selected_batch="yes" if k == chosen[key] else ""))
    write(pd.DataFrame(rows), POOL / "cap_feasible_batches.csv")
    return summary


# --------------------------------------------------------------------------- 4. other ways of counting
def sensitivity(pool: pd.DataFrame, mixed: set[str]) -> pd.DataFrame:
    log = pd.read_csv(ROOT / "data/dft/pool_completion_compute_log.csv")
    log = log[log.wall_h > 0].sort_values(["structure", "start"])
    second = set(log.groupby("structure").filter(lambda g: g.state.iloc[0] == "TIMEOUT").structure)
    hit = (pool.label & (pool.gap_eV < 0.5)).values.copy()
    sel = pool.selected.values
    name = pool.name.values

    def row(what, h, note):
        K, k = int(h.sum()), int(h[sel].sum())
        return dict(treatment=what, hits_in_pool=K, hits_in_selected_batch=k, expected_random_batch=round(N_BATCH * K / len(pool), 2),
                    prob_random_at_least_as_good=round(float(hypergeom.sf(k - 1, len(pool), K, N_BATCH)), 2), note=note)
    budget = pool.finished_within_budget.values
    one = np.array([n not in second for n in name])
    fe = np.array([n == "cds__Fe-N355__short-NH2" for n in name])
    mx = np.array([n in mixed for n in name])
    rows = [row("as computed, complete pool", hit, "Table S23"),
            row("budget fixed beforehand", hit & budget, "frameworks finished after 12,000 core-hours count as no label (Table S23)"),
            row("one walltime period for every framework", hit & one,
                f"the {len(second)} frameworks of the completion that needed a second period count as no label, as the selected Fe2 NH2-BDC did"),
            row("selected Fe2 NH2-BDC counted as a hit", hit | fe, "all six labelled Fe2 frameworks of the pool are below 0.5 eV"),
            row("labels in a mixed spin state not counted as hits", hit & ~mx, "Table S28"),
            row("both of the last two", (hit | fe) & ~mx, "")]
    t = pd.DataFrame(rows)
    write(t, POOL / "pool_sensitivity.csv")
    return t, sorted(second)


# --------------------------------------------------------------------------- 5. model against the median of the metal
def baseline_by_metal() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Returns the table as archived (three decimals) and the same table at full precision. The tables
    of the Supporting Information are rounded once, from the full precision (a value rounded to three
    decimals and then to two can end one unit of the last digit away from the value rounded once)."""
    med = pd.read_csv(REV / "qmof_metal_medians.csv").set_index("primary_metal").QMOF_median_gap_eV
    d = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    d = d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")].copy()
    d["mu"] = [pd.read_csv(ROOT / f"data/al/iter{int(k)}/predictions.csv").set_index("name").mu[n] for n, k in zip(d.name, d.iteration)]
    d["median"] = d.metal.map(med)
    d["set"] = "18 labels of the three iterations"
    p = pd.read_csv(ROOT / "data/al/pool_completion/predictions_before_dft.csv").set_index("name")
    q = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    q = q[q.label_ok.astype(bool) & ~q.name.str.contains("__afm")].copy()
    q["mu"], q["median"], q["set"] = q.name.map(p.mu_iter2), q.name.map(p.qmof_metal_median), "18 labels of the completed pool"
    rows = []
    for s, g in pd.concat([d, q]).groupby("set", sort=False):
        groups = [(m, g[g.metal == m]) for m in ("Co", "Cu", "Fe", "Zn")] + [("Fe, Co, Cu", g[g.metal != "Zn"]), ("all", g)]
        for m, x in groups:
            rho = spearmanr(x.mu, x.gap_eV)[0] if x.mu.nunique() > 1 and len(x) > 2 else np.nan
            rows.append(dict(set=s, metal=m, n=len(x), MAE_model_eV=float((x.mu - x.gap_eV).abs().mean()),
                             bias_model_eV=float((x.mu - x.gap_eV).mean()),
                             MAE_metal_median_eV=float((x["median"] - x.gap_eV).abs().mean()),
                             bias_metal_median_eV=float((x["median"] - x.gap_eV).mean()),
                             spearman_model=np.nan if np.isnan(rho) else float(rho)))
    full = pd.DataFrame(rows)
    t = full.copy()
    for c in ("MAE_model_eV", "bias_model_eV", "MAE_metal_median_eV", "bias_metal_median_eV"):
        t[c] = t[c].round(3)
    t["spearman_model"] = t.spearman_model.round(2)
    write(t, REV / "baseline_by_metal.csv")
    return t, full


# --------------------------------------------------------------------------- 6. gap ranges per family
def family_ranges(mixed: set[str]) -> pd.DataFrame:
    a = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    b = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    d = pd.concat([a, b])
    d = d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")]
    d = d.assign(family=[display(n)[0] for n in d.name], mixed=d.name.isin(mixed))
    rows = []
    for fam, g in d.groupby("family"):
        u = g[~g.mixed]
        rows.append(dict(family=fam, n_labels=len(g), gap_min_eV=round(g.gap_eV.min(), 3), gap_max_eV=round(g.gap_eV.max(), 3),
                         n_uniform_spin_state=len(u), gap_min_uniform_eV=round(u.gap_eV.min(), 3), gap_max_uniform_eV=round(u.gap_eV.max(), 3),
                         labels_in_mixed_state="; ".join(f"{display(n)[1]} {x:.3f}" for n, x in zip(g[g.mixed].name, g[g.mixed].gap_eV))))
    t = pd.DataFrame(rows)
    write(t, CHK / "family_gap_ranges_all_labels.csv")
    return t


# --------------------------------------------------------------------------- tables of the Supporting Information
def si_tables(numbers: dict, base_full: pd.DataFrame):
    sp = pd.read_csv(CHK / "spin_state_moments.csv")
    lab = sp[sp.label | ((sp.name == "cds__Cu-N409__long-Nring1") & (sp.start == "afmbs-start"))].copy()
    order = {"Co4 bcu": 0, "Fe4 bcu": 1, "Cu2 cds": 2, "Co2 cds": 3, "Fe2 cds": 4}
    lab["o"] = lab.framework.map(order)
    lab = lab.sort_values(["o", "gap_eV"])
    write(pd.DataFrame({"Framework": lab.framework, "Linker": lab.linker,
                        "Set": lab.set.where(lab.label, lab.set + " (no label)"),
                        "Gap (eV)": lab.gap_eV.map("{:.2f}".format), "Start": lab.start.str.replace("-start", ""),
                        "M_tot (muB)": lab.total_magnetization.map(lambda x: f"{x + 0.0:.1f}".replace("-0.0", "0.0")),
                        "Metal moments (muB)": lab.metal_moments.str.replace("-0.00", "0.00").str.replace("+0.00", "0.00"),
                        "State": lab.state.str.replace("NM (low spin)", "NM")}), TAB / "table_S28_spin_states.csv")
    f = pd.read_csv(POOL / "cap_feasible_batches.csv")
    nm = {"gap_lt_0p5": "gap < 0.5 eV", "gap_lt_1": "gap < 1 eV", "accepted_label": "accepted label"}
    write(pd.DataFrame({"Outcome": f.outcome.map(nm), "Frameworks with the outcome in the batch": f.hits, "Batches": f.batches.map("{:,}".format),
                        "Share": f.share.map("{:.3f}".format), "Selected batch": f.selected_batch}), TAB / "table_S26_cap_feasible.csv")
    s = pd.read_csv(POOL / "pool_sensitivity.csv")
    write(pd.DataFrame({"Treatment": s.treatment, "Hits in pool": s.hits_in_pool, "Hits in selected batch": s.hits_in_selected_batch,
                        "Expected in a random batch of 8": s.expected_random_batch.map("{:.2f}".format),
                        "P(random >= selected)": s.prob_random_at_least_as_good.map("{:.2f}".format)}), TAB / "table_S27_pool_sensitivity.csv")
    b = base_full            # full precision: every cell of Table S29 is rounded once
    write(pd.DataFrame({"Labels": b.set, "Metal": b.metal, "n": b.n, "MAE model (eV)": b.MAE_model_eV.map("{:.2f}".format),
                        "Bias model (eV)": b.bias_model_eV.map("{:+.2f}".format),
                        "MAE QMOF median of the metal (eV)": b.MAE_metal_median_eV.map("{:.2f}".format),
                        "Bias median (eV)": b.bias_metal_median_eV.map("{:+.2f}".format),
                        "Spearman, model": [("–" if pd.isna(x) or n < 4 else f"{x:.2f}") for x, n in zip(b.spearman_model, b.n)]}),
          TAB / "table_S29_baseline_by_metal.csv")
    p = POOL / "pool_band_edges.csv"
    if p.exists():
        e = pd.read_csv(p)
        e["o"] = e.framework.map({"Zn4O pcu": 0, "Cu2 cds": 2, "Co2 cds": 3, "Fe2 cds": 4})
        e = e.sort_values(["o", "gap_eV"])
        cols = ["VB_metal", "VB_metal_d", "VB_oxo", "VB_Ocarb", "VB_linker", "CB_metal", "CB_metal_d", "CB_oxo", "CB_Ocarb", "CB_linker"]
        t = pd.DataFrame({"Framework": e.framework, "Linker": e.linker, "Gap (eV)": e.gap_eV.map("{:.2f}".format)})
        for c in cols:
            t[c.replace("_", " ").replace("oxo", "mu4-O").replace("Ocarb", "O_carb")] = e[c].map("{:.2f}".format)
        write(t, TAB / "table_S30_pool_band_edges.csv")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=None, help="folder with iter0, iter1, iter2 and pool_completion of the Zenodo record")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    if args.raw:
        spin_states(Path(args.raw))
        pool_band_edges(Path(args.raw))
    elif not (CHK / "spin_state_moments.csv").exists():
        sys.exit("results/checks/spin_state_moments.csv is missing: run once with --raw")
    sp = pd.read_csv(CHK / "spin_state_moments.csv")
    mixed = set(sp[sp.label & (sp.state == "mixed")].name)
    pool = pd.read_csv(POOL / "pool_outcomes.csv")
    caps = {k: v for k, v in json.load(open(ROOT / "data/al/iter2/selection_rules.json")).items() if k.startswith("max_per")}
    feas = feasible_batches(pool, caps)
    sens, second = sensitivity(pool, mixed)
    base, base_full = baseline_by_metal()
    fam = family_ranges(mixed)
    zn = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    zn = zn[zn.label_ok.astype(bool) & (zn.metal == "Zn")].gap_eV
    znew = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    znew = znew[znew.label_ok.astype(bool) & (znew.metal == "Zn")].gap_eV
    pp = pd.read_csv(POOL / "pool_predictions.csv").set_index(["group", "estimate"]).MAE_eV
    n_fecocu, n_zn = 15, 3
    lab = sp[sp.label]
    other = lab[lab.start != "fm-start"]          # labels taken from a broken symmetry or antiferromagnetic start
    numbers = dict(
        cap_feasible=feas, second_period_frameworks=second,
        labels_from_another_start_than_the_ferromagnetic_one=int(len(other)),
        largest_force_at_such_a_label_eV_A=float(other.fmax_eV_A.max()) if "fmax_eV_A" in other else None,
        framework_of_that_force=str(other.name[other.fmax_eV_A.idxmax()]) if "fmax_eV_A" in other else None,
        labels_in_mixed_spin_state=sorted(mixed),
        open_shell_labels=int(len(lab)), open_shell_labels_mixed=int((lab.state == "mixed").sum()),
        zn4o_mean_of_five_earlier_labels_eV=round(float(zn.mean()), 3),
        zn4o_MAE_of_that_mean_on_three_new_labels_eV=round(float((znew - zn.mean()).abs().mean()), 3),
        MAE_metal_median_plus_xtb_18_new_labels_eV=round(float((n_fecocu * pp[("Fe, Co, Cu", "qmof_metal_median")]
                                                                + n_zn * pp[("Zn4O", "xtb_prerelaxed")]) / (n_fecocu + n_zn)), 3),
        MAE_chemistry_rule_18_new_labels_eV=float(pp[("all", "chemistry_rule")]),
        collapsed_or_sheared_iterations_0_and_1="5 of 19", collapsed_or_sheared_pool_of_iteration_2="0 of 26")
    CHK.mkdir(parents=True, exist_ok=True)
    (CHK / "review_numbers.json").write_text(json.dumps(numbers, indent=1) + "\n", encoding="utf-8")
    si_tables(numbers, base_full)
    print(f"\nbatches of 8: {feas['n_batches_of_8']:,}; satisfying the caps: {feas['n_satisfying_caps']:,}")
    for k in ("gap_lt_0p5", "gap_lt_1", "accepted_label"):
        print(f"  {k}: {feas[k]}")
    print("\n" + sens.drop(columns="note").to_string(index=False))
    print("\n" + base.to_string(index=False))
    print("\n" + fam.to_string(index=False))


if __name__ == "__main__":
    main()
