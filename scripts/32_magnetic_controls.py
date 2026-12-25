#!/usr/bin/env python3
"""Magnetic controls at fixed geometry, and the second walltime period of one relaxation.

docs/MAGNETIC_CONTROLS_PLAN.md fixes the frameworks, the initial moments and the way the results
are read, before any of these calculations is run. Nothing here changes a label of the study:
data/dft/dft_results.csv and data/dft/pool_completion_results.csv are not touched.

Part A. Five labels come from a spin state that is not uniform over the cell, and one framework
has no label because its reference static run did not converge (results/checks/
spin_state_moments.csv). For each of them, static runs at the geometry of the label are started
from initial moments that were not used before. A seventh framework, whose label is a uniform
antiferromagnetic state, is a positive control of the new seeds.

Part B. The selected Fe2 framework with NH2-BDC of iteration 2 had one walltime period; the 18
frameworks computed afterwards were allowed two. Part B gives it the second period.

Usage
    python scripts/32_magnetic_controls.py --prepare --raw RAW   inputs -> runs/magnetic_controls, runs/budget_control
    python scripts/32_magnetic_controls.py --parse RESULTS [--cluster Grace|FASTER]
                                                                 finished branches -> data/dft/magnetic_controls.csv
    python scripts/32_magnetic_controls.py --parse-budget RESULTS   part B -> data/dft/budget_control_results.csv
    python scripts/32_magnetic_controls.py --sacct FILE [--cluster Grace|FASTER]
                                                                 accounting of the jobs -> data/dft/magnetic_controls_compute_log.csv
    python scripts/32_magnetic_controls.py                       analysis -> results/magnetic_controls/
RAW holds iter0, iter1, iter2 and pool_completion of the Zenodo record, unpacked.
The same inputs may be run on two clusters (replicates; section "Deviations" of the plan). --parse
keeps the rows of the other cluster, and every run is reported.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
RUNS, BUDGET = ROOT / "runs/magnetic_controls", ROOT / "runs/budget_control"
OUT = ROOT / "results/magnetic_controls"
TABLE = ROOT / "data/dft/magnetic_controls.csv"
B_TABLE = ROOT / "data/dft/budget_control_results.csv"
LOG = ROOT / "data/dft/magnetic_controls_compute_log.csv"
RADICAL = 0.3                 # muB on a non-metal atom: a solution with more is not a label (scripts/08_parse_dft.py)
BUDGET_CORE_H = 3000          # core-hours, docs/MAGNETIC_CONTROLS_PLAN.md
DE_MIN = 1e-3                 # eV per cell: a solution replaces another only if it is lower by more than this (scripts/08_parse_dft.py)
ALLOWED = {"SYSTEM", "MAGMOM", "ISYM", "ISTART", "ICHARG", "NUPDOWN", "LCHARG"}   # INCAR tags that may differ from the label run

# framework, archive, tier, what it is, branches. Metal atoms are the first atoms of the POSCAR; in the
# cds frameworks the two M2 units are atoms (1, 2) and (3, 4) (checked in prepare()).
CU = {"afm_ud_du_m1": dict(metal=[1, -1, -1, 1], why="antiparallel in both units, other relative orientation of the units, magnitude 1"),
      "afm_ud_ud_m1": dict(metal=[1, -1, 1, -1], why="pattern of the earlier broken symmetry start, magnitude 1 instead of 2"),
      "afm_ud_du_m1_O": dict(metal=[1, -1, -1, 1], oxygen=0.1, why="as afm_ud_du_m1, with 0.1 muB of the same sign on the four O atoms bound to each Cu")}
FRAMEWORKS = [
    dict(name="cds__Cu-N409__short-F4", set="iter1", tier=1, role="label of iteration 1, mixed state",
         branches=CU, walltime="02:00:00", est=15),
    dict(name="bcu__Co-N35__short-F4", set="iter0", tier=1, role="label of iteration 0, one low spin Co of eight",
         branches={"fm_m4": dict(metal=[4] * 8, why="ferromagnetic start with 4 muB per Co instead of 3"),
                   "hs_nup24": dict(metal=[3] * 8, nupdown=24, why="first step with the total moment fixed at 24 muB, then released")},
         walltime="06:00:00", est=85),
    dict(name="cds__Cu-N409__short-H", set="pool_completion", tier=1, role="positive control: label is antiferromagnetic in both units",
         branches={k: CU[k] for k in ("afm_ud_du_m1", "afm_ud_ud_m1")}, walltime="02:00:00", est=13),
    dict(name="cds__Cu-N409__long-Nring2", set="pool_completion", tier=2, role="label of the completed pool, mixed state",
         branches=CU, walltime="08:00:00", est=120),
    dict(name="cds__Co-N317__long-Nring1", set="pool_completion", tier=2, role="label of the completed pool, mixed state",
         branches={"nm": dict(metal=[0] * 4, why="start without moments: the non-magnetic state is the lowest in the other seven Co2 frameworks"),
                   "fm_m1": dict(metal=[1] * 4, why="ferromagnetic start with 1 muB per Co, the moment of the uniform low spin solution"),
                   "afm_ud_ud_m1": dict(metal=[1, -1, 1, -1], why="pattern of the earlier broken symmetry start, magnitude 1 instead of 3")},
         walltime="08:00:00", est=140),
    dict(name="cds__Cu-N409__long-Nring1", set="iter2", tier=3, role="no label: the static run from the ferromagnetic start did not converge",
         branches={"nm": dict(metal=[0] * 4, why="start without moments: the solution that the ferromagnetic start reaches in three other Cu2 frameworks"), **CU},
         walltime="08:00:00", est=250),
    dict(name="cds__Fe-N355__short-H", set="pool_completion", tier=3, role="label of the completed pool, mixed state; the two Fe2 units differ in the relaxed geometry",
         branches={"fm_m5": dict(metal=[5] * 4, why="ferromagnetic start with 5 muB per Fe instead of 4"),
                   "hs_nup16": dict(metal=[4] * 4, nupdown=16, why="first step with the total moment fixed at 16 muB, then released")},
         walltime="04:00:00", est=40),
]
B_NAME, B_SET = "cds__Fe-N355__short-NH2", "iter2"


def _review():
    spec = importlib.util.spec_from_file_location("review", ROOT / "scripts/31_review_checks.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def incar_read(path: Path) -> dict:
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def incar_write(path: Path, tags: dict):
    path.write_text("\n".join(f"{k} = {v}" for k, v in tags.items()) + "\n", encoding="utf-8")


def magmom_list(text: str) -> list[float]:
    out = []
    for tok in text.split():
        if "*" in tok:
            n, v = tok.split("*")
            out += [float(v)] * int(n)
        else:
            out.append(float(tok))
    return out


def magmom_text(values) -> str:
    out, prev, count = [], None, 0
    for v in list(values) + [None]:
        if v is not None and prev is not None and abs(v - prev) < 1e-12:
            count += 1
            continue
        if prev is not None:
            out.append(f"{count}*{prev:g}" if count > 1 else f"{prev:g}")
        prev, count = v, 1
    return " ".join(out)


def tried_before(raw: Path, fw: dict) -> list[list[float]]:
    """Initial moments of every static run of the framework in the archive (all atoms)."""
    seeds = []
    for run in ("static", "static_bs"):
        f = raw / fw["set"] / fw["name"] / run / "INCAR"
        if f.exists():
            seeds.append(magmom_list(incar_read(f)["MAGMOM"]))
    return seeds


# --------------------------------------------------------------------------- prepare
def prepare(raw: Path):
    from pymatgen.io.vasp import Poscar
    rows = []
    for fw in FRAMEWORKS:
        src = raw / fw["set"] / fw["name"] / "static"
        s = Poscar.from_file(str(src / "POSCAR")).structure
        metals = [i for i, sp in enumerate(s.species) if str(sp) in ("Mn", "Fe", "Co", "Ni", "Cu")]
        assert metals == list(range(len(metals))), "metal atoms are expected first in the POSCAR"
        if len(metals) == 4:      # the two M2 units must be atoms (1, 2) and (3, 4)
            dm = s.distance_matrix[np.ix_(metals, metals)] + np.eye(4) * 1e3
            assert [int(dm[a].argmin()) for a in range(4)] == [1, 0, 3, 2], (fw["name"], dm.round(2))
        base = incar_read(src / "INCAR")
        old = tried_before(raw, fw)
        for branch, b in fw["branches"].items():
            assert len(b["metal"]) == len(metals), (fw["name"], branch)
            mm = [0.0] * len(s)
            for i, v in zip(metals, b["metal"]):
                mm[i] = float(v)
            if b.get("oxygen"):   # the O atoms bound to each metal carry part of its spin density
                for i in metals:
                    near = [j for j in range(len(s)) if str(s.species[j]) == "O" and s.get_distance(i, j) < 2.15]
                    assert len(near) == 4, (fw["name"], i, len(near))
                    for j in near:
                        mm[j] = float(np.sign(mm[i]) * b["oxygen"])
            assert all(max(abs(np.array(mm) - np.array(o))) > 1e-9 for o in old) or "nupdown" in b, ("seed already used", fw["name"], branch)
            d = RUNS / fw["name"] / branch
            d.mkdir(parents=True, exist_ok=True)
            shutil.copy(src / "POSCAR", d / "POSCAR")
            shutil.copy(src / "KPOINTS", d / "KPOINTS")
            (d / "POTCAR.spec").write_text("\n".join(dict.fromkeys(str(sp) for sp in s.species)) + "\n", encoding="utf-8")
            tags = dict(base)
            tags.update(SYSTEM=f"{fw['name']} (magnetic control {branch})", MAGMOM=magmom_text(mm), ISYM="0", ISTART="0", ICHARG="2")
            if "nupdown" in b:    # step 1: total moment fixed, density written; step 2: free, started from that density
                step1 = dict(tags)
                step1.update(SYSTEM=f"{fw['name']} (magnetic control {branch}, step 1)", NUPDOWN=str(b["nupdown"]), LCHARG=".TRUE.")
                incar_write(d / "INCAR.step1", step1)
                tags["ICHARG"] = "1"
            incar_write(d / "INCAR", tags)
            wt = fw["walltime"]
            if "nupdown" in b:    # two VASP runs in the job
                h = int(wt[:2]) + (4 if int(wt[:2]) >= 6 else 1)
                wt = f"{h:02d}:00:00"
            (d / "walltime").write_text(wt + "\n", encoding="utf-8")
            rows.append(dict(folder=f"{fw['name']}/{branch}", name=fw["name"], branch=branch, tier=fw["tier"], archive=fw["set"],
                             role=fw["role"], atoms=len(s), seed_metals=" ".join(f"{v:+g}" for v in b["metal"]),
                             seed_oxygen=b.get("oxygen", ""), nupdown_step1=b.get("nupdown", ""), why=b["why"], walltime=wt,
                             estimate_core_h=fw["est"] * (2 if "nupdown" in b else 1)))
    t = pd.DataFrame(rows)
    t.to_csv(RUNS / "batch.csv", index=False, lineterminator="\n", encoding="utf-8")
    print(f"part A: {len(t)} branches of {t.name.nunique()} frameworks; estimate {t.estimate_core_h.sum():,.0f} core-hours "
          f"(tier 1: {t[t.tier == 1].estimate_core_h.sum():,.0f}, tier 2: {t[t.tier == 2].estimate_core_h.sum():,.0f}, "
          f"tier 3: {t[t.tier == 3].estimate_core_h.sum():,.0f}); walltime requested {sum(int(w[:2]) for w in t.walltime) * 48:,} core-hours")
    # Part B: the relaxation of iteration 2 continued from its last geometry, with the inputs of iteration 2
    old = ROOT / "runs" / B_SET / B_NAME
    new = BUDGET / B_NAME
    for stage in ("relax", "static", "static_bs"):
        (new / stage).mkdir(parents=True, exist_ok=True)
        for f in ("INCAR", "KPOINTS", "POTCAR.spec"):
            shutil.copy(old / stage / f, new / stage / f)
    contcar = raw / B_SET / B_NAME / "relax" / "CONTCAR"
    assert contcar.read_text() == (old / "relax" / "CONTCAR").read_text(), "CONTCAR of the archive and of the repository differ"
    shutil.copy(contcar, new / "relax" / "POSCAR")
    (new / "walltime").write_text("12:00:00\n", encoding="utf-8")
    shutil.copy(ROOT / "runs/pool_completion/cds__Fe-N355__short-H/run.slrm", new / "run.slrm")
    for f in ("submit_all.sh", "make_potcar.sh", "make_potcars_all.sh", "check_status.sh", "collect_results.sh"):
        shutil.copy(ROOT / "runs/pool_completion" / f, BUDGET / f)
    # with set -e, '[ -f x ] && echo x' ends the script when the last file of the list is missing (relax/RELAX_DONE
    # of a relaxation that did not converge); the copy used here must also collect such a run
    c = BUDGET / "collect_results.sh"
    old = '[ -f "$n/$f" ] && echo "$n/$f"'
    assert c.read_text(encoding="utf-8").count(old) == 1
    c.write_text(c.read_text(encoding="utf-8").replace(old, 'if [ -f "$n/$f" ]; then echo "$n/$f"; fi'), encoding="utf-8")
    print(f"part B: {B_NAME}, relaxation continued from the last geometry of iteration 2, one period of 12 h")


# --------------------------------------------------------------------------- parse
def last_fmax(outcar: Path) -> float:
    txt = outcar.read_text(errors="ignore")
    blocks = re.findall(r"TOTAL-FORCE \(eV/Angst\)\n -+\n(.*?)\n -+", txt, re.S)
    if not blocks:
        return float("nan")
    f = np.array([[float(x) for x in ln.split()[3:6]] for ln in blocks[-1].strip().splitlines()])
    return float(np.linalg.norm(f, axis=1).max())


def core_hours(outcar: Path) -> float:
    txt = outcar.read_text(errors="ignore")
    el = re.findall(r"Elapsed time \(sec\):\s+([\d.]+)", txt)
    nc = re.search(r"running on\s+(\d+) total cores", txt)
    return round(float(el[-1]) * int(nc.group(1)) / 3600, 1) if el and nc else float("nan")


def cores(outcar: Path) -> float:
    nc = re.search(r"running on\s+(\d+) total cores", outcar.read_text(errors="ignore"))
    return int(nc.group(1)) if nc else float("nan")


def parse(results: Path, cluster: str = "Grace"):
    from pymatgen.io.vasp import Poscar
    from mofal.qc import magnetization_report
    from mofal.vasp import parse_run
    rc = _review()
    batch = pd.read_csv(RUNS / "batch.csv")
    rows = []
    for b in batch.itertuples():
        d = results / b.name / b.branch
        row = dict(name=b.name, branch=b.branch, cluster=cluster, tier=b.tier, seed_metals=b.seed_metals, nupdown_step1=b.nupdown_step1)
        if not (d / "vasprun.xml").exists() or not (d / "OUTCAR").exists():
            row["status"] = "not run"
            rows.append(row)
            continue
        try:
            r = parse_run(d)
            s = Poscar.from_file(str(d / "POSCAR")).structure
            moments = rc.site_moments(d / "OUTCAR")
            state, detail, m = rc.classify(s, moments)
            mr = magnetization_report(moments, [str(x) for x in s.species])
            inc = incar_read(d / "INCAR")
            ref = incar_read(RUNS / b.name / b.branch / "INCAR")
            finished = "General timing" in (d / "OUTCAR").read_text(errors="ignore")
            row.update(status="finished" if finished else "not finished", scf_converged=bool(r["converged_electronic"]),
                       energy_eV=round(r["energy_eV"], 6), gap_eV=round(r["gap_eV"], 4),
                       total_magnetization=round(r.get("total_magnetization", float("nan")), 3),
                       metal_moments=" ".join(f"{x:+.2f}" for x in m), state=state, detail=detail,
                       mag_max_abs_ligand=round(mr["max_abs_ligand"], 3), static_fmax=round(last_fmax(d / "OUTCAR"), 3),
                       core_h=core_hours(d / "OUTCAR"), cores=cores(d / "OUTCAR"), incar_as_prepared=inc == ref)
            if (d / "step1" / "OUTCAR").exists():
                r1 = parse_run(d / "step1")
                row.update(step1_scf_converged=bool(r1["converged_electronic"]), step1_energy_eV=round(r1["energy_eV"], 6),
                           step1_total_magnetization=round(r1.get("total_magnetization", float("nan")), 3),
                           step1_core_h=core_hours(d / "step1" / "OUTCAR"),
                           incar_as_prepared=bool(row["incar_as_prepared"]
                                                  and incar_read(d / "step1" / "INCAR") == incar_read(RUNS / b.name / b.branch / "INCAR.step1")))
        except Exception as exc:  # noqa: BLE001
            row["status"] = f"unreadable: {type(exc).__name__}"
        rows.append(row)
    t = pd.DataFrame(rows)
    print(t.drop(columns=[c for c in ("detail", "seed_metals") if c in t.columns]).to_string(index=False))
    print(f"\n{cluster}: {int((t.status == 'finished').sum())} of {len(t)} branches finished")
    if TABLE.exists():            # runs of the same inputs on another cluster are kept
        old = pd.read_csv(TABLE)
        if "cluster" not in old:
            old["cluster"] = "Grace"
        t = pd.concat([old[old.cluster != cluster], t], ignore_index=True)
    order = {f: i for i, f in enumerate(batch.folder)}
    t = t.assign(_o=[order[f"{n}/{b}"] for n, b in zip(t.name, t.branch)]).sort_values(["_o", "cluster"], kind="stable").drop(columns="_o")
    t.to_csv(TABLE, index=False, lineterminator="\n", encoding="utf-8")
    used = t.get("core_h", pd.Series(dtype=float)).sum() + t.get("step1_core_h", pd.Series(dtype=float)).sum()
    print(f"all clusters: {used:,.0f} core-hours read from the OUTCAR files (budget {BUDGET_CORE_H:,})")


def sacct_log(path: Path, cluster: str):
    """Jobs of the controls from a file written by
    sacct -P --format=JobID,JobName%70,Submit,Start,Elapsed,NCPUS,State (job names mc__<framework>__<branch>)."""
    s = pd.read_csv(path, sep="|", dtype=str)
    s = s[s.JobName.str.startswith("mc__") & ~s.JobID.str.contains(".", regex=False)]
    rows = []
    for r in s.itertuples():
        parts = r.JobName[4:].split("__")
        h, m, sec = (int(x) for x in r.Elapsed.split("-")[-1].split(":"))
        hours = (int(r.Elapsed.split("-")[0]) * 24 if "-" in r.Elapsed else 0) + h + m / 60 + sec / 3600
        rows.append(dict(cluster=cluster, job_id=r.JobID, framework="__".join(parts[:3]), branch="__".join(parts[3:]), cores=int(r.NCPUS),
                         submit=r.Submit.replace("T", " "), start=r.Start.replace("T", " "), wall_h=round(hours, 3),
                         core_h=round(hours * int(r.NCPUS), 1), state=r.State))
    t = pd.DataFrame(rows)
    known = set(pd.read_csv(RUNS / "batch.csv").folder)
    assert all(f"{f}/{b}" in known for f, b in zip(t.framework, t.branch)), "a job name is not a branch of batch.csv"
    if LOG.exists():
        old = pd.read_csv(LOG, dtype={"job_id": str})
        t = pd.concat([old[old.cluster != cluster], t], ignore_index=True)
    t.to_csv(LOG, index=False, lineterminator="\n", encoding="utf-8")
    c = t[t.cluster == cluster]
    print(f"{cluster}: {len(c)} jobs, submitted {c.submit.min()} to {c.submit.max()}, {c.core_h.sum():,.0f} core-hours, states {dict(c.state.value_counts())}")
    print(f"all clusters: {t.core_h.sum():,.0f} core-hours charged (budget {BUDGET_CORE_H:,})")


def parse_budget(results: Path):
    """Part B with the parser of the study. Its files are written apart: data/dft/dft_results.csv
    and data/dft/spin_solutions.csv keep the record of iteration 2 (one period, no label)."""
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, str(ROOT / "scripts/08_parse_dft.py"), "--runs", str(results), "--iteration", "2",
                        "--out", str(Path(tmp) / "budget_control_results.csv")], check=True)
        shutil.copy(Path(tmp) / "budget_control_results.csv", B_TABLE)
        if (Path(tmp) / "spin_solutions.csv").exists():
            shutil.copy(Path(tmp) / "spin_solutions.csv", B_TABLE.with_name("budget_control_spin_solutions.csv"))
    b = pd.read_csv(B_TABLE)
    cols = ["name", "relax_converged_ionic", "relax_ionic_steps", "relax_fmax_final", "gap_eV", "spin_solution", "label_ok", "label_reasons"]
    print(b[[c for c in cols if c in b.columns]].to_string(index=False))


# --------------------------------------------------------------------------- analysis
def historical() -> pd.DataFrame:
    """Every static solution of the seven frameworks that exists in the archive."""
    sp = pd.read_csv(ROOT / "results/checks/spin_state_moments.csv")
    e = pd.concat([pd.read_csv(ROOT / "data/dft/spin_solutions.csv"), pd.read_csv(ROOT / "data/dft/pool_completion_spin_solutions.csv")])
    e = e.set_index(["name", "start"]).energy_eV
    main = pd.read_csv(ROOT / "data/dft/dft_results.csv").set_index("name")
    rows = []
    for r in sp[sp.name.isin([f["name"] for f in FRAMEWORKS])].itertuples():
        energy = e.get((r.name, r.start), main.energy_eV.get(r.name))
        rows.append(dict(name=r.name, branch=f"archive {r.start}", scf_converged=bool(r.scf_converged), energy_eV=energy, gap_eV=r.gap_eV,
                         total_magnetization=r.total_magnetization, metal_moments=r.metal_moments,
                         state=r.state.replace(" (SCF not converged)", ""), label=bool(r.label), new=False))
    return pd.DataFrame(rows)


def finished_and_converged(new: pd.DataFrame) -> pd.Series:
    """A control run gives a solution only if the job finished and its self-consistent cycle converged."""
    done = new.status == "finished" if "status" in new else pd.Series(False, index=new.index)
    return done & new.scf_converged.fillna(False).astype(bool)


def control_solution(h: pd.DataFrame, new: pd.DataFrame):
    """The lowest converged solution at the geometry of the label (rule 2 of the plan). The archived
    solution is kept unless a new one is lower by more than DE_MIN, the rule of scripts/08_parse_dft.py.

    A framework without a label has a control solution only if a control of it finished and converged
    (rule 7 of the plan). Without one, its archived solutions stay in branches.csv as archived
    solutions: they were not accepted as a label in the study and no control was compared with them."""
    lab = h[h.label]
    old = h[h.scf_converged]
    fresh = new[finished_and_converged(new)]
    if not len(lab) and not len(fresh):
        return None, None
    ref = lab.iloc[0] if len(lab) else (old.loc[old.energy_eV.idxmin()] if len(old) else None)
    best = ref
    if len(fresh):
        low = fresh.loc[fresh.energy_eV.idxmin()]
        if ref is None or low.energy_eV < ref.energy_eV - DE_MIN:
            best = low
    return best, (lab.iloc[0] if len(lab) else None)


def error_sensitivity(ctrl: dict) -> pd.DataFrame:
    """Errors of the predictions recorded before the DFT, against the archived labels and against the control
    solutions. Not fixed in the plan: added after the first results, and reported as such."""
    med = pd.read_csv(ROOT / "results/revision/qmof_metal_medians.csv").set_index("primary_metal").QMOF_median_gap_eV
    d = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    d = d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm")].copy()
    d["model"] = [pd.read_csv(ROOT / f"data/al/iter{int(k)}/predictions.csv").set_index("name").mu[n] for n, k in zip(d.name, d.iteration)]
    d["QMOF median of the metal"] = d.metal.map(med)
    p = pd.read_csv(ROOT / "data/al/pool_completion/predictions_before_dft.csv").set_index("name")
    q = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    q = q[q.label_ok.astype(bool) & ~q.name.str.contains("__afm")].copy()
    for col, src in (("model", "mu_iter2"), ("QMOF median of the metal", "qmof_metal_median"), ("GFN1-xTB", "xtb_prerelaxed"), ("chemistry rule", "chemistry_rule")):
        q[col] = q.name.map(p[src])
    rows = []
    for title, df in (("18 labels of the three iterations", d), ("18 labels of the completed pool", q)):
        for group, sel in (("Fe, Co, Cu", df.metal != "Zn"), ("all", df.metal == df.metal)):
            x = df[sel]
            control = np.array([ctrl.get(n, g) for n, g in zip(x.name, x.gap_eV)], float)
            for est in ("model", "QMOF median of the metal", "GFN1-xTB", "chemistry rule"):
                if est in x:
                    rows.append(dict(set=title, group=group, n=len(x), replaced=int(sum(n in ctrl for n in x.name)), estimate=est,
                                     MAE_archived_labels_eV=round(float((x[est] - x.gap_eV).abs().mean()), 3),
                                     MAE_control_solutions_eV=round(float(np.nanmean(np.abs(x[est].values - control))), 3)))
    return pd.DataFrame(rows)


def si_tables(allb: pd.DataFrame, summary: pd.DataFrame, counts: dict, err: pd.DataFrame):
    """Tables S31 to S33 of the Supporting Information, as CSV (results/tables/)."""
    rc = _review()
    tab = ROOT / "results/tables"
    batch = pd.read_csv(RUNS / "batch.csv").set_index("folder")
    short = lambda s: {"NM (low spin)": "NM"}.get(s, s)
    signed = lambda x, nd: "0" if round(x, nd) == 0 else f"{x:+.{nd}f}"
    new = allb[allb.new & (allb.status == "finished")]
    # S31: the label and the lowest solution of each framework
    rows = []
    for r in summary[summary.runs_finished > 0].itertuples():
        runs = new[(new.name == r.name) & new.scf_converged.fillna(False).astype(bool)]
        ctrl = allb[(allb.name == r.name) & allb.control_solution].iloc[0]
        lab = allb[(allb.name == r.name) & allb.label].iloc[0]
        near = int(((runs.energy_eV - ctrl.energy_eV).abs() <= DE_MIN).sum())
        other = runs[(runs.energy_eV - ctrl.energy_eV).abs() > DE_MIN]
        fam, link = rc.display(r.name)
        rows.append({"Framework": fam, "Linker": link, "Label: state": short(lab.state), "Label: gap (eV)": f"{lab.gap_eV:.2f}",
                     "Lowest solution: state": short(ctrl.state) + ("" if r.changed else " (the label)"), "Lowest solution: gap (eV)": f"{ctrl.gap_eV:.2f}",
                     "Energy against the label (eV)": f"{ctrl.energy_eV - lab.energy_eV:+.3f}" if r.changed else "0",
                     "Converged runs within 0.001 eV of it": f"{near} of {len(runs)}",
                     "Other converged runs: energy against the label (eV), gap (eV)":
                         "; ".join(sorted({f"{signed(e - lab.energy_eV, 3)}, {g:.2f}" for e, g in zip(other.energy_eV, other.gap_eV)}, key=lambda x: float(x.split(",")[0]))) or "–"})
    s31 = pd.DataFrame(rows)
    s31.to_csv(tab / "table_S31_control_solutions.csv", index=False, lineterminator="\n", encoding="utf-8")

    # S32: every branch on the two clusters
    def start(b):
        m = [float(x) for x in str(b.seed_metals).split()]
        txt = str(b.seed_metals).replace("+0", "0") if len(m) == 4 else f"{m[0]:+g} on each of the {len(m)} Co"
        if pd.notna(b.seed_oxygen) and str(b.seed_oxygen) != "":
            txt += "; 0.1 on the O atoms bound to Cu"
        if pd.notna(b.nupdown_step1) and str(b.nupdown_step1) != "":
            txt += f"; total moment fixed at {int(float(b.nupdown_step1))} muB in a first step"
        return txt
    rows = []
    for folder, b in batch[batch.tier <= 2].iterrows():
        lab = allb[(allb.name == b["name"]) & allb.label].iloc[0]
        fam, link = rc.display(b["name"])
        row = {"Framework": fam, "Linker": link, "Initial moments of the metal atoms (muB)": start(b)}
        sol = {}
        for cl in ("FASTER", "Grace"):
            r = new[(new.name == b["name"]) & (new.branch == b["branch"]) & (new.cluster == cl)]
            if r.empty:
                row.update({f"{cl}: state": "not run", f"{cl}: energy against the label (eV)": "", f"{cl}: gap (eV)": ""})
                continue
            r = r.iloc[0]
            if not bool(r.scf_converged):
                row.update({f"{cl}: state": "not converged", f"{cl}: energy against the label (eV)": "–", f"{cl}: gap (eV)": "–"})
                continue
            same_as_label = abs(r.energy_eV - lab.energy_eV) <= DE_MIN
            row.update({f"{cl}: state": short(r.state) + (" (label)" if same_as_label else ""),
                        f"{cl}: energy against the label (eV)": signed(r.energy_eV - lab.energy_eV, 4), f"{cl}: gap (eV)": f"{r.gap_eV:.4f}"})
            sol[cl] = r
        reps = pd.read_csv(OUT / "replicates.csv")
        k = reps[(reps.name == b["name"]) & (reps.branch == b["branch"])]
        row["Same solution"] = ("yes" if bool(k.same_solution.iloc[0]) else "no") if len(k) else "–"
        rows.append(row)
    s32 = pd.DataFrame(rows)
    s32.to_csv(tab / "table_S32_control_runs.csv", index=False, lineterminator="\n", encoding="utf-8")

    # S33: counts fixed in the plan, and errors of the recorded predictions (not fixed in the plan)
    o, pl = counts["open_shell_labels_of_the_three_iterations"], counts["pool_of_iteration_2"]
    rows = [("Open-shell labels of the three iterations with a gap below 0.5 eV", f"{o['archived']['below_0p5']} of {o['n']}", f"{o['with_control_solutions']['below_0p5']} of {o['n']}"),
            ("Open-shell labels of the three iterations with a gap below 1 eV", f"{o['archived']['below_1']} of {o['n']}", f"{o['with_control_solutions']['below_1']} of {o['n']}"),
            ("Pool of iteration 2: frameworks with a gap below 0.5 eV", f"{pl['archived']['hits_in_pool']} of 26", f"{pl['with_control_solutions']['hits_in_pool']} of 26"),
            ("of them in the selected batch of 8", pl["archived"]["hits_in_selected_batch"], pl["with_control_solutions"]["hits_in_selected_batch"]),
            ("expected in a random batch of 8", f"{pl['archived']['expected_random_batch']:.2f}", f"{pl['with_control_solutions']['expected_random_batch']:.2f}"),
            ("P(random >= selected)", f"{pl['archived']['prob_random_at_least_as_good']:.2f}", f"{pl['with_control_solutions']['prob_random_at_least_as_good']:.2f}")]
    e = err.set_index(["set", "group", "estimate"])
    for lab, key in (("MAE of the model, 13 open-shell labels of the three iterations (eV) *", ("18 labels of the three iterations", "Fe, Co, Cu", "model")),
                     ("MAE of the QMOF median of the metal, same labels (eV) *", ("18 labels of the three iterations", "Fe, Co, Cu", "QMOF median of the metal")),
                     ("MAE of the model, 18 labels of the completed pool (eV) *", ("18 labels of the completed pool", "all", "model")),
                     ("MAE of the QMOF median of the metal, same labels (eV) *", ("18 labels of the completed pool", "all", "QMOF median of the metal")),
                     ("MAE of the chemistry rule, same labels (eV) *", ("18 labels of the completed pool", "all", "chemistry rule"))):
        rows.append((lab, f"{e.MAE_archived_labels_eV[key]:.3f}", f"{e.MAE_control_solutions_eV[key]:.3f}"))
    s33 = pd.DataFrame(rows, columns=["Quantity", "Archived labels", "With the control solutions"])
    s33.to_csv(tab / "table_S33_control_counts.csv", index=False, lineterminator="\n", encoding="utf-8")
    return s31, s32, s33


def analysis():
    OUT.mkdir(parents=True, exist_ok=True)
    if not TABLE.exists():
        print("data/dft/magnetic_controls.csv is missing: run the batch of runs/magnetic_controls and then --parse RESULTS.\n"
              "Planned branches:")
        print(pd.read_csv(RUNS / "batch.csv")[["folder", "tier", "seed_metals", "nupdown_step1", "walltime", "estimate_core_h"]].to_string(index=False))
        return
    new_all = pd.read_csv(TABLE)
    if "cluster" not in new_all:
        new_all["cluster"] = "Grace"
    new_all["new"], new_all["label"] = True, False
    new_all["run"] = new_all.branch + " (" + new_all.cluster + ")"      # one run of a branch on one cluster
    for c in ("scf_converged", "energy_eV", "gap_eV", "state"):
        if c not in new_all:
            new_all[c] = np.nan
    hist = historical()
    hist["run"] = hist.branch
    rows, branches = [], []
    for fw in FRAMEWORKS:
        h, n = hist[hist.name == fw["name"]].reset_index(drop=True), new_all[new_all.name == fw["name"]].reset_index(drop=True)
        best, lab = control_solution(h, n)
        ref = lab.energy_eV if lab is not None else (best.energy_eV if best is not None else np.nan)
        both = pd.concat([h, n], ignore_index=True)
        both["dE_vs_label_eV"] = (both.energy_eV - ref).where(both.scf_converged.fillna(False).astype(bool)).round(4)
        both["control_solution"] = [best is not None and x == best.run for x in both.run]
        branches.append(both)
        rows.append(dict(name=fw["name"], tier=fw["tier"], role=fw["role"],
                         branches_planned=int(n.branch.nunique()), runs_finished=int((n.get("status", pd.Series(dtype=str)) == "finished").sum()),
                         runs_converged=int(finished_and_converged(n).sum()),
                         label_gap_eV=None if lab is None else lab.gap_eV, label_state=None if lab is None else lab.state,
                         control_run=None if best is None else best.run, control_gap_eV=None if best is None else best.gap_eV,
                         control_state=None if best is None else best.state,
                         dE_control_vs_label_eV=None if (lab is None or best is None) else round(best.energy_eV - lab.energy_eV, 4),
                         changed=bool(best is not None and lab is not None and best.run != lab.run),
                         control_ligand_moment_max=None if best is None else best.get("mag_max_abs_ligand", np.nan),
                         control_is_label=bool(best is not None and not (best.get("mag_max_abs_ligand", 0) > RADICAL)),
                         control_fmax_eV_A=None if best is None else best.get("static_fmax", np.nan)))
    summary = pd.DataFrame(rows)
    cols = ["name", "branch", "cluster", "new", "label", "control_solution", "scf_converged", "energy_eV", "dE_vs_label_eV", "gap_eV",
            "total_magnetization", "metal_moments", "state", "mag_max_abs_ligand", "static_fmax", "cores", "core_h", "status"]
    allb = pd.concat(branches)
    allb[[c for c in cols if c in allb.columns]].to_csv(OUT / "branches.csv", index=False, lineterminator="\n", encoding="utf-8")
    summary.to_csv(OUT / "summary.csv", index=False, lineterminator="\n", encoding="utf-8")

    # replicates: the same branch on two clusters. Where both reach the same state, the energy difference is the offset between clusters.
    conv = new_all[finished_and_converged(new_all)]
    reps = []
    for (name, branch), g in conv.groupby(["name", "branch"], sort=False):
        if g.cluster.nunique() < 2:
            continue
        a, b = g.sort_values("cluster").iloc[0], g.sort_values("cluster").iloc[1]
        ma, mb = (np.array([float(x) for x in str(r.metal_moments).split()]) for r in (a, b))
        alike = len(ma) == len(mb) and min(np.abs(ma - mb).max(), np.abs(ma + mb).max()) <= 0.1      # a state and its spin-flipped twin are one state
        same = bool(a.state == b.state and alike and abs(a.gap_eV - b.gap_eV) <= 0.02)
        reps.append({"name": name, "branch": branch, f"state_{a.cluster}": a.state, f"state_{b.cluster}": b.state,
                     f"gap_{a.cluster}_eV": a.gap_eV, f"gap_{b.cluster}_eV": b.gap_eV, "same_solution": same,
                     f"E_{b.cluster}_minus_{a.cluster}_eV": round(float(b.energy_eV - a.energy_eV), 5)})
    reps = pd.DataFrame(reps)
    reps.to_csv(OUT / "replicates.csv", index=False, lineterminator="\n", encoding="utf-8")
    ecol = [c for c in reps.columns if c.startswith("E_")]
    offsets = reps[reps.same_solution][ecol[0]].abs() if len(reps) and ecol else pd.Series(dtype=float)
    replicates = dict(branches_run_on_two_clusters=int(len(reps)), same_solution=int(reps.same_solution.sum()) if len(reps) else 0,
                      different_solution=int((~reps.same_solution).sum()) if len(reps) else 0,
                      largest_energy_offset_between_clusters_eV=None if offsets.empty else round(float(offsets.max()), 5),
                      offset_above_the_rule_of_0p001_eV=None if offsets.empty else bool(offsets.max() > DE_MIN))

    # counts with the archived labels and with the control solutions; the archived labels stay the labels of the study
    ctrl = summary.set_index("name")
    # a control solution with more than RADICAL muB on a ligand atom is not a label, as in the parser of the study
    gap_c = {n: (ctrl.control_gap_eV[n] if ctrl.control_is_label[n] else np.nan) for n in ctrl.index if ctrl.changed[n]}
    d = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    lab18 = d[d.label_ok.astype(bool) & ~d.name.str.contains("__afm") & (d.metal != "Zn")].set_index("name").gap_eV
    g18 = lab18.copy()
    for n, g in gap_c.items():
        if n in g18.index:
            g18[n] = g
    pool = pd.read_csv(ROOT / "results/pool_completion/pool_outcomes.csv").set_index("name")
    gp = pool.gap_eV.where(pool.label).copy()
    for n, g in gap_c.items():
        if n in gp.index and bool(pool.label[n]):
            gp[n] = g
    gp_with_cu = gp.copy()       # Cu2 N-ring-BPDC has no archived label; with its control solution as a label
    cu, pc = "cds__Cu-N409__long-Nring1", "cds__Cu-N409__short-H"
    # positive control: the new seeds must give back the antiferromagnetic label of Cu2 BDC
    lab_pc = hist[(hist.name == pc) & hist.label].iloc[0]
    new_pc = new_all[(new_all.name == pc) & finished_and_converged(new_all)]
    ok_pc = [bool(r.state == "AFM" and abs(r.gap_eV - lab_pc.gap_eV) <= 0.02 and abs(r.energy_eV - lab_pc.energy_eV) <= 0.005)
             for r in new_pc.itertuples()]
    positive = dict(label_gap_eV=float(lab_pc.gap_eV), runs_converged=int(len(new_pc)), runs_reproducing_the_label=int(sum(ok_pc)),
                    passed={c: bool(any(o for o, k in zip(ok_pc, new_pc.cluster) if k == c)) for c in sorted(new_pc.cluster.unique())},
                    energy_minus_label_eV={r.run: round(float(r.energy_eV - lab_pc.energy_eV), 4) for r in new_pc.itertuples()})
    # rule 7 of the plan: the third row exists only if a control of Cu2 N-ring-BPDC finished and converged
    cu_has_control = bool(cu in ctrl.index and ctrl.runs_converged[cu] > 0 and pd.notna(ctrl.control_gap_eV[cu]) and ctrl.control_is_label[cu])
    if cu_has_control:
        gp_with_cu[cu] = ctrl.control_gap_eV[cu]
    bfile = B_TABLE
    g_arch = pool.gap_eV.where(pool.label)
    arch_with_fe = gp_with_fe = None
    if bfile.exists():           # part B: the label of Fe2 NH2-BDC after its second period, if it has one
        b = pd.read_csv(bfile).set_index("name")
        if B_NAME in b.index and bool(b.label_ok[B_NAME]) and "gap_eV" in b.columns:
            arch_with_fe, gp_with_fe = g_arch.copy(), gp_with_cu.copy()
            arch_with_fe[B_NAME] = gp_with_fe[B_NAME] = b.gap_eV[B_NAME]

    def pool_counts(g):
        hit = (g < 0.5).values
        K, k = int(hit.sum()), int(hit[pool.selected.values].sum())
        return dict(hits_in_pool=K, hits_in_selected_batch=k, expected_random_batch=round(8 * K / len(pool), 2),
                    prob_random_at_least_as_good=round(float(hypergeom.sf(k - 1, len(pool), K, 8)), 2))
    counts = dict(
        open_shell_labels_of_the_three_iterations=dict(
            n=int(len(lab18)), archived=dict(below_0p5=int((lab18 < 0.5).sum()), below_1=int((lab18 < 1).sum())),
            with_control_solutions=dict(below_0p5=int((g18 < 0.5).sum()), below_1=int((g18 < 1).sum()))),
        pool_of_iteration_2=dict(archived=pool_counts(g_arch), with_control_solutions=pool_counts(gp),
                                 with_control_solutions_and_Cu2_N_ring_BPDC_labelled=pool_counts(gp_with_cu) if cu_has_control else None,
                                 archived_and_second_period_of_Fe2_NH2_BDC=None if arch_with_fe is None else pool_counts(arch_with_fe),
                                 all_controls_and_second_period_of_Fe2_NH2_BDC=None if gp_with_fe is None else pool_counts(gp_with_fe)),
        frameworks_changed=sorted(gap_c), positive_control=positive, replicates=replicates,
        core_hours=dict(budget=BUDGET_CORE_H, used=round(float(new_all.get("core_h", pd.Series(dtype=float)).sum()
                                                               + new_all.get("step1_core_h", pd.Series(dtype=float)).sum()), 1),
                        by_cluster={c: round(float(g.get("core_h", pd.Series(dtype=float)).sum()
                                                   + g.get("step1_core_h", pd.Series(dtype=float)).sum()), 1)
                                    for c, g in new_all.groupby("cluster")}))
    (OUT / "counts.json").write_text(json.dumps(counts, indent=1) + "\n", encoding="utf-8")
    err = error_sensitivity({n: g for n, g in gap_c.items() if pd.notna(g)})
    err.to_csv(OUT / "error_sensitivity.csv", index=False, lineterminator="\n", encoding="utf-8")
    print(summary.drop(columns=["role"]).to_string(index=False))
    print(json.dumps(counts, indent=1))
    print(err.to_string(index=False))
    for tb in si_tables(allb, summary, counts, err):
        print("\n" + tb.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--raw", default=None, help="folder with iter0, iter1, iter2 and pool_completion of the Zenodo record")
    ap.add_argument("--parse", default=None, metavar="RESULTS", help="folder with <name>/<branch>/ of the finished branches")
    ap.add_argument("--cluster", default="Grace", choices=["Grace", "FASTER"], help="cluster of the runs given to --parse")
    ap.add_argument("--parse-budget", default=None, metavar="RESULTS", help="folder with the finished run of part B")
    ap.add_argument("--sacct", default=None, metavar="FILE", help="accounting of the jobs of one cluster (sacct -P)")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    if args.prepare:
        if not args.raw:
            sys.exit("--prepare needs --raw")
        prepare(Path(args.raw))
    elif args.parse:
        parse(Path(args.parse), args.cluster)
        analysis()
    elif args.parse_budget:
        parse_budget(Path(args.parse_budget))
        analysis()
    elif args.sacct:
        sacct_log(Path(args.sacct), args.cluster)
    else:
        analysis()


if __name__ == "__main__":
    main()
