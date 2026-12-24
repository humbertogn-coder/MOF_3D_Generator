#!/usr/bin/env python3
"""Checks of the magnetic controls that do not use the parser of scripts/32_magnetic_controls.py.

For every finished run of one cluster:
  1. the INCAR, POSCAR and KPOINTS that were run are the prepared files, byte for byte;
  2. the POTCAR titles (and SHA256 sums, where VASP prints them) are those of the archived run of the label;
  3. every parameter that VASP prints in the OUTCAR is the one of the archived run, except the planned ones;
  4. the run finished and converged, and how many steps it took;
  5. the gap read directly from EIGENVAL, with the two occupation conventions, against the value of the parser;
  6. the largest force and the element that carries it.
For the converged solutions and the archived ones: the character of the band edges (same function and
window as Tables S15 and S30). For the label geometries: the metal-oxygen distances of every metal atom.

Usage
    python scripts/33_magnetic_controls_checks.py --results RESULTS --raw RAW [--cluster Grace|FASTER]
RESULTS holds <framework>/<branch>/ of the finished runs, RAW the unpacked archives of the Zenodo record.
Output: results/magnetic_controls/checks/
"""
from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
RUNS, OUT = ROOT / "runs/magnetic_controls", ROOT / "results/magnetic_controls/checks"
METALS = ("Mn", "Fe", "Co", "Ni", "Cu")
KEYS = ["PREC", "ENCUT", "ENAUG", "ISPIN", "EDIFF", "NELM", "NELMIN", "NELMDL", "ISMEAR", "SIGMA", "IALGO", "LASPH", "LMAXMIX", "IVDW",
        "VDW_S8", "VDW_A1", "VDW_A2", "LREAL", "NSW", "IBRION", "ISYM", "ISTART", "ICHARG", "NUPDOWN", "NELECT", "NBANDS", "NKPTS", "LORBIT",
        "NEDOS", "GGA", "LDAU", "LHFCALC", "ADDGRID", "NGX", "NGXF", "AMIX", "BMIX", "AMIX_MAG", "BMIX_MAG", "LSORBIT", "LNONCOLLINEAR"]
PLANNED = {"ISYM", "ISTART", "ICHARG"}       # docs/MAGNETIC_CONTROLS_PLAN.md; MAGMOM is not printed as one value


def params(txt: str) -> dict:
    out = {}
    for k in KEYS:
        m = re.search(rf"(?<![A-Z_]){k}\s*=\s*([^\s;]+)", txt)
        out[k] = m.group(1) if m else None
    return out


def potcars(txt: str):
    return re.findall(r"TITEL\s*=\s*(.+)", txt), re.findall(r"SHA256\s*=\s*(\S+)", txt)


def species(poscar: Path) -> list[str]:
    line = poscar.read_text().splitlines()
    return [s for s, c in zip(line[5].split(), line[6].split()) for _ in range(int(c))]


def forces(outcar_text: str) -> np.ndarray:
    blk = re.findall(r"TOTAL-FORCE \(eV/Angst\)\n -+\n(.*?)\n -+", outcar_text, re.S)[-1]
    return np.linalg.norm(np.array([[float(x) for x in ln.split()[3:6]] for ln in blk.strip().splitlines()]), axis=1)


def eigenval_gap(path: Path) -> dict:
    """Highest occupied and lowest empty state over both spins and all k-points, read from EIGENVAL."""
    line = path.read_text().splitlines()
    _, nk, nb = (int(x) for x in line[5].split())
    e, o, i = [], [], 7
    for _ in range(nk):
        i += 1
        blk = [line[i + j].split() for j in range(nb)]
        e.append([[float(r[1]), float(r[2])] for r in blk])
        o.append([[float(r[3]), float(r[4])] for r in blk])
        i += nb + 1
    e, o = np.array(e), np.array(o)
    out = {}
    for tag, tol in (("1e-8", 1e-8), ("0.5", 0.5)):
        occ = o > tol
        out[f"gap_occ_{tag}_eV"] = round(float(e[~occ].min() - e[occ].max()), 4)
    out["fractional_states"] = int(((o > 1e-8) & (o < 1 - 1e-8)).sum())
    return out


def check_runs(results: Path, raw: Path, cluster: str) -> pd.DataFrame:
    batch = pd.read_csv(RUNS / "batch.csv")
    table = ROOT / "data/dft/magnetic_controls.csv"
    parsed = pd.read_csv(table).set_index(["name", "branch", "cluster"]).gap_eV if table.exists() else None
    rows = []
    for b in batch.itertuples():
        d, prep, arch = results / b.name / b.branch, RUNS / b.name / b.branch, raw / b.archive / b.name / "static"
        if not (d / "OUTCAR").exists():
            continue
        same = all((d / f).read_bytes() == (prep / f).read_bytes() for f in ("INCAR", "POSCAR", "KPOINTS"))
        if (prep / "INCAR.step1").exists():
            same = same and (d / "step1/INCAR").read_bytes() == (prep / "INCAR.step1").read_bytes()
        txt, old = (d / "OUTCAR").read_text(errors="ignore"), (arch / "OUTCAR").read_text(errors="ignore")
        p, po = params(txt), params(old)
        other = {k: f"{po[k]} -> {p[k]}" for k in KEYS if p[k] != po[k] and k not in PLANNED}
        (t, sha), (to, shao) = potcars(txt), potcars(old)
        f, sp = forces(txt), species(d / "POSCAR")
        el = re.findall(r"Elapsed time \(sec\):\s+([\d.]+)", txt)
        e0 = re.findall(r"energy\(sigma->0\) =\s+(-?[\d.]+)", txt)
        row = dict(framework=b.name, branch=b.branch, cluster=cluster, tier=b.tier,
                   inputs_are_the_prepared_files=same, potcar_titles_as_archived=t == to,
                   potcar_sha256_as_archived=(sha == shao) if sha and shao else None,
                   vasp=" ".join(txt.splitlines()[0].split()[:5]), cores=int(re.search(r"running on\s+(\d+) total cores", txt).group(1)),
                   executed=" ".join(re.search(r"executed on\s+\S+\s+date\s+(\S+)\s+(\S+)", txt).group(1, 2)),
                   ISYM=p["ISYM"], ISTART=p["ISTART"], ICHARG=p["ICHARG"], NUPDOWN=p["NUPDOWN"], NKPTS=p["NKPTS"], NBANDS=p["NBANDS"],
                   other_parameters_that_differ_from_the_archived_run="; ".join(f"{k} {v}" for k, v in other.items()),
                   finished="General timing" in txt, converged="aborting loop because EDIFF is reached" in txt,
                   scf_steps=len(re.findall(r"^\s+LOOP:", txt, re.M)), energy_sigma0_eV=float(e0[-1]) if e0 else None,
                   **eigenval_gap(d / "EIGENVAL"),
                   gap_parser_eV=None if parsed is None else float(parsed.get((b.name, b.branch, cluster), np.nan)),
                   fmax_eV_A=round(float(f.max()), 3), fmax_on=f"{sp[int(f.argmax())]}{int(f.argmax()) + 1}",
                   fmax_metal_eV_A=round(float(max(x for x, s in zip(f, sp) if s in METALS)), 3),
                   hours=round(float(el[-1]) / 3600, 2) if el else None)
        if (d / "step1/OUTCAR").exists():
            t1 = (d / "step1/OUTCAR").read_text(errors="ignore")
            row.update(step1_NUPDOWN=params(t1)["NUPDOWN"], step1_converged="aborting loop because EDIFF is reached" in t1,
                       step1_scf_steps=len(re.findall(r"^\s+LOOP:", t1, re.M)),
                       step2_read_the_density_of_step1="magnetization density read from file" in (d / "vasp.log").read_text(errors="ignore"))
        rows.append(row)
    return pd.DataFrame(rows)


def band_edges(results: Path, raw: Path, cluster: str, runs: pd.DataFrame) -> pd.DataFrame:
    from mofal.pdos import band_edge_projection
    batch = pd.read_csv(RUNS / "batch.csv")
    rows = []
    for name, archive in batch[["name", "archive"]].drop_duplicates().itertuples(index=False):
        todo = [(f"archive {r}", raw / archive / name / r) for r in ("static", "static_bs")]
        todo += [(f"{r.branch} ({cluster})", results / name / r.branch) for r in runs[(runs.framework == name) & runs.converged].itertuples()]
        if not any(lab.endswith(f"({cluster})") for lab, _ in todo):
            continue
        for lab, d in todo:
            if not (d / "vasprun.xml").exists():
                continue
            bp = band_edge_projection(d / "vasprun.xml", window=0.25)
            rows.append(dict(framework=name, run=lab, **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in bp.items()}))
            print(f"  band edges {name} {lab}: VB metal d {bp['VB_metal_d']:.2f}, CB metal d {bp['CB_metal_d']:.2f}", flush=True)
    return pd.DataFrame(rows)


def metal_oxygen(raw: Path) -> pd.DataFrame:
    """Geometry of the label: mean distance of every metal atom to its four nearest O atoms, with the moment it has in the label run."""
    from pymatgen.io.vasp import Poscar
    spin = pd.read_csv(ROOT / "results/checks/spin_state_moments.csv")
    batch = pd.read_csv(RUNS / "batch.csv")
    rows = []
    for name, archive in batch[["name", "archive"]].drop_duplicates().itertuples(index=False):
        s = Poscar.from_file(str(raw / archive / name / "static" / "POSCAR")).structure
        lab = spin[(spin.name == name) & spin.label]
        mom = [float(x) for x in lab.metal_moments.iloc[0].split()] if len(lab) else None
        metals = [i for i, x in enumerate(s.species) if str(x) in METALS]
        for k, i in enumerate(metals):
            d = sorted((s.get_distance(i, j), j + 1) for j in range(len(s)) if str(s.species[j]) == "O")[:4]
            rows.append(dict(framework=name, atom=f"{s.species[i]}{i + 1}", moment_in_the_label_muB=None if mom is None else mom[k],
                             mean_M_O_of_the_four_nearest_A=round(float(np.mean([x for x, _ in d])), 3),
                             nearest_O_atoms=" ".join(f"O{j}" for _, j in d),
                             nearest_metal_A=round(min(s.get_distance(i, j) for j in metals if j != i), 3)))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--cluster", default="Grace", choices=["Grace", "FASTER"])
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    results, raw = Path(args.results), Path(args.raw)
    kw = dict(index=False, lineterminator="\n", encoding="utf-8")
    runs = check_runs(results, raw, args.cluster)
    runs.to_csv(OUT / f"runs_{args.cluster}.csv", **kw)
    band_edges(results, raw, args.cluster, runs).to_csv(OUT / f"band_edges_{args.cluster}.csv", **kw)
    metal_oxygen(raw).to_csv(OUT / "metal_oxygen_distances_label_geometries.csv", **kw)
    ok = runs.inputs_are_the_prepared_files & runs.potcar_titles_as_archived & runs.finished
    agree = (runs["gap_occ_1e-8_eV"] - runs.gap_parser_eV).abs() < 2e-4 if runs.gap_parser_eV.notna().any() else None
    print(f"{args.cluster}: {len(runs)} runs; prepared inputs, archived POTCAR titles and finished: {int(ok.sum())}; "
          f"converged: {int(runs.converged.sum())}; "
          f"gap from EIGENVAL equal to the parser: {'not compared' if agree is None else int(agree.sum())}; "
          f"the two occupation conventions give the same gap: {int((runs['gap_occ_1e-8_eV'] == runs['gap_occ_0.5_eV']).sum())}")
    d = runs[runs.other_parameters_that_differ_from_the_archived_run != ""]
    for r in d.itertuples():
        print(f"  {r.framework}/{r.branch}: {r.other_parameters_that_differ_from_the_archived_run}")


if __name__ == "__main__":
    main()
