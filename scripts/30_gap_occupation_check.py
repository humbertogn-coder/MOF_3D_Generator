#!/usr/bin/env python3
"""Band gaps of the 36 accepted labels under two occupation conventions.

The labels are read with pymatgen (Vasprun.eigenvalue_band_properties), which counts a state as
occupied when its occupation exceeds 1e-8. With Gaussian smearing (SIGMA = 0.01 eV) a few Fe
frameworks have fractionally occupied states at the Fermi level; this script gives their gap also
with a threshold of 0.5, so that the effect of the convention can be seen. It does not change any
label.

Usage:  python scripts/30_gap_occupation_check.py --raw /path/to/raw
        (raw/iter0, raw/iter1, raw/iter2 and raw/pool_completion, unpacked from the Zenodo record)
Output: results/checks/gap_occupation_convention.csv
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def label_run(raw: Path, name: str, it: int, sol: str) -> Path:
    base = raw / (f"iter{it}" if it < 3 else "pool_completion")
    if sol == "afmbs-start":
        return base / name / "static_bs"
    if sol in ("afm-start", "afm2-start"):
        return base / f"{name}__{sol.split('-')[0]}" / "static"
    return base / name / "static"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    from pymatgen.io.vasp import Vasprun
    raw = Path(args.raw)
    rows = []
    for f, it_fix in (("data/dft/dft_results.csv", None), ("data/dft/pool_completion_results.csv", 3)):
        d = pd.read_csv(ROOT / f)
        for r in d[d.label_ok].itertuples():
            it = it_fix if it_fix is not None else int(r.iteration)
            sol = r.spin_solution if isinstance(r.spin_solution, str) else "fm-start"
            v = Vasprun(str(label_run(raw, r.name, it, sol) / "vasprun.xml"), parse_potcar_file=False, parse_dos=False)
            occ, unocc, frac = [], [], 0
            for arr in v.eigenvalues.values():
                e, o = arr[..., 0].ravel(), arr[..., 1].ravel()
                occ += list(e[o > 0.5]); unocc += list(e[o <= 0.5])
                frac += int(((o > 1e-8) & (o < 1 - 1e-8)).sum())
            rows.append(dict(name=r.name, set="pool completion" if it == 3 else f"iteration {it}", label_run=sol,
                             gap_label_eV=round(r.gap_eV, 4), gap_occupied_gt_1e8_eV=round(v.eigenvalue_band_properties[0], 4),
                             gap_occupied_gt_0p5_eV=round(max(min(unocc) - max(occ), 0.0), 4), n_fractional_states=frac))
    t = pd.DataFrame(rows)
    out = ROOT / "results/checks/gap_occupation_convention.csv"
    t.to_csv(out, index=False)
    changed = t[(t.gap_occupied_gt_1e8_eV - t.gap_occupied_gt_0p5_eV).abs() > 1e-3]
    print(f"{len(t)} labels, {int((t.gap_label_eV - t.gap_occupied_gt_1e8_eV).abs().lt(1e-3).sum())} reproduced; "
          f"{len(changed)} change by more than 1 meV with a threshold of 0.5:")
    print(changed.to_string(index=False))
    for thr in (0.5, 1.0):
        n = int(((t.gap_occupied_gt_1e8_eV < thr) != (t.gap_occupied_gt_0p5_eV < thr)).sum())
        print(f"labels that cross {thr} eV: {n}")


if __name__ == "__main__":
    main()
