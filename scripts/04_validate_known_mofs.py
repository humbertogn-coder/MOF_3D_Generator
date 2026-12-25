#!/usr/bin/env python3
"""Sanity check of the generator against known IRMOF-series MOFs in QMOF.

PORMAKE builds of Zn4O(CO2)6 (N16) in pcu with BDC, BPDC and NH2-BDC must
reproduce the composition of MOF-5, IRMOF-10 and IRMOF-3 exactly; density and
pore descriptors are compared with the QMOF entries of the same composition.

A QMOF entry of the same composition is not always the same framework: one entry with the
composition of MOF-5 is interpenetrated, and one with the composition of IRMOF-3 has another
linker (5-aminoisophthalate). The entries are therefore listed one by one, and an entry counts
as the same framework when its MOFid has the linker of the built structure and is not
catenated (cat0). The columns that end in _same use only those entries.

Usage:  python scripts/04_validate_known_mofs.py
Output: results/validation_known_mofs.csv, results/validation_known_mofs_entries.csv
"""
from __future__ import annotations

import sys
from functools import reduce
from math import gcd
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.features import parse_formula  # noqa: E402

KNOWN = {  # catalogue name -> (MOF, expected formula per Zn4O unit, linker as written in the MOFid)
    "pcu__Zn-N16__short-H": ("MOF-5 (IRMOF-1)", "C24H12O13Zn4", "[O-]C(=O)c1ccc(cc1)C(=O)[O-]"),
    "pcu__Zn-N16__long-H": ("IRMOF-10", "C42H24O13Zn4", "[O-]C(=O)c1ccc(cc1)c1ccc(cc1)C(=O)[O-]"),
    "pcu__Zn-N16__short-NH2": ("IRMOF-3", "C24H15N3O13Zn4", "[O-]C(=O)c1ccc(c(c1)N)C(=O)[O-]"),
}


def reduced(f):
    c = parse_formula(f)
    g = reduce(gcd, c.values())
    return tuple(sorted((k, v // g) for k, v in c.items()))


def main():
    cat = pd.read_csv(ROOT / "data/catalogue/catalogue.csv").set_index("name")
    zeo = pd.read_csv(ROOT / "data/catalogue/zeopp.csv").set_index("name")
    q = pd.read_csv(ROOT / "data/external/qmof.csv", low_memory=False)
    q["red"] = q["info.formula"].apply(reduced)
    rows, entries = [], []
    for name, (mof, formula, linker) in KNOWN.items():
        r = cat.loc[name]
        m = q[q.red == reduced(formula)].sort_values("qmof_id")
        same = (m["info.mofid.smiles_linkers"] == str([linker])) & m["info.mofid.mofid"].str.endswith(".cat0")
        for e, ok in zip(m.itertuples(), same):
            mofid = m.at[e.Index, "info.mofid.mofid"]
            entries.append(dict(mof=mof, name=name, qmof_id=e.qmof_id, qmof_name=e.name,
                                source=m.at[e.Index, "info.source"], synthesized=bool(m.at[e.Index, "info.synthesized"]),
                                linker_of_mofid=m.at[e.Index, "info.mofid.smiles_linkers"][2:-2],
                                catenation=mofid.rsplit(".", 1)[-1], density_qmof=m.at[e.Index, "info.density"],
                                gap_PBE_qmof=m.at[e.Index, "outputs.pbe.bandgap"], same_framework=bool(ok)))
        row = dict(mof=mof, name=name, expected_formula=formula, built_formula=r.formula,
                   composition_matches=reduced(r.formula) == reduced(formula), qc_passed=bool(r.passed),
                   density_built=r.density, n_qmof=len(m),
                   density_qmof=m["info.density"].mean() if len(m) else None,
                   gap_PBE_qmof=m["outputs.pbe.bandgap"].mean() if len(m) else None,
                   qmof_ids=";".join(m.qmof_id), n_qmof_same=int(same.sum()),
                   density_qmof_same_min=m.loc[same, "info.density"].min(), density_qmof_same_max=m.loc[same, "info.density"].max(),
                   gap_PBE_qmof_same_min=m.loc[same, "outputs.pbe.bandgap"].min(),
                   gap_PBE_qmof_same_max=m.loc[same, "outputs.pbe.bandgap"].max(), qmof_ids_same=";".join(m.qmof_id[same]))
        if name in zeo.index:
            row.update(LCD_built=zeo.at[name, "LCD_A"], PLD_built=zeo.at[name, "PLD_A"],
                       LCD_qmof=m["info.lcd"].mean() if len(m) else None,
                       PLD_qmof=m["info.pld"].mean() if len(m) else None)
        rows.append(row)
    df = pd.DataFrame(rows)
    (ROOT / "results").mkdir(exist_ok=True)
    df.to_csv(ROOT / "results/validation_known_mofs.csv", index=False)
    pd.DataFrame(entries).round(4).to_csv(ROOT / "results/validation_known_mofs_entries.csv", index=False, lineterminator="\n")
    print(df.round(3).T.to_string())


if __name__ == "__main__":
    main()
