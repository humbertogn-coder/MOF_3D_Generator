#!/usr/bin/env python3
"""Numbers that qualify the headline results: errors, cost, spin states and data provenance.

Outputs (results/checks/)
-------------------------
error_summary.csv
    For the open-shell and the Zn4O labels, and for each estimate (the model before DFT;
    GFN1-xTB at the DFT, pre-relaxed and as-assembled geometry): number of labels, mean
    estimate, mean DFT gap, mean absolute error, bias, and the largest single error with the
    framework it belongs to.
cost_summary.csv
    Core-hours per iteration, split into frameworks that gave a label and frameworks that did
    not, and the core-hours per label and per low-gap label. The retrospective benchmark
    (scripts/15) counts labels, not core-hours, and has no failed runs; these are the
    prospective costs that it leaves out.
paddlewheel_spin_states.csv
    For each M2 paddlewheel framework, the state each initial magnetic configuration converged
    to, so that energy differences are quoted between the states that were actually reached.
xtb_sample.csv
    The 2,000 QMOF structures of the GFN1-xTB benchmark by stratum of PBE gap: the sample is
    stratified, not random. With --qmof, also the share of QMOF in the gap range of each stratum.
qmof_provenance.csv, qmof_holdout_by_provenance.csv   (only with --qmof)
    How many QMOF structures of the training and hold-out sets are synthesised and how many
    hypothetical (column info.synthesized), and the hold-out error of the benchmark model
    (ExtraTrees, feature set C) on each part.

Usage
-----
    python scripts/25_supplementary_checks.py [--qmof data/external/qmof.csv]
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/checks"
sys.path.insert(0, str(ROOT / "src"))

XTB_ESTIMATES = {"dft": "GFN1-xTB, DFT geometry", "chgnet": "GFN1-xTB, pre-relaxed geometry",
                 "pormake": "GFN1-xTB, as-assembled geometry"}


def error_summary() -> pd.DataFrame:
    labels = pd.read_csv(ROOT / "results/final/table_labels.csv").set_index("name")
    xtb = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv").set_index("name")
    groups = {"open-shell 3d": labels.index[~labels.metal.isin(["Zn", "Mg"])],
              "closed-shell Zn4O": labels.index[labels.metal == "Zn"]}
    estimates = {"model before DFT": labels.mu_prospective}
    estimates.update({title: xtb[column] for column, title in XTB_ESTIMATES.items()})
    rows = []
    for group, names in groups.items():
        for title, values in estimates.items():
            est = values.reindex(names).dropna()
            dft = labels.gap_eV.reindex(est.index)
            err = est - dft
            worst = err.abs().idxmax()
            rows.append(dict(group=group, estimate=title, n=len(est), mean_estimate_eV=est.mean(),
                             mean_dft_gap_eV=dft.mean(), MAE_eV=err.abs().mean(), bias_eV=err.mean(),
                             max_abs_error_eV=err.abs().max(), framework_of_max_error=worst,
                             n_error_above_0p3_eV=int((err.abs() > 0.3).sum())))
    return pd.DataFrame(rows).round(3)


def cost_summary() -> pd.DataFrame:
    labels = pd.read_csv(ROOT / "results/final/table_labels.csv")
    excluded = pd.read_csv(ROOT / "results/final/table_excluded.csv")
    total = pd.read_csv(ROOT / "results/final/table_compute.csv").groupby("iteration").core_h.sum()
    rows = []
    for key in [0, 1, 2, "all"]:
        lab = labels if key == "all" else labels[labels.iteration == key]
        exc = excluded if key == "all" else excluded[excluded.iteration == key]
        core_all = float(total.sum() if key == "all" else total[key])
        core_fail = float(exc.core_h.sum())
        n05, n10 = int((lab.gap_eV < 0.5).sum()), int((lab.gap_eV < 1.0).sum())
        rows.append(dict(iteration=key, frameworks_computed=len(lab) + len(exc), labels_accepted=len(lab),
                         frameworks_without_label=len(exc), core_h_total=core_all,
                         core_h_frameworks_with_label=core_all - core_fail, core_h_frameworks_without_label=core_fail,
                         pct_core_h_without_label=100 * core_fail / core_all,
                         core_h_per_label=core_all / len(lab),
                         labels_gap_lt_0p5_eV=n05, core_h_per_label_lt_0p5_eV=core_all / n05 if n05 else np.nan,
                         labels_gap_lt_1_eV=n10, core_h_per_label_lt_1_eV=core_all / n10 if n10 else np.nan))
    return pd.DataFrame(rows).round(1)


def paddlewheel_spin_states() -> pd.DataFrame:
    spin = pd.read_csv(ROOT / "results/final/table_spin_solutions.csv")
    rows = []
    for name, g in spin.groupby("name", sort=False):
        fm = g[g.start == "fm-start"].iloc[0]
        label = g[g.label.astype(bool)]
        row = dict(name=name, metal=fm.metal, fm_start_state=fm.spin_state,
                   fm_start_sum_abs_metal_moment=fm.mag_sum_abs_metal, fm_start_total_moment=fm.total_magnetization,
                   fm_start_gap_eV=fm.gap_eV, fm_start_scf_converged=bool(fm.scf_converged))
        if len(label):
            lab = label.iloc[0]
            row.update(label_start=lab.start, label_state=lab.spin_state, label_gap_eV=lab.gap_eV,
                       label_energy_minus_fm_start_energy_eV=lab.dE_vs_fm_start_eV)
        else:
            row.update(label_start="no label")
        rows.append(row)
    return pd.DataFrame(rows)


def xtb_sample(qmof_csv: Path | None) -> pd.DataFrame:
    """Composition of the 2,000-structure sample of the xTB benchmark, by stratum."""
    sample = pd.read_csv(ROOT / "data/xtb/qmof_validation_subset.csv")
    gaps = None
    if qmof_csv is not None:
        gaps = pd.to_numeric(pd.read_csv(qmof_csv, low_memory=False)["outputs.pbe.bandgap"], errors="coerce").dropna()
    rows = []
    for tier, g in sample.groupby("tier", sort=True):
        low, high = float(g.bandgap_pbe_eV.min()), float(g.bandgap_pbe_eV.max())
        row = dict(stratum=tier, n=len(g), pct_of_sample=100 * len(g) / len(sample), min_PBE_gap_eV=low,
                   max_PBE_gap_eV=high, median_PBE_gap_eV=float(g.bandgap_pbe_eV.median()))
        if gaps is not None:
            row["pct_of_QMOF_in_this_gap_range"] = 100 * float(((gaps >= low) & (gaps <= high)).mean())
        rows.append(row)
    return pd.DataFrame(rows).round(3)


def qmof_provenance(qmof_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    from sklearn.ensemble import ExtraTreesRegressor
    from sklearn.metrics import mean_absolute_error, r2_score
    from sklearn.model_selection import train_test_split

    from mofal.features import FEATURE_SETS, featurize_qmof

    spec = importlib.util.spec_from_file_location("bench", ROOT / "scripts/00_qmof_benchmark.py")
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)

    df = featurize_qmof(pd.read_csv(qmof_csv, low_memory=False))
    synthesised = df["info.synthesized"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    y = df["gap_PBE"].to_numpy()
    y_cls = (y < bench.THRESHOLD).astype(int)
    idx_tr, idx_te = train_test_split(np.arange(len(df)), test_size=0.2, random_state=bench.SEED, stratify=y_cls)
    archived = set(pd.read_csv(ROOT / "results/benchmark/test_ids.csv").qmof_id)
    assert set(df.iloc[idx_te]["qmof_id"]) == archived, "the hold-out set differs from results/benchmark/test_ids.csv"

    counts = []
    for name, idx in (("all", np.arange(len(df))), ("training (80 %)", idx_tr), ("hold-out (20 %)", idx_te)):
        s = synthesised[idx]
        counts.append(dict(set=name, n=len(idx), synthesised=int(s.sum()), hypothetical=int((~s).sum()),
                           pct_hypothetical=round(100 * (~s).mean(), 1)))

    numeric, categorical = FEATURE_SETS["C_geometry_composition_elements"]
    model = ExtraTreesRegressor(n_estimators=500, max_features="sqrt", min_samples_leaf=1, n_jobs=-1,
                                random_state=bench.SEED)   # the benchmark model of scripts/00
    pipe = bench.make_pipe(model, numeric, categorical, False)
    X = df[numeric + categorical]
    pipe.fit(X.iloc[idx_tr], y[idx_tr])
    pred = pipe.predict(X.iloc[idx_te])
    truth, part = y[idx_te], synthesised[idx_te]
    metrics = []
    for name, mask in (("hold-out, all", np.ones(len(truth), bool)), ("hold-out, synthesised", part),
                       ("hold-out, hypothetical", ~part)):
        t, p = truth[mask], pred[mask]
        metrics.append(dict(subset=name, n=int(mask.sum()), mean_PBE_gap_eV=t.mean(), pct_gap_lt_1_eV=100 * (t < 1).mean(),
                            R2=r2_score(t, p), MAE_eV=mean_absolute_error(t, p), bias_eV=(p - t).mean()))
    return pd.DataFrame(counts), pd.DataFrame(metrics).round(3)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--qmof", default=None, help="qmof.csv of the QMOF database (not distributed here)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    tables = {"error_summary": error_summary(), "cost_summary": cost_summary(),
              "paddlewheel_spin_states": paddlewheel_spin_states()}
    tables["xtb_sample"] = xtb_sample(Path(args.qmof) if args.qmof else None)
    if args.qmof:
        tables["qmof_provenance"], tables["qmof_holdout_by_provenance"] = qmof_provenance(Path(args.qmof))
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False)
        print(f"\n== {name}\n{table.to_string(index=False)}")


if __name__ == "__main__":
    main()
