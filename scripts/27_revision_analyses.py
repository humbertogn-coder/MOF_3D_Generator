#!/usr/bin/env python3
"""Analyses added for the revision. No new DFT and no new xTB: everything is computed from
archived results, from QMOF and from inexpensive model fits (minutes on two cores).

  A  retro        paired statistics of the retrospective benchmark, exact expectation of random
                  selection, diversity of the selections (needs scripts/26_retro_selections.py)
  B  baseline     simple chemistry baselines against the ExtraTrees model on the QMOF hold-out
                  set and on the 18 prospective labels
  C  generalize   duplicates between training and hold-out sets, grouped cross-validation,
                  leave-one-metal-out
  D  paired       model and GFN1-xTB errors on the same labelled frameworks
  E  chemistry    matched linker substitutions and spin solutions of the labels
  F  uncertainty  tree spread against the absolute error (QMOF, out of fold; prospective labels)
  G  routing      chemistry-conditioned choice between the model and periodic GFN1-xTB on the
                  2,000 QMOF structures with xTB gaps, with out-of-fold model predictions

Usage:  python scripts/27_revision_analyses.py --qmof data/external/qmof.csv [--only A,B,...]
Output: results/revision/*.csv and results/revision/revision_numbers.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.features import FEATURE_SET_C, FEATURE_SETS, featurize_qmof  # noqa: E402
from mofal.surrogate import train_ensemble  # noqa: E402

OUT = ROOT / "results/revision"
OPEN_3D = {"Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu"}   # the definition of scripts/14
# elements excluded when the xTB sample was drawn (data/xtb/selection_report.txt)
XTB_EXCLUDED = set("Ce Dy Er Eu Gd Ho La Lu Nd Pm Pr Sm Tb Tm Yb Ac Am Bh Bk Cf Cm Cn Db Ds Es Fl Fm Fr Hs Lr Lv Mc Md "
                   "Mt Nh No Np Og Pa Pu Ra Rf Rg Sg Th Ts U At Po Rn Tc".split())
GAP_BINS = [0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 10.0]


def group_of(formula: str) -> str:
    """Electronic group as in scripts/14_xtb_analysis.py."""
    import re

    from ase.data import atomic_numbers
    comp: dict = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        comp[el] = comp.get(el, 0) + (int(n) if n else 1)
    if set(comp) & OPEN_3D:
        return "open-shell 3d"
    return "closed-shell" if sum(atomic_numbers[e] * k for e, k in comp.items()) % 2 == 0 else "other"
SEED = 42
NUM: dict = {}


def boot_ci(x, n=10000, seed=0, stat=np.mean):
    """95 % percentile bootstrap interval of a statistic of x (resampling the rows of x)."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n, len(x)))
    s = stat(x[idx], axis=1)
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


def boot_mae_diff(e1, e2, n=10000, seed=0):
    """Mean and 95 % bootstrap interval of MAE(e1) - MAE(e2) for paired absolute errors."""
    d = np.abs(np.asarray(e1, float)) - np.abs(np.asarray(e2, float))
    lo, hi = boot_ci(d, n, seed)
    return float(d.mean()), lo, hi


def metrics(pred, truth) -> dict:
    pred, truth = np.asarray(pred, float), np.asarray(truth, float)
    from sklearn.metrics import roc_auc_score
    err = pred - truth
    out = dict(n=len(truth), MAE_eV=np.abs(err).mean(), bias_eV=err.mean(),
               median_abs_err_eV=np.median(np.abs(err)), max_abs_err_eV=np.abs(err).max(),
               spearman=spearmanr(pred, truth)[0] if len(truth) > 2 and np.std(pred) > 0 else np.nan)
    low = truth < 1.0
    out["ROC_AUC_gap_lt_1"] = roc_auc_score(low, -pred) if 0 < low.sum() < len(low) and np.std(pred) > 0 else np.nan
    return out


def load_qmof(path) -> pd.DataFrame:
    df = featurize_qmof(pd.read_csv(path, low_memory=False)).reset_index(drop=True)
    df["primary_metal"] = df["cat_primary_metal"].astype(str)
    comp = df["info.formula"].str.findall(r"([A-Z][a-z]?)").map(set)
    df["open_3d"] = comp.map(lambda s: bool(s & OPEN_3D))
    df["elements"] = comp
    return df


def holdout_split(df):
    from sklearn.model_selection import train_test_split
    y_cls = (df.gap_PBE.to_numpy() < 1.0).astype(int)
    tr, te = train_test_split(np.arange(len(df)), test_size=0.2, random_state=SEED, stratify=y_cls)
    archived = set(pd.read_csv(ROOT / "results/benchmark/test_ids.csv").qmof_id)
    assert set(df.iloc[te].qmof_id) == archived, "hold-out set differs from results/benchmark/test_ids.csv"
    return tr, te


# ------------------------------------------------------------------------------------------ A
def part_retro():
    runs = pd.read_csv(ROOT / "results/retro_al/retro_al_runs.csv")
    sel = runs.dropna(subset=["n_after"])
    rows, pair_rows = [], []
    for labels in (27, 59):
        s = sel[sel.n_after == labels].pivot(index="repeat", columns="strategy", values="hits_lt_0p5")
        pool = sel[sel.n_after == labels].groupby("repeat").pool_n_lt_0p5.first()
        s["expected_random"] = pool * labels / 150.0          # hypergeometric mean for each pool
        for strat in s.columns:
            lo, hi = boot_ci(s[strat])
            rows.append(dict(labels=labels, strategy=strat, mean_hits=s[strat].mean(), sd=s[strat].std(ddof=1),
                             ci95_low=lo, ci95_high=hi, n_repeats=len(s)))
        for a, b in (("paper", "paper_static"), ("paper", "random"), ("paper", "expected_random"),
                     ("greedy", "paper"), ("lcb", "paper"), ("random", "expected_random"),
                     ("paper", "uncertainty")):
            d = s[a] - s[b]
            lo, hi = boot_ci(d)
            pair_rows.append(dict(labels=labels, a=a, b=b, mean_a=s[a].mean(), mean_b=s[b].mean(),
                                  mean_diff=d.mean(), ci95_low=lo, ci95_high=hi,
                                  ratio_of_means=s[a].mean() / s[b].mean(),
                                  repeats_a_gt_b=int((d > 0).sum()), repeats_a_lt_b=int((d < 0).sum()),
                                  repeats_equal=int((d == 0).sum())))
        if labels == 27:
            NUM["retro_pool_hits_mean"] = float(pool.mean())
            NUM["retro_pool_hits_min"], NUM["retro_pool_hits_max"] = int(pool.min()), int(pool.max())
            # sampling distribution of the mean of 20 random selections (hypergeometric, exact pools)
            rng = np.random.default_rng(0)
            sims = np.array([[rng.hypergeometric(k, 150 - k, labels) for k in pool] for _ in range(20000)])
            m = sims.mean(axis=1)
            NUM["retro_random_expected_27"] = float(s["expected_random"].mean())
            NUM["retro_random_measured_27"] = float(s["random"].mean())
            NUM["retro_random_mean20_sd"] = float(m.std())
            NUM["retro_random_p_mean20_le_measured"] = float((m <= s["random"].mean() + 1e-9).mean())
            NUM["retro_ratio_vs_measured_random"] = float(s["paper"].mean() / s["random"].mean())
            NUM["retro_ratio_vs_expected_random"] = float(s["paper"].mean() / s["expected_random"].mean())
    pd.DataFrame(rows).round(3).to_csv(OUT / "retro_hits_ci.csv", index=False)
    pairs = pd.DataFrame(pair_rows).round(3)
    pairs.to_csv(OUT / "retro_paired_differences.csv", index=False)

    # accuracy on the fixed external test set: change relative to the initial model, per repeat
    acc = runs.pivot_table(index=["repeat", "strategy"], columns="n_before", values="test_MAE")
    arows = []
    for strat in ("paper", "random", "greedy", "lcb", "uncertainty"):
        a = acc.xs(strat, level="strategy")
        for labels in (27, 59):
            d = (a[labels] - a[0]) * 1000.0
            lo, hi = boot_ci(d)
            arows.append(dict(strategy=strat, labels=labels, dMAE_meV=d.mean(), ci95_low=lo, ci95_high=hi,
                              repeats_improved=int((d < 0).sum())))
    a_p, a_r = acc.xs("paper", level="strategy"), acc.xs("random", level="strategy")
    for labels in (27, 59):
        d = (a_p[labels] - a_r[labels]) * 1000.0
        lo, hi = boot_ci(d)
        arows.append(dict(strategy="paper minus random", labels=labels, dMAE_meV=d.mean(), ci95_low=lo,
                          ci95_high=hi, repeats_improved=int((d < 0).sum())))
    pd.DataFrame(arows).round(2).to_csv(OUT / "retro_test_mae_change.csv", index=False)

    p = pairs[(pairs.labels == 27)].set_index(["a", "b"])
    for (a, b), key in ((("paper", "paper_static"), "retro_diff_paper_static"),
                        (("paper", "expected_random"), "retro_diff_paper_expected"),
                        (("greedy", "paper"), "retro_diff_greedy_paper")):
        NUM[key] = [float(p.loc[(a, b), "mean_diff"]), float(p.loc[(a, b), "ci95_low"]), float(p.loc[(a, b), "ci95_high"])]

    f = OUT / "retro_selected.csv"
    if f.exists():
        s = pd.read_csv(f)
        s["cum_labels"] = s.iteration.map(dict(enumerate(np.cumsum([11, 8, 8, 8, 8, 8, 8]))))
        drows = []
        for labels in (27, 59):
            g = s[s.cum_labels <= labels].groupby(["repeat", "strategy"])
            d = g.agg(unique_metals=("metal", "nunique"), unique_topologies=("topology", "nunique"),
                      hits=("gap_PBE", lambda x: int((x < 0.5).sum())),
                      max_share_one_metal=("metal", lambda x: x.value_counts(normalize=True).iloc[0]))
            for strat, gg in d.groupby("strategy"):
                drows.append(dict(labels=labels, strategy=strat, n_repeats=len(gg),
                                  unique_metals_mean=gg.unique_metals.mean(), unique_metals_sd=gg.unique_metals.std(ddof=1),
                                  max_share_one_metal_mean=gg.max_share_one_metal.mean(),
                                  unique_topologies_mean=gg.unique_topologies.mean(), hits_mean=gg.hits.mean()))
        pd.DataFrame(drows).round(3).to_csv(OUT / "retro_diversity.csv", index=False)
    else:
        print("  (results/revision/retro_selected.csv not found: diversity skipped)")


# ------------------------------------------------------------------------------------------ B
def part_baseline(df):
    from sklearn.ensemble import ExtraTreesRegressor
    tr, te = holdout_split(df)
    y = df.gap_PBE.to_numpy()
    train, test = df.iloc[tr], df.iloc[te]
    geo = FEATURE_SETS["A_basic_geometry"][0]

    preds = {}
    preds["global median"] = np.full(len(te), np.median(y[tr]))
    med_open = train.groupby("open_3d").gap_PBE.median()
    preds["open-shell 3d flag median"] = test.open_3d.map(med_open).to_numpy()
    med_metal = train.groupby("primary_metal").gap_PBE.median()
    preds["primary metal median"] = test.primary_metal.map(med_metal).fillna(np.median(y[tr])).to_numpy()

    top = train.primary_metal.value_counts().index[:40]
    def design(d):
        X = d[geo].copy()
        for m in top:
            X[f"is_{m}"] = (d.primary_metal == m).astype(float)
        X["open_3d"] = d.open_3d.astype(float)
        return X.fillna(X.median())
    small = ExtraTreesRegressor(n_estimators=500, max_features="sqrt", n_jobs=-1, random_state=SEED)
    small.fit(design(train), y[tr])
    preds["metal identity + geometry (ExtraTrees)"] = small.predict(design(test))

    arch = pd.read_csv(ROOT / "results/surrogate/qmof_holdout_predictions.csv").set_index("qmof_id")
    preds["ExtraTrees, 64 descriptors (this work)"] = arch.loc[test.qmof_id, "pred"].to_numpy()

    rows = []
    truth = y[te]
    prevalence = float((truth < 0.5).mean())
    k = int(round(0.05 * len(te)))
    for name, p in preds.items():
        r = dict(model=name, **metrics(p, truth))
        order = np.argsort(p, kind="stable")[:k]
        r["precision_lowest_5pct_gap_lt_0p5"] = float((truth[order] < 0.5).mean()) if np.std(p) > 0 else np.nan
        rho = []
        for m, g in test.assign(p=p, t=truth).groupby("primary_metal"):
            if len(g) >= 50 and g.p.std() > 0:
                rho.append(spearmanr(g.p, g.t)[0])
        r["median_within_metal_spearman"] = float(np.median(rho)) if rho else np.nan
        r["n_metals_with_50_or_more"] = len(rho) if rho else int((test.primary_metal.value_counts() >= 50).sum())
        rows.append(r)
    out = pd.DataFrame(rows).round(3)
    out["prevalence_gap_lt_0p5"] = round(prevalence, 3)
    out.to_csv(OUT / "baseline_holdout.csv", index=False)

    # the same baselines on the 18 prospective labels (medians from all of QMOF)
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
    med_all = df.groupby("primary_metal").gap_PBE.median()
    n_all = df.groupby("primary_metal").size()
    lab["metal_median"] = lab.metal.map(med_all)
    lab["open_flag_median"] = (~lab.closed_shell).map(df.groupby("open_3d").gap_PBE.median())
    rows = []
    for grp, g in (("open-shell 3d", lab[~lab.closed_shell]), ("closed-shell Zn4O", lab[lab.closed_shell]), ("all", lab)):
        for name, col in (("model before DFT", "mu_prospective"), ("QMOF primary-metal median", "metal_median"),
                          ("QMOF open-shell-flag median", "open_flag_median")):
            rows.append(dict(group=grp, estimate=name, **metrics(g[col], g.gap_dft)))
    pd.DataFrame(rows).round(3).to_csv(OUT / "baseline_prospective.csv", index=False)
    pd.DataFrame({"QMOF_median_gap_eV": med_all, "n_QMOF": n_all}).loc[["Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg"]].round(3) \
        .to_csv(OUT / "qmof_metal_medians.csv")
    NUM["qmof_median_gap_by_metal"] = {m: round(float(med_all[m]), 3) for m in ("Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg")}


# ------------------------------------------------------------------------------------------ C
def oof_predictions(df, groups, n_splits=5):
    """Out-of-fold mu and sigma_tree for every QMOF entry (one ExtraTrees member per fold)."""
    from sklearn.model_selection import GroupKFold, KFold
    y = df.gap_PBE.to_numpy()
    mu, sg, fold = np.zeros(len(df)), np.zeros(len(df)), np.zeros(len(df), int)
    if groups is None:
        splits = KFold(n_splits, shuffle=True, random_state=SEED).split(df)
    else:
        splits = GroupKFold(n_splits).split(df, y, groups)
    for k, (tr, te) in enumerate(splits):
        m = train_ensemble(df.iloc[tr][FEATURE_SET_C + ["gap_PBE"]], seeds=(SEED,))
        p = m.predict(df.iloc[te])
        mu[te], sg[te], fold[te] = p.mu.to_numpy(), p.sigma_tree.to_numpy(), k
    return mu, sg, fold


def part_generalize(df):
    tr, te = holdout_split(df)
    y = df.gap_PBE.to_numpy()
    rf = df["info.formula_reduced"].astype(str)
    key = df["info.mofid.mofkey"]
    train_rf = set(rf.iloc[tr])
    dup = rf.iloc[te].isin(train_rf).to_numpy()
    arch = pd.read_csv(ROOT / "results/surrogate/qmof_holdout_predictions.csv").set_index("qmof_id")
    p = arch.loc[df.iloc[te].qmof_id, "pred"].to_numpy()
    rows = [dict(subset="hold-out, reduced formula also in training", **metrics(p[dup], y[te][dup])),
            dict(subset="hold-out, reduced formula not in training", **metrics(p[~dup], y[te][~dup]))]
    has_key = key.iloc[te].notna().to_numpy()
    train_key = set(key.iloc[tr].dropna())
    dupk = key.iloc[te].isin(train_key).to_numpy()
    rows.append(dict(subset="hold-out, MOFkey also in training", **metrics(p[dupk], y[te][dupk])))
    pd.DataFrame(rows).round(3).to_csv(OUT / "holdout_duplicates.csv", index=False)
    NUM["holdout_n"] = int(len(te))
    NUM["holdout_formula_in_training_n"] = int(dup.sum())
    NUM["holdout_mofkey_in_training_n"] = int(dupk.sum())
    NUM["holdout_with_mofkey_n"] = int(has_key.sum())

    mu_r, _, _ = oof_predictions(df, None)
    mu_g, sg_g, fold_g = oof_predictions(df, rf.to_numpy())
    # predictions only: the QMOF gaps are not copied into the repository
    pd.DataFrame({"qmof_id": df.qmof_id, "mu_oof_grouped": mu_g, "sigma_tree_oof_grouped": sg_g,
                  "fold": fold_g, "mu_oof_random": mu_r}).round(5).to_csv(OUT / "qmof_oof_predictions.csv", index=False)
    rows = [dict(split="5-fold, random", **metrics(mu_r, y)),
            dict(split="5-fold, grouped by reduced formula", **metrics(mu_g, y))]
    for name, mask in (("open-shell 3d", df.open_3d.to_numpy()), ("no open-shell 3d metal", ~df.open_3d.to_numpy())):
        rows.append(dict(split=f"grouped by reduced formula, {name}", **metrics(mu_g[mask], y[mask])))

    lomo = []
    for metal in ("Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg"):
        has = df.elements.map(lambda s: metal in s).to_numpy()
        m = train_ensemble(df[~has][FEATURE_SET_C + ["gap_PBE"]], seeds=(SEED,))
        pm = m.predict(df[has]).mu.to_numpy()
        lomo.append(dict(metal=metal, n=int(has.sum()), median_gap_eV=float(np.median(y[has])),
                         MAE_left_out_eV=float(np.abs(pm - y[has]).mean()), bias_left_out_eV=float((pm - y[has]).mean()),
                         spearman_left_out=float(spearmanr(pm, y[has])[0]),
                         MAE_grouped_cv_eV=float(np.abs(mu_g[has] - y[has]).mean()),
                         spearman_grouped_cv=float(spearmanr(mu_g[has], y[has])[0])))
    pd.DataFrame(rows).round(3).to_csv(OUT / "grouped_cv.csv", index=False)
    pd.DataFrame(lomo).round(3).to_csv(OUT / "leave_one_metal_out.csv", index=False)


# ------------------------------------------------------------------------------------------ D
def part_paired():
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
    est = {"model before DFT": "mu_prospective", "xTB, as-assembled geometry": "pormake",
           "xTB, pre-relaxed geometry": "chgnet", "xTB, DFT geometry": "dft"}
    long = []
    for _, r in lab.iterrows():
        for name, col in est.items():
            if pd.notna(r[col]):
                long.append(dict(name=r["name"], group="closed-shell Zn4O" if r.closed_shell else "open-shell 3d",
                                 estimate=name, value_eV=r[col], gap_dft_eV=r.gap_dft, error_eV=r[col] - r.gap_dft))
    pd.DataFrame(long).round(4).to_csv(OUT / "paired_residuals_labels.csv", index=False)
    rows, diffs = [], []
    for grp, g in (("closed-shell Zn4O", lab[lab.closed_shell]), ("open-shell 3d", lab[~lab.closed_shell])):
        common = g.dropna(subset=list(est.values()))
        for name, col in est.items():
            rows.append(dict(group=grp, cases="all with this estimate", estimate=name, **metrics(g[col].dropna(), g.gap_dft[g[col].notna()])))
            rows.append(dict(group=grp, cases="common to all four", estimate=name, **metrics(common[col], common.gap_dft)))
        for name, col in list(est.items())[1:]:
            c = g.dropna(subset=[col])
            d, lo, hi = boot_mae_diff(c[col] - c.gap_dft, c.mu_prospective - c.gap_dft)
            better = int((np.abs(c[col] - c.gap_dft) < np.abs(c.mu_prospective - c.gap_dft)).sum())
            diffs.append(dict(group=grp, comparison=f"{name} minus model", n=len(c), MAE_difference_eV=d,
                              ci95_low=lo, ci95_high=hi, cases_xtb_closer=better))
    res = pd.DataFrame(rows).drop(columns=["ROC_AUC_gap_lt_1"]).round(3)
    res.to_csv(OUT / "paired_model_xtb_labels.csv", index=False)
    pd.DataFrame(diffs).round(3).to_csv(OUT / "paired_model_xtb_differences.csv", index=False)
    missing = lab[lab.chgnet.isna()]["name"].tolist()
    NUM["labels_without_prerelaxed_xtb"] = missing


# ------------------------------------------------------------------------------------------ E
def part_chemistry():
    fam = pd.read_csv(ROOT / "results/final/table_family_series.csv")
    be = pd.read_csv(ROOT / "results/band_edges/band_edge_character.csv").set_index("name")
    rows = []
    for family, g in fam.groupby("family", sort=False):
        g = g.join(be[["VB_metal", "VB_oxo", "VB_Ocarb", "VB_linker", "CB_metal", "CB_Ocarb", "CB_linker"]], on="name")
        ref = g[g.linker == "BDC"]
        for _, r in g.iterrows():
            rows.append(dict(family=family, linker=r.linker, gap_eV=r.gap_eV, spin_state=r.spin_state,
                             gap_minus_BDC_parent_eV=(r.gap_eV - ref.gap_eV.iloc[0]) if len(ref) else np.nan,
                             gap_minus_family_max_eV=r.gap_eV - g.gap_eV.max(),
                             VB_metal=r.VB_metal, VB_Ocarb=r.VB_Ocarb, VB_linker=r.VB_linker,
                             CB_metal=r.CB_metal, CB_Ocarb=r.CB_Ocarb, CB_linker=r.CB_linker))
    d = pd.DataFrame(rows).round(3)
    d.to_csv(OUT / "matched_linker_series.csv", index=False)
    span = d.groupby("family", sort=False).gap_eV.agg(n="size", min="min", max="max")
    span["range_eV"] = span["max"] - span["min"]
    span.round(3).to_csv(OUT / "family_gap_ranges.csv")
    NUM["family_gap_range_eV"] = {k: round(float(v), 3) for k, v in span.range_eV.items()}

    sp = pd.read_csv(ROOT / "data/dft/spin_solutions.csv")
    rows = []
    for name, g in sp.groupby("name", sort=False):
        g = g[g.scf_converged]
        if g.empty:
            continue
        e0 = g.energy_eV.min()
        for _, r in g.iterrows():
            rows.append(dict(name=name, start=r.start, energy_minus_lowest_eV=r.energy_eV - e0, gap_eV=r.gap_eV,
                             sum_abs_metal_moment=r.mag_sum_abs_metal, total_moment=r.total_magnetization,
                             lowest=bool(abs(r.energy_eV - e0) < 1e-9)))
    s = pd.DataFrame(rows).round(4)
    s.to_csv(OUT / "spin_solutions_relative.csv", index=False)
    rng = s.groupby("name").gap_eV.agg(["min", "max"])
    NUM["spin_gap_spread_max_eV"] = round(float((rng["max"] - rng["min"]).max()), 3)


# ------------------------------------------------------------------------------------------ F
def part_uncertainty(df):
    f = OUT / "qmof_oof_predictions.csv"
    if not f.exists():
        print("  (run part C first)")
        return
    o = pd.read_csv(f).merge(df[["qmof_id", "open_3d", "gap_PBE"]], on="qmof_id")
    o["abs_err"] = (o.mu_oof_grouped - o.gap_PBE).abs()
    o["z"] = o.abs_err / o.sigma_tree_oof_grouped
    rows = []
    for name, g in (("all", o), ("open-shell 3d", o[o.open_3d]), ("no open-shell 3d metal", o[~o.open_3d])):
        rows.append(dict(set="QMOF, out of fold (grouped)", group=name, n=len(g), MAE_eV=g.abs_err.mean(),
                         mean_sigma_eV=g.sigma_tree_oof_grouped.mean(),
                         spearman_abs_err_sigma=spearmanr(g.abs_err, g.sigma_tree_oof_grouped)[0],
                         frac_within_1_sigma=(g.z <= 1).mean(), frac_within_2_sigma=(g.z <= 2).mean()))
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
    lab["abs_err"] = (lab.mu_prospective - lab.gap_dft).abs()
    lab["z"] = lab.abs_err / lab.sigma_prospective
    for name, g in (("all", lab), ("open-shell 3d", lab[~lab.closed_shell]), ("closed-shell Zn4O", lab[lab.closed_shell])):
        rows.append(dict(set="prospective labels", group=name, n=len(g), MAE_eV=g.abs_err.mean(),
                         mean_sigma_eV=g.sigma_prospective.mean(),
                         spearman_abs_err_sigma=spearmanr(g.abs_err, g.sigma_prospective)[0] if len(g) > 5 else np.nan,
                         frac_within_1_sigma=(g.z <= 1).mean(), frac_within_2_sigma=(g.z <= 2).mean()))
    pd.DataFrame(rows).round(3).to_csv(OUT / "uncertainty_summary.csv", index=False)
    o["bin"] = pd.qcut(o.sigma_tree_oof_grouped, 10, labels=False)
    b = o.groupby("bin").agg(n=("abs_err", "size"), mean_sigma_eV=("sigma_tree_oof_grouped", "mean"),
                             MAE_eV=("abs_err", "mean"), frac_within_1_sigma=("z", lambda z: (z <= 1).mean()),
                             frac_within_2_sigma=("z", lambda z: (z <= 2).mean()))
    b.round(3).to_csv(OUT / "uncertainty_bins.csv")


# ------------------------------------------------------------------------------------------ G
def part_routing(df):
    f = OUT / "qmof_oof_predictions.csv"
    if not f.exists():
        print("  (run part C first)")
        return
    x = pd.read_csv(ROOT / "results/xtb/xtb_merged.csv")
    x = x[(x.status == "ok") & x.gap_periodic.notna() & (x.group != "other")]
    o = pd.read_csv(f).merge(df[["qmof_id", "gap_PBE"]], on="qmof_id")
    d = x.merge(o, on="qmof_id", how="inner")
    assert len(d) == len(x), "xTB structures missing from QMOF"
    d["open"] = d.group == "open-shell 3d"
    d["ml"], d["xtb"], y = d.mu_oof_grouped, d.gap_periodic, d.gap_pbe.to_numpy()
    d["routed"] = np.where(d.open, d.ml, d.xtb)          # the rule suggested by the prospective labels
    d["anti_routed"] = np.where(d.open, d.xtb, d.ml)     # the opposite rule, as a control
    d["average"] = 0.5 * (d.ml + d.xtb)

    # linear calibration of the xTB gap per group, fitted out of fold (5 folds, seed 42)
    from sklearn.model_selection import KFold
    d["xtb_cal"] = np.nan
    for _, g in d.groupby("open"):
        for tr, te in KFold(5, shuffle=True, random_state=SEED).split(g):
            a, b = np.polyfit(g.xtb.iloc[tr], g.gap_pbe.iloc[tr], 1)
            d.loc[g.index[te], "xtb_cal"] = a * g.xtb.iloc[te] + b
    d["routed_cal"] = np.where(d.open, d.ml, d.xtb_cal)

    # Weights that restore the gap distribution of the pool the sample was drawn from (QMOF without
    # the elements excluded in data/xtb/selection_report.txt), by group and PBE-gap bin. The weights
    # are checked on the model: its weighted error in the sample must equal its error in the pool.
    o["g"] = o.qmof_id.map(df.set_index("qmof_id")["info.formula"].map(group_of))
    excl = o.qmof_id.map(df.set_index("qmof_id").elements.map(lambda e: bool(e & XTB_EXCLUDED)))
    pool = o[~excl & (o.g != "other")].copy()
    pool["bin"] = pd.cut(pool.gap_PBE, GAP_BINS, include_lowest=True)
    d["g"] = np.where(d.open, "open-shell 3d", "closed-shell")
    d["bin"] = pd.cut(d.gap_pbe, GAP_BINS, include_lowest=True)
    pc = pool.groupby(["g", "bin"], observed=False).size()
    sc = d.groupby(["g", "bin"], observed=False).size()
    w = (pc / pc.sum()) / (sc / sc.sum())
    d["w"] = [w[(g, b)] for g, b in zip(d.g, d.bin)]
    NUM["xtb_pool_n"] = int(len(pool))
    NUM["xtb_pool_share_in_cells_without_sample"] = float(pc[sc == 0].sum() / pc.sum())
    pool_err = (pool.mu_oof_grouped - pool.gap_PBE).abs()

    def wmae(g, col):
        return float(np.average((g[col] - g.gap_pbe).abs(), weights=g.w))

    def wboot(g, fn, n=4000, seed=0):
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, len(g), size=(n, len(g)))
        a = g.reset_index(drop=True)
        vals = [fn(a.iloc[i]) for i in idx]
        return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

    ests = ["ml", "xtb", "xtb_cal", "routed", "routed_cal", "anti_routed", "average"]
    label = {"ml": "model (out of fold)", "xtb": "periodic GFN1-xTB", "xtb_cal": "periodic GFN1-xTB, linear calibration",
             "routed": "chemistry rule: model if open-shell 3d, xTB otherwise",
             "routed_cal": "chemistry rule with calibrated xTB", "anti_routed": "opposite rule (control)",
             "average": "mean of model and xTB"}
    rows, check = [], []
    for grp, g, pg in (("all", d, pool), ("open-shell 3d", d[d.open], pool[pool.g == "open-shell 3d"]),
                       ("closed-shell", d[~d.open], pool[pool.g == "closed-shell"])):
        check.append(dict(group=grp, n_sample=len(g), n_pool=len(pg), effective_n=float(g.w.sum() ** 2 / (g.w ** 2).sum()),
                          model_MAE_pool_eV=float(pool_err.loc[pg.index].mean()),
                          model_MAE_sample_weighted_eV=wmae(g, "ml"),
                          model_MAE_sample_unweighted_eV=float((g.ml - g.gap_pbe).abs().mean())))
        for e in ests:
            err = (g[e] - g.gap_pbe)
            lo, hi = boot_ci(err.abs())
            wlo, whi = wboot(g, lambda a, e=e: wmae(a, e)) if e in ("ml", "xtb", "routed") else (np.nan, np.nan)
            rows.append(dict(group=grp, estimate=label[e], n=len(g), MAE_eV=err.abs().mean(), ci95_low=lo, ci95_high=hi,
                             bias_eV=err.mean(), spearman=spearmanr(g[e], g.gap_pbe)[0],
                             MAE_weighted_to_pool_eV=wmae(g, e), weighted_ci95_low=wlo, weighted_ci95_high=whi))
    pd.DataFrame(rows).round(3).to_csv(OUT / "routing_qmof.csv", index=False)
    pd.DataFrame(check).round(3).to_csv(OUT / "routing_weight_check.csv", index=False)

    drows = []
    for grp, g in (("all", d), ("open-shell 3d", d[d.open]), ("closed-shell", d[~d.open])):
        for a, b in (("routed", "ml"), ("routed", "xtb"), ("routed_cal", "ml"), ("xtb", "ml"), ("xtb_cal", "ml"),
                     ("average", "ml")):
            diff, lo, hi = boot_mae_diff(g[a] - g.gap_pbe, g[b] - g.gap_pbe)
            fn = lambda x, a=a, b=b: wmae(x, a) - wmae(x, b)
            wlo, whi = wboot(g, fn) if (a, b) in (("routed", "ml"), ("routed", "xtb"), ("xtb", "ml")) else (np.nan, np.nan)
            drows.append(dict(group=grp, a=label[a], b=label[b], n=len(g), MAE_a_minus_MAE_b_eV=diff, ci95_low=lo,
                              ci95_high=hi, weighted_to_pool_eV=fn(g), weighted_ci95_low=wlo, weighted_ci95_high=whi))
    pd.DataFrame(drows).round(3).to_csv(OUT / "routing_qmof_differences.csv", index=False)

    # by PBE-gap stratum and group: where does each estimate win?
    srows = []
    for (tier, op), g in d.groupby(["tier", "open"]):
        srows.append(dict(stratum=tier, group="open-shell 3d" if op else "closed-shell", n=len(g),
                          MAE_model_eV=(g.ml - g.gap_pbe).abs().mean(), MAE_xtb_eV=(g.xtb - g.gap_pbe).abs().mean(),
                          MAE_xtb_calibrated_eV=(g.xtb_cal - g.gap_pbe).abs().mean()))
    pd.DataFrame(srows).round(3).to_csv(OUT / "routing_by_stratum.csv", index=False)

    # are the QMOF structures of the xTB sample in the training set of the published model?
    tr, te = holdout_split(df)
    in_train = d.qmof_id.isin(set(df.iloc[tr].qmof_id))
    NUM["xtb_sample_n_used"] = int(len(d))
    NUM["xtb_sample_in_training_of_benchmark_model"] = int(in_train.sum())
    d[["qmof_id", "tier", "group", "gap_pbe", "ml", "xtb", "xtb_cal", "routed", "w"]].round(4) \
        .to_csv(OUT / "routing_qmof_per_structure.csv", index=False)

    # the same rule on the 18 prospective labels (not independent: the rule was suggested by them)
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv").dropna(subset=["chgnet"])
    lab["routed"] = np.where(lab.closed_shell, lab.chgnet, lab.mu_prospective)
    rows = []
    for name, col in (("model before DFT", "mu_prospective"), ("xTB, pre-relaxed geometry", "chgnet"),
                      ("chemistry rule", "routed")):
        rows.append(dict(estimate=name, **metrics(lab[col], lab.gap_dft)))
    pd.DataFrame(rows).drop(columns=["ROC_AUC_gap_lt_1"]).round(3).to_csv(OUT / "routing_prospective_labels.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qmof", default=str(ROOT / "data/external/qmof.csv"))
    ap.add_argument("--only", default="A,B,C,D,E,F,G")
    args = ap.parse_args()
    only = set(args.only.split(","))
    OUT.mkdir(parents=True, exist_ok=True)
    nf = OUT / "revision_numbers.json"
    if nf.exists():
        NUM.update(json.loads(nf.read_text(encoding="utf-8")))
    df = load_qmof(args.qmof) if only & set("BCFG") else None
    for key, fn, needs in (("A", part_retro, False), ("B", part_baseline, True), ("C", part_generalize, True),
                           ("D", part_paired, False), ("E", part_chemistry, False), ("F", part_uncertainty, True),
                           ("G", part_routing, True)):
        if key in only:
            print(f"[{key}] {fn.__name__}", flush=True)
            fn(df) if needs else fn()
    nf.write_text(json.dumps(NUM, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print("written to", OUT)


if __name__ == "__main__":
    main()
