#!/usr/bin/env python3
"""Figures of the revision analyses, drawn from results/revision/ (scripts/26 and 27) and from
the archived tables. No calculation is made here.

Usage:  python scripts/28_revision_figures.py [--only name,name]
Output: results/figures/rev_<name>.pdf and .png
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.labels import chem  # noqa: E402

REV = ROOT / "results/revision"
MM = 1 / 25.4
SINGLE, ONEHALF, DOUBLE = 90 * MM, 140 * MM, 190 * MM
BLUE, ORANGE, AQUA, GRAY, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#8a8984", "#7a5bd0"
INK, INK2 = "#0b0b0b", "#52514e"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#e6e5e1", "grid.linewidth": 0.5, "lines.linewidth": 1.5,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.dpi": 300,
})
STRAT = {"random": ("random", GRAY), "uncertainty": ("uncertainty", VIOLET), "paper_static": ("rule, static", "#9cc3f0"),
         "paper": ("rule", BLUE), "lcb": ("LCB", AQUA), "greedy": ("greedy", ORANGE)}


def save(fig, name):
    out = ROOT / "results/figures"
    fig.savefig(out / f"rev_{name}.pdf")
    fig.savefig(out / f"rev_{name}.png")
    plt.close(fig)
    print("  rev_" + name)


def panel(ax, letter):
    ax.text(-0.02, 1.04, f"({letter})", transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")


def fam_label(name: str) -> str:
    t = pd.read_csv(ROOT / "results/final/table_family_series.csv").set_index("name")
    return chem(f"{t.at[name, 'family']}, {t.at[name, 'linker']}")


# ---------------------------------------------------------------------------------------------
def retro():
    runs = pd.read_csv(ROOT / "results/retro_al/retro_al_runs.csv")
    ci = pd.read_csv(REV / "retro_hits_ci.csv").set_index(["labels", "strategy"])
    mae = pd.read_csv(REV / "retro_test_mae_change.csv").set_index(["strategy", "labels"])
    div = REV / "retro_diversity.csv"
    ncol = 3 if div.exists() else 2
    fig, axes = plt.subplots(1, ncol, figsize=(DOUBLE, 60 * MM), gridspec_kw={"wspace": 0.62})
    ax = axes[0]
    s27 = runs[runs.n_after == 27]
    order = list(STRAT)
    rng = np.random.default_rng(0)
    for k, s in enumerate(order):
        y = s27[s27.strategy == s].hits_lt_0p5.to_numpy()
        ax.scatter(k + rng.uniform(-0.16, 0.16, len(y)), y, s=7, color=STRAT[s][1], alpha=0.45, lw=0)
        r = ci.loc[(27, s)]
        ax.errorbar(k, r.mean_hits, yerr=[[r.mean_hits - r.ci95_low], [r.ci95_high - r.mean_hits]], fmt="o", ms=4,
                    color=INK, capsize=2.5, lw=1, zorder=3)
    e = ci.loc[(27, "expected_random"), "mean_hits"]
    ax.axhline(e, color=GRAY, lw=0.9, ls="--")
    ax.text(len(order) - 0.45, e + 0.4, "expectation of\nrandom selection", fontsize=6, color=INK2, ha="right", va="bottom")
    ax.set_xticks(range(len(order)), [STRAT[s][0] for s in order], rotation=40, ha="right")
    ax.set_ylabel("structures with PBE gap < 0.5 eV\namong 27 labels")
    panel(ax, "a")
    ax = axes[1]
    for s in ("random", "uncertainty", "paper", "lcb", "greedy"):
        x = ci.loc[(27, s), "mean_hits"]
        r = mae.loc[(s, 27)]
        ax.errorbar(x, -r.dMAE_meV, yerr=[[r.ci95_high - r.dMAE_meV], [r.dMAE_meV - r.ci95_low]],
                    xerr=[[x - ci.loc[(27, s), "ci95_low"]], [ci.loc[(27, s), "ci95_high"] - x]],
                    fmt="o", ms=5, color=STRAT[s][1], capsize=2, lw=1)
        ax.annotate(STRAT[s][0], (x, -r.dMAE_meV), xytext=(5, 6) if s != "greedy" else (-6, 7), textcoords="offset points", fontsize=6.5, ha="left" if s != "greedy" else "right")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel("low-gap structures among 27 labels")
    ax.set_ylabel("decrease of the test MAE\nafter 27 labels (meV)")
    panel(ax, "b")
    if div.exists():
        d = pd.read_csv(div)
        d = d[d.labels == 27].set_index("strategy")
        ax = axes[2]
        for k, s in enumerate(order):
            ax.bar(k, 100 * d.at[s, "max_share_one_metal_mean"], color=STRAT[s][1], width=0.62)
            ax.text(k, 100 * d.at[s, "max_share_one_metal_mean"] + 1.5, f"{d.at[s, 'unique_metals_mean']:.1f}", ha="center", fontsize=6.5)
        ax.set_xticks(range(len(order)), [STRAT[s][0] for s in order], rotation=40, ha="right")
        ax.set_ylabel("share of the most frequent\nmetal among 27 labels (%)")
        ax.set_ylim(0, 80)
        ax.text(0.98, 0.99, "numbers: metals selected", transform=ax.transAxes, fontsize=6, color=INK2, va="top", ha="right")
        panel(ax, "c")
    save(fig, "retro_paired")


def outcomes():
    ev = pd.read_csv(ROOT / "results/tables/table_2_al_eval.csv").iloc[:3]
    cs = pd.read_csv(ROOT / "results/checks/cost_summary.csv").iloc[:3]
    fig, (a, b) = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM), gridspec_kw={"wspace": 0.3})
    x = np.arange(3)
    acc, col, oth = ev["Accepted"].to_numpy(), ev["Collapsed / sheared"].to_numpy(), ev["Other failures"].to_numpy()
    a.bar(x, acc, color=BLUE, width=0.6, label="accepted label")
    a.bar(x, col, bottom=acc, color=ORANGE, width=0.6, label="collapsed or sheared")
    a.bar(x, oth, bottom=acc + col, color=GRAY, width=0.6, label="not converged")
    a.set_xticks(x, ["iteration 0", "iteration 1", "iteration 2"])
    a.set_ylabel("frameworks computed with DFT")
    a.legend(frameon=False, loc="upper right")
    a.set_ylim(0, 17)
    panel(a, "a")
    w, wo = cs.core_h_frameworks_with_label.to_numpy() / 1000, cs.core_h_frameworks_without_label.to_numpy() / 1000
    b.bar(x, w, color=BLUE, width=0.6, label="frameworks with a label")
    b.bar(x, wo, bottom=w, color="#f3b49b", width=0.6, label="frameworks without a label")
    for k in range(3):
        b.text(k, w[k] + wo[k] + 0.25, f"{cs.core_h_per_label.iloc[k]:,.0f}\nper label", ha="center", fontsize=6.5, color=INK2)
    b.set_xticks(x, ["iteration 0", "iteration 1", "iteration 2"])
    b.set_ylabel("core-hours (thousands)")
    b.set_ylim(0, 25)
    b.legend(frameon=False, loc="upper right")
    panel(b, "b")
    save(fig, "outcomes_cost")


def baselines():
    h = pd.read_csv(REV / "baseline_holdout.csv")
    p = pd.read_csv(REV / "baseline_prospective.csv")
    lo = pd.read_csv(REV / "leave_one_metal_out.csv")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(DOUBLE, 58 * MM), gridspec_kw={"wspace": 0.62, "width_ratios": [1.1, 0.9, 1.15]})
    names = ["global median", "open-shell flag", "metal median", "metal + geometry", "64 descriptors"]
    cols = [GRAY, GRAY, GRAY, "#9cc3f0", BLUE]
    a.bar(range(5), h.MAE_eV, color=cols, width=0.62)
    for k, v in enumerate(h.median_within_metal_spearman):
        if not np.isnan(v):
            a.text(k, h.MAE_eV[k] + 0.02, f"ρ = {v:.2f}", ha="center", fontsize=6.5)
    a.set_xticks(range(5), names, rotation=35, ha="right", fontsize=6.5)
    a.set_ylabel("MAE, QMOF hold-out set (eV)")
    a.set_ylim(0, 1.05)
    a.text(0.98, 0.99, "ρ: median Spearman\nwithin one metal", transform=a.transAxes, fontsize=6, ha="right", va="top", color=INK2)
    panel(a, "a")
    groups = ["open-shell 3d", "closed-shell Zn4O"]
    ests = [("model before DFT", BLUE, "model"), ("QMOF primary-metal median", GRAY, "metal median")]
    for k, (e, colr, lab) in enumerate(ests):
        v = [p[(p.group == g) & (p.estimate == e)].MAE_eV.iloc[0] for g in groups]
        b.bar(np.arange(2) + (k - 0.5) * 0.36, v, width=0.34, color=colr, label=lab)
    b.set_xticks(range(2), ["Fe, Co, Cu\n(n = 13)", chem("Zn4O") + "\n(n = 5)"])
    b.set_ylabel("MAE, 18 PBE labels (eV)")
    b.legend(frameon=False, loc="upper left")
    b.set_ylim(0, 1.4)
    panel(b, "b")
    x = np.arange(len(lo))
    c.bar(x - 0.18, lo.MAE_grouped_cv_eV, width=0.34, color=BLUE, label="metal in training")
    c.bar(x + 0.18, lo.MAE_left_out_eV, width=0.34, color=ORANGE, label="metal left out")
    c.set_xticks(x, lo.metal)
    c.set_ylabel("MAE, QMOF frameworks\nwith this metal (eV)")
    c.set_ylim(0, 1.0)
    c.legend(frameon=False, loc="upper left")
    panel(c, "c")
    save(fig, "baselines")


def uncertainty():
    b = pd.read_csv(REV / "uncertainty_bins.csv")
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
    fig, (a, c) = plt.subplots(1, 2, figsize=(DOUBLE, 64 * MM), gridspec_kw={"wspace": 0.55})
    a.plot(b.mean_sigma_eV, b.MAE_eV, "o-", color=BLUE, ms=4, label="mean absolute error")
    lim = [0, 0.9]
    a.plot(lim, lim, color=GRAY, lw=0.8, ls="--")
    a.set_xlabel("tree spread σ, mean of each tenth (eV)")
    a.set_ylabel("MAE in that tenth (eV)")
    a2 = a.twinx()
    a2.plot(b.mean_sigma_eV, 100 * b.frac_within_1_sigma, "s-", color=ORANGE, ms=3.5, lw=1)
    a2.set_ylabel("errors within 1σ (%)", color=ORANGE)
    a2.set_ylim(40, 100)
    a2.grid(False)
    a2.spines["right"].set_visible(True)
    a.set_title("QMOF, out of fold (n = 20,372)", loc="left")
    panel(a, "a")
    err = (lab.mu_prospective - lab.gap_dft).abs()
    for closed, colr, mk, name in ((False, ORANGE, "s", "Fe, Co, Cu"), (True, BLUE, "o", chem("Zn4O"))):
        m = lab.closed_shell == closed
        c.scatter(lab.sigma_prospective[m], err[m], s=22, color=colr, marker=mk, label=name, zorder=3)
    xs = np.array([0, 0.7])
    c.plot(xs, xs, color=GRAY, lw=0.8, ls="--")
    c.plot(xs, 2 * xs, color=GRAY, lw=0.8, ls=":")
    c.text(0.69, 0.66, "1σ", fontsize=6.5, color=INK2, ha="right", va="top")
    c.text(0.56, 1.19, "2σ", fontsize=6.5, color=INK2, ha="right")
    c.set_xlim(0, 0.7)
    c.set_ylim(0, 1.25)
    c.set_xlabel("tree spread σ before DFT (eV)")
    c.set_ylabel("absolute error of the model (eV)")
    c.set_title("18 prospective labels", loc="left")
    c.legend(frameon=False, loc="upper left")
    panel(c, "b")
    save(fig, "uncertainty")


def paired_xtb():
    lab = pd.read_csv(ROOT / "results/xtb_candidates/xtb_vs_dft_vs_surrogate.csv")
    fam = pd.read_csv(ROOT / "results/final/table_family_series.csv")
    lab = lab.set_index("name").loc[fam.name].reset_index()
    fig, (a, b) = plt.subplots(1, 2, figsize=(DOUBLE, 88 * MM), gridspec_kw={"wspace": 0.3, "width_ratios": [1.25, 1]})
    y = np.arange(len(lab))[::-1]
    em = (lab.mu_prospective - lab.gap_dft).abs()
    ex = (lab.chgnet - lab.gap_dft).abs()
    for k in range(len(lab)):
        if not np.isnan(ex[k]):
            a.plot([em[k], ex[k]], [y[k], y[k]], color="#c9c8c4", lw=1.2, zorder=1)
    a.scatter(em, y, s=24, color=GRAY, label="model before DFT", zorder=3)
    a.scatter(ex, y, s=24, color=BLUE, marker="D", label="GFN1-xTB, pre-relaxed geometry", zorder=3)
    a.set_yticks(y, [chem(f"{f}, {l}") for f, l in zip(fam.family, fam.linker)], fontsize=6.5)
    a.axhline(y[4] - 0.5, color=INK2, lw=0.6)
    a.set_xlabel("absolute error against the PBE label (eV)")
    a.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    a.grid(axis="y", visible=False)
    panel(a, "a")
    s = pd.read_csv(REV / "paired_model_xtb_labels.csv")
    s = s[s.cases == "all with this estimate"]
    order = ["model before DFT", "xTB, as-assembled geometry", "xTB, pre-relaxed geometry", "xTB, DFT geometry"]
    names = ["model", "xTB\nassembled", "xTB\npre-relaxed", "xTB\nDFT geom."]
    x = np.arange(4)
    for k, (g, colr, lbl) in enumerate((("closed-shell Zn4O", BLUE, chem("Zn4O") + " (n = 5)"), ("open-shell 3d", ORANGE, "Fe, Co, Cu (n = 12 or 13)"))):
        v = [s[(s.group == g) & (s.estimate == e)].MAE_eV.iloc[0] for e in order]
        b.bar(x + (k - 0.5) * 0.36, v, width=0.34, color=colr, label=lbl)
    b.set_xticks(x, names, fontsize=6.5)
    b.set_ylabel("MAE against the PBE labels (eV)")
    b.set_ylim(0, 1.05)
    b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1)
    panel(b, "b")
    save(fig, "paired_xtb")


def spin():
    s = pd.read_csv(REV / "spin_solutions_relative.csv")
    names = ["cds__Cu-N409__short-F4", "cds__Cu-N409__short-NH2", "cds__Cu-N409__long-F8", "cds__Cu-N409__short-Nring1",
             "cds__Co-N317__short-F4", "cds__Fe-N355__short-F4"]
    def state(r):
        if r.sum_abs_metal_moment < 0.1:
            return "non-magnetic", GRAY, "o"
        if abs(r.total_moment) < 0.1:
            return "antiferromagnetic", BLUE, "D"
        return "ferromagnetic", ORANGE, "s"
    fig, (a, b) = plt.subplots(1, 2, figsize=(DOUBLE, 64 * MM), gridspec_kw={"wspace": 0.3})
    seen = set()
    for k, n in enumerate(names):
        g = s[s.name == n].drop_duplicates(subset=["energy_minus_lowest_eV", "gap_eV"])
        for _, r in g.iterrows():
            lbl, colr, mk = state(r)
            kw = dict(label=lbl) if lbl not in seen else {}
            seen.add(lbl)
            for ax, val in ((a, r.energy_minus_lowest_eV), (b, r.gap_eV)):
                ax.scatter(k, val, s=46 if r.lowest else 26, color=colr, marker=mk, edgecolor=INK if r.lowest else "none", lw=0.9, zorder=3, **kw)
                kw = {}
    ticks = [fam_label(n) for n in names]
    for ax in (a, b):
        ax.set_xticks(range(len(names)), ticks, rotation=35, ha="right", fontsize=6.5)
    a.set_ylabel("energy above the lowest solution (eV per cell)")
    b.set_ylabel("PBE gap of the solution (eV)")
    a.legend(frameon=False, loc="upper left", title="converged state", title_fontsize=7)
    a.text(0.03, 0.60, "black edge: solution that\nprovided the label", transform=a.transAxes, fontsize=6, ha="left", va="top", color=INK2)
    panel(a, "a")
    panel(b, "b")
    save(fig, "spin")


def routing():
    r = pd.read_csv(REV / "routing_qmof.csv").set_index(["group", "estimate"])
    d = pd.read_csv(REV / "routing_qmof_per_structure.csv")
    M, X, RU = "model (out of fold)", "periodic GFN1-xTB", "chemistry rule: model if open-shell 3d, xTB otherwise"
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 60 * MM), gridspec_kw={"wspace": 0.5, "width_ratios": [1, 1, 1.2]})
    for ax, col, title, letter in ((axes[0], "ml", "model, out of fold", "a"), (axes[1], "xtb", "periodic GFN1-xTB", "b")):
        for grp, colr in (("closed-shell", BLUE), ("open-shell 3d", ORANGE)):
            g = d[d.group == grp]
            ax.scatter(g.gap_pbe, g[col], s=3, color=colr, alpha=0.35, lw=0, rasterized=True,
                       label=f"{grp} (n = {len(g):,})")
        ax.plot([0, 6], [0, 6], color=INK2, lw=0.7)
        ax.set_xlim(0, 6)
        ax.set_ylim(0, 6)
        ax.set_aspect("equal")
        ax.set_xlabel("QMOF PBE gap (eV)")
        ax.set_ylabel(f"{title} (eV)")
        panel(ax, letter)
    axes[0].legend(frameon=False, loc="upper left", markerscale=3, fontsize=6.5)
    ax = axes[2]
    groups = [("all", "all"), ("open-shell 3d", "open-shell\n3d"), ("closed-shell", "closed-\nshell")]
    for k, (e, colr, lbl) in enumerate(((M, GRAY, "model"), (X, AQUA, "GFN1-xTB"), (RU, INK, "chemistry rule"))):
        v = [r.loc[(g, e), "MAE_weighted_to_pool_eV"] for g, _ in groups]
        lo = [v[i] - r.loc[(g, e), "weighted_ci95_low"] for i, (g, _) in enumerate(groups)]
        hi = [r.loc[(g, e), "weighted_ci95_high"] - v[i] for i, (g, _) in enumerate(groups)]
        ax.bar(np.arange(3) + (k - 1) * 0.26, v, width=0.24, color=colr, label=lbl, yerr=[lo, hi],
               error_kw=dict(lw=0.8, capsize=1.5, ecolor=INK2))
    ax.set_xticks(range(3), [g for _, g in groups])
    ax.set_ylabel("MAE weighted to the QMOF\ngap distribution (eV)")
    ax.set_ylim(0, 1.2)
    ax.legend(frameon=False, loc="upper left")
    panel(ax, "c")
    save(fig, "routing")


def design_matrix():
    pas = pd.read_csv(ROOT / "data/catalogue/passed.csv")
    cat = pd.read_csv(ROOT / "data/catalogue/catalogue.csv")
    res = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    rows = [("M3(CO2)6", "pcu"), ("Zn4O(CO2)6", "pcu"), ("M2(CO2)4-paddlewheel", "cds"), ("M2(CO2)4-paddlewheel", "nbo"),
            ("M2(CO2)4-tetrahedral", "dia"), ("M4(CO2)8", "bcu")]
    metals = ["Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Mg"]
    fig, ax = plt.subplots(figsize=(ONEHALF, 70 * MM))
    for i, (fam, net) in enumerate(rows):
        for j, m in enumerate(metals):
            built = cat[(cat.node_family == fam) & (cat.topology == net) & (cat.metal == m)]
            ok = pas[(pas.node_family == fam) & (pas.topology == net) & (pas.metal == m)]
            if built.empty:
                continue
            r = res[(res.node_family == fam) & (res.topology == net) & (res.metal == m)]
            n_lab, n_try = int((r.label_ok == True).sum()), len(r)  # noqa: E712
            colr = "#dfe9f7" if n_try == 0 else ("#9cc3f0" if n_lab else "#f3b49b")
            ax.add_patch(FancyBboxPatch((j - 0.44, i - 0.4), 0.88, 0.8, boxstyle="round,pad=0,rounding_size=0.06", fc=colr, ec="none"))
            ax.text(j, i - 0.1, f"{len(ok)}/{len(built)}", ha="center", va="center", fontsize=7.5)
            if n_try:
                ax.text(j, i + 0.2, f"{n_lab} of {n_try}", ha="center", va="center", fontsize=6, color=INK2)
    ax.set_xlim(-0.6, len(metals) - 0.4)
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xticks(range(len(metals)), metals)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)), [chem(f.split("-")[0]) + (" paddlewheel" if "paddle" in f else " tetrahedral" if "tetra" in f else "") + f", {n}" for f, n in rows])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c) for c in ("#dfe9f7", "#9cc3f0", "#f3b49b")]
    ax.legend(handles, ["not computed with DFT", "computed, at least one label", "computed, no label"], frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=3)
    save(fig, "design_matrix")


def matched():
    d = pd.read_csv(REV / "matched_linker_series.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(DOUBLE, 64 * MM), gridspec_kw={"wspace": 0.3, "width_ratios": [1.25, 1]})
    fams = [("Zn4O pcu", BLUE, "o"), ("Cu2 cds", AQUA, "D"), ("Co4 bcu", ORANGE, "s"), ("Fe4 bcu", "#7a2a0b", "v"), ("Fe2 cds", "#b5532c", "^")]
    x0 = 0
    ticks, tl = [], []
    for fam, colr, mk in fams:
        g = d[d.family == fam].sort_values("gap_eV")
        xs = np.arange(len(g)) + x0
        a.plot(xs, g.gap_eV, color=colr, lw=1, marker=mk, ms=5, label=chem(fam))
        ticks += list(xs)
        tl += [chem(l) for l in g.linker]
        x0 += len(g) + 0.8
    a.set_xticks(ticks, tl, rotation=55, ha="right", fontsize=6.5)
    a.set_ylabel("PBE-D3(BJ) gap (eV)")
    a.legend(frameon=False, loc="upper right", ncol=2)
    panel(a, "a")
    r = pd.read_csv(REV / "family_gap_ranges.csv")
    w = d.groupby("family", sort=False).apply(lambda g: pd.Series({"organic": (g.VB_linker + g.VB_Ocarb).mean()}), include_groups=False)
    r = r.join(w, on="family")
    cmap = {"Zn4O pcu": BLUE, "Cu2 cds": AQUA, "Co4 bcu": ORANGE, "Fe4 bcu": "#7a2a0b", "Fe2 cds": "#b5532c"}
    for _, row in r.iterrows():
        if row.n < 2:
            continue
        b.scatter(row.organic, row.range_eV, s=40, color=cmap[row.family], zorder=3)
        b.annotate(f"{chem(row.family)} (n = {int(row.n)})", (row.organic, row.range_eV), xytext=(6, -10) if row.family == "Fe2 cds" else (5, 5), textcoords="offset points", fontsize=6.5)
    b.set_xlabel("mean weight of linker and carboxylate O\nat the valence band edge")
    b.set_ylabel("range of the gap across linkers (eV)")
    b.set_xlim(0, 1.15)
    b.set_ylim(-0.05, 1.15)
    panel(b, "b")
    save(fig, "matched_linkers")


def _box(ax, xy, w, h, text, fc="#eef3fb", ec=BLUE, fs=7):
    ax.add_patch(FancyBboxPatch((xy[0] - w / 2, xy[1] - h / 2), w, h, boxstyle="round,pad=0.01,rounding_size=0.025", fc=fc, ec=ec, lw=0.9))
    ax.text(xy[0], xy[1], text, ha="center", va="center", fontsize=fs)


def _arrow(ax, p, q, text=None, off=(0, 0)):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8, lw=0.9, color=INK2, shrinkA=0, shrinkB=0))
    if text:
        ax.text((p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1], text, fontsize=6.5, color=INK2, ha="center", va="center")


def decision():
    fig, ax = plt.subplots(figsize=(DOUBLE, 86 * MM))
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.07, 1)
    ax.axis("off")
    _box(ax, (0.5, 0.92), 0.46, 0.11, "Assembled framework that passed quality control\n(neutral M(II) dicarboxylate)", fc="#f4f3ef", ec=INK2)
    _box(ax, (0.5, 0.73), 0.40, 0.10, "Does the node contain an\nopen-shell 3d metal (Mn to Cu)?", fc="white", ec=INK2)
    _arrow(ax, (0.5, 0.865), (0.5, 0.782))
    _box(ax, (0.22, 0.52), 0.36, 0.14, "Rank with the QMOF-trained model\n(the metal sets the level of the gap;\nlinker effects are small)", fc="#fdeee7", ec=ORANGE)
    _box(ax, (0.78, 0.52), 0.36, 0.14, "Estimate with periodic GFN1-xTB on a\npre-relaxed geometry (frontier states are\norganic; the linker tunes the gap)", fc="#eef3fb", ec=BLUE)
    _arrow(ax, (0.36, 0.69), (0.24, 0.595), "yes", (-0.04, 0.01))
    _arrow(ax, (0.64, 0.69), (0.76, 0.595), "no", (0.04, 0.01))
    _box(ax, (0.5, 0.29), 0.62, 0.12, "DFT relaxation after machine-learned pre-relaxation; acceptance rules for\nconvergence, collapse and spin; more than one spin solution for M$_2$ units", fc="#f4f3ef", ec=INK2)
    _arrow(ax, (0.22, 0.448), (0.38, 0.352))
    _arrow(ax, (0.78, 0.448), (0.62, 0.352))
    _box(ax, (0.22, 0.08), 0.38, 0.11, "Low PBE gap with an open-shell metal:\nflag for a hybrid-functional check", fc="#fdeee7", ec=ORANGE)
    _box(ax, (0.78, 0.08), 0.38, 0.11, "Node family collapsed or sheared:\nexclude it from the next batch", fc="white", ec=INK2)
    _arrow(ax, (0.40, 0.228), (0.25, 0.138))
    _arrow(ax, (0.60, 0.228), (0.75, 0.138))
    ax.text(0.5, -0.065, "Proposed from 18 PBE-D3(BJ) labels and a test on QMOF; not validated beyond the families studied.",
            fontsize=6.5, color=INK2, ha="center", va="bottom")
    save(fig, "decision")


def hierarchy():
    fig, ax = plt.subplots(figsize=(DOUBLE, 78 * MM))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.17, 0.97, "Estimates of the PBE gap", fontsize=8, fontweight="bold", ha="center")
    ax.text(0.5, 0.97, "Geometry", fontsize=8, fontweight="bold", ha="center")
    ax.text(0.83, 0.97, "Evaluation sets (PBE reference)", fontsize=8, fontweight="bold", ha="center")
    _box(ax, (0.17, 0.80), 0.30, 0.14, "QMOF-trained ExtraTrees model\n64 composition and geometry\ndescriptors; no electronic structure", fc="#f4f3ef", ec=INK2)
    _box(ax, (0.17, 0.55), 0.30, 0.14, "Periodic GFN1-xTB\nspin-restricted, Γ point;\nno training data", fc="#eef3fb", ec=BLUE)
    _box(ax, (0.17, 0.30), 0.30, 0.14, "Finite-cluster GFN1-xTB\n(comparator, one protocol)", fc="white", ec=GRAY)
    _box(ax, (0.17, 0.08), 0.30, 0.10, "Reference: spin-polarized PBE-D3(BJ)", fc="#fdeee7", ec=ORANGE)
    for y, t in ((0.82, "as assembled\n(PORMAKE)"), (0.60, "pre-relaxed\n(machine-learned potential)"), (0.38, "DFT-relaxed\n(PBE-D3(BJ))"), (0.16, "QMOF structures\n(DFT-relaxed)")):
        _box(ax, (0.5, y), 0.26, 0.12, t, fc="white", ec=INK2, fs=6.8)
    _box(ax, (0.83, 0.78), 0.32, 0.17, "A  2,000 QMOF structures,\nstratified by PBE gap; QMOF geometry\n(periodic and cluster xTB;\nout-of-fold model predictions)", fc="white", ec=INK2, fs=6.8)
    _box(ax, (0.83, 0.50), 0.32, 0.17, "B  18 new PBE-D3(BJ) labels of\nassembled frameworks\n(model predictions made before DFT;\nxTB at three geometries)", fc="white", ec=INK2, fs=6.8)
    _box(ax, (0.83, 0.22), 0.32, 0.17, "C  56 catalogue frameworks,\npre-relaxed geometry\n(model against xTB, no reference)", fc="white", ec=INK2, fs=6.8)
    save(fig, "hierarchy")


FIGS = dict(retro=retro, outcomes=outcomes, baselines=baselines, uncertainty=uncertainty, paired_xtb=paired_xtb, spin=spin,
            routing=routing, design_matrix=design_matrix, matched=matched, decision=decision, hierarchy=hierarchy)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=",".join(FIGS))
    args = ap.parse_args()
    for name in args.only.split(","):
        FIGS[name]()


if __name__ == "__main__":
    main()
