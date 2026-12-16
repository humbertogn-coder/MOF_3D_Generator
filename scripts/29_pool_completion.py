#!/usr/bin/env python3
"""Evaluate the selected batch of iteration 2 against its completed pool.

The analysis is fixed in docs/POOL_COMPLETION_PLAN.md, written before the 18 remaining frameworks of
the pool were computed. With all 26 eligible frameworks of iteration 2 computed, the expectation of
random selection of 8 is exact and the place of the selected batch among all batches is known.

Usage:  python scripts/29_pool_completion.py            (after the results are parsed, see runs/pool_completion/README.txt)
Output: results/pool_completion/pool_outcomes.csv, pool_summary.json, pool_predictions.csv
Before the results exist the script prints what is still missing and writes the pool table only.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pool_completion"
N_BATCH = 8


def load():
    pool = pd.read_csv(ROOT / "data/al/iter2/acquisition_ranking.csv")
    sel = set(pd.read_csv(ROOT / "data/al/iter2/selected_batch.csv").name)
    pool["selected"] = pool.name.isin(sel)
    # The 37 rows of the three iterations stay in dft_results.csv, which the tables of the paper are
    # built from; the completion of the pool is parsed into its own file with the same script.
    new = ROOT / "data/dft/pool_completion_results.csv"
    dft = pd.concat([pd.read_csv(f) for f in (ROOT / "data/dft/dft_results.csv", new) if f.exists()])
    dft = dft[dft.name.isin(pool.name)]
    # one row per framework: the accepted one if any, otherwise the last attempt
    dft = dft.sort_values(["name", "label_ok"]).drop_duplicates("name", keep="last").set_index("name")
    pool["computed"] = pool.name.isin(dft.index)
    pool["label"] = pool.name.map(dft.label_ok).fillna(False).astype(bool)
    pool["gap_eV"] = pool.name.map(dft.gap_eV).where(pool.label)
    pool["reason"] = pool.name.map(dft.label_reasons)
    logs = (ROOT / "data/dft/compute_log.csv", ROOT / "data/dft/pool_completion_compute_log.csv")
    log = pd.concat([pd.read_csv(f) for f in logs if f.exists()])
    log["base"] = log.structure.str.replace(r"__afm\d*$", "", regex=True)
    pool["core_h"] = pool.name.map(log.groupby("base").core_h.sum())
    return pool


def tail(k, K, N=26, n=N_BATCH):
    """P(a random batch of n has at least k hits) when the pool of N has K hits."""
    return float(hypergeom.sf(k - 1, N, K, n))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pool = load()
    cols = ["name", "metal", "node_family", "topology", "substituent", "n_atoms", "selected", "mu", "sigma_tree",
            "acquisition_score", "computed", "label", "gap_eV", "core_h", "reason"]
    pool[cols].to_csv(OUT / "pool_outcomes.csv", index=False)
    missing = pool[~pool.computed]
    if len(missing):
        print(f"{len(missing)} of {len(pool)} frameworks of the pool have no DFT result yet:")
        print("  " + ", ".join(missing.name))
        print("Run the batch of runs/pool_completion, then\n  python scripts/08_parse_dft.py --runs <results> "
              "--iteration 3 --out data/dft/pool_completion_results.csv\nwrite the SLURM accounting to "
              "data/dft/pool_completion_compute_log.csv (columns of compute_log.csv) and run this script again.")
        return

    summary = {"pool": len(pool), "batch": N_BATCH}
    outcomes = {"gap_lt_0p5": pool.gap_eV < 0.5, "gap_lt_1": pool.gap_eV < 1.0, "accepted_label": pool.label}
    for key, hit in outcomes.items():
        K, k = int(hit.sum()), int(hit[pool.selected].sum())
        summary[key] = dict(hits_in_pool=K, hits_in_selected_batch=k, expected_random_batch=N_BATCH * K / len(pool),
                            prob_random_batch_at_least_as_good=tail(k, K, len(pool)),
                            ratio_to_expectation=(k / (N_BATCH * K / len(pool))) if K else None)
    # strategies evaluated on the completed pool, with the predictions made before iteration 2
    def top(col, asc=True):
        return set(pool.sort_values(col, ascending=asc).name.iloc[:N_BATCH])
    pool["lcb"] = pool.mu - pool.sigma_tree
    strat = {"selected batch (rule with caps)": set(pool.name[pool.selected]), "greedy (lowest mu)": top("mu"),
             "LCB (mu - sigma)": top("lcb"), "acquisition score without caps": top("acquisition_score")}
    summary["strategies"] = {name: {key: int(hit[pool.name.isin(names)].sum()) for key, hit in outcomes.items()}
                             for name, names in strat.items()}
    lab = pool[pool.label]
    summary["spearman_score_vs_gap_labelled"] = float(spearmanr(lab.acquisition_score, lab.gap_eV)[0])
    summary["spearman_mu_vs_gap_labelled"] = float(spearmanr(lab.mu, lab.gap_eV)[0])

    # cost: selected batch against the mean over random batches (10^6 batches, fixed seed)
    cost = pool.core_h.fillna(0).to_numpy()
    hit05 = outcomes["gap_lt_0p5"].to_numpy()
    rng = np.random.default_rng(42)
    idx = np.argsort(rng.random((1_000_000, len(pool))), axis=1)[:, :N_BATCH]
    c, h = cost[idx].sum(axis=1), hit05[idx].sum(axis=1)
    s = pool.selected.to_numpy()
    summary["cost"] = dict(core_h_selected_batch=float(cost[s].sum()), core_h_rest=float(cost[~s].sum()),
                           core_h_random_batch_mean=float(c.mean()),
                           hits_per_1000_core_h_selected=float(1000 * hit05[s].sum() / cost[s].sum()),
                           hits_per_1000_core_h_random_mean=float(np.mean(1000 * h / c)),
                           prob_random_batch_more_hits_per_core_h=float(np.mean(h / c > hit05[s].sum() / cost[s].sum())),
                           note="iteration 2 ran on FASTER (64 cores per node), the completion on Grace (48 cores per node)")
    (OUT / "pool_summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    # predictions recorded before the calculations, on the new labels
    f = ROOT / "data/al/pool_completion/predictions_before_dft.csv"
    if f.exists():
        p = pd.read_csv(f).merge(pool[["name", "label", "gap_eV"]], on="name")
        p = p[p.label]
        rows = []
        for grp, g in (("Fe, Co, Cu", p[p.metal != "Zn"]), ("Zn4O", p[p.metal == "Zn"]), ("all", p)):
            for col in ("mu_iter2", "mu_iter3", "qmof_metal_median", "xtb_prerelaxed", "chemistry_rule"):
                e = (g[col] - g.gap_eV).dropna()
                if len(e):
                    rows.append(dict(group=grp, estimate=col, n=len(e), MAE_eV=e.abs().mean(), bias_eV=e.mean(),
                                     max_abs_err_eV=e.abs().max()))
        pd.DataFrame(rows).round(3).to_csv(OUT / "pool_predictions.csv", index=False)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
