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
BUDGET = 12_000  # core-hours, docs/POOL_COMPLETION_PLAN.md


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


def budget_cap(pool):
    """Moment at which the completion used BUDGET core-hours, and the frameworks whose last job
    ended after it ("not finished within the budget" in the plan). Job end = start + wall time."""
    f = ROOT / "data/dft/pool_completion_compute_log.csv"
    if not f.exists():
        return None, []
    log = pd.read_csv(f).dropna(subset=["start"])
    log["t0"] = pd.to_datetime(log.start)
    log["t1"] = log.t0 + pd.to_timedelta(log.wall_h, unit="h")
    events = np.sort(np.unique(np.concatenate([log.t0.values, log.t1.values])))
    used = np.array([float((log.cores * ((np.minimum(log.t1.values, t) - log.t0.values)
                                         .astype("timedelta64[s]").astype(float).clip(min=0) / 3600)).sum())
                     for t in events])
    if used[-1] < BUDGET:
        return None, []
    i = int(np.argmax(used >= BUDGET))  # cap reached between events i-1 and i
    t_lo, t_hi, u_lo = events[i - 1], events[i], used[i - 1]
    running = log[(log.t0 <= t_lo) & (log.t1 >= t_hi)]
    rate = float(running.cores.sum())
    cap = t_lo + np.timedelta64(int(3600 * (BUDGET - u_lo) / rate), "s") if rate else t_hi
    last_end = log.groupby("structure").t1.max()
    late = sorted(last_end[last_end > cap].index)
    return pd.Timestamp(cap), late


def counts(pool, hit_cols):
    out = {}
    for key, hit in hit_cols.items():
        K, k = int(hit.sum()), int(hit[pool.selected].sum())
        out[key] = dict(hits_in_pool=K, hits_in_selected_batch=k, expected_random_batch=N_BATCH * K / len(pool),
                        prob_random_batch_at_least_as_good=tail(k, K, len(pool)),
                        ratio_to_expectation=(k / (N_BATCH * K / len(pool))) if K else None)
    return out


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
    # Primary result of the plan: frameworks not finished within the budget count as without a label.
    cap, late = budget_cap(pool)
    within = ~pool.name.isin(late)
    pool["finished_within_budget"] = within
    pool[cols + ["finished_within_budget"]].to_csv(OUT / "pool_outcomes.csv", index=False)
    summary["budget"] = dict(core_h_budget=BUDGET, core_h_completion=float(pool.core_h[~pool.selected].sum()),
                             budget_reached_at=str(cap) if cap is not None else None,
                             not_finished_within_budget=late)
    summary["with_budget_cap"] = counts(pool, {"gap_lt_0p5": (pool.gap_eV < 0.5) & within,
                                               "gap_lt_1": (pool.gap_eV < 1.0) & within,
                                               "accepted_label": pool.label & within})
    # Every framework finished; reported as a stated deviation from the budget of the plan.
    summary["complete_pool"] = counts(pool, outcomes)
    # strategies evaluated on the completed pool, with the predictions made before iteration 2
    def top(col, asc=True):
        return set(pool.sort_values(col, ascending=asc).name.iloc[:N_BATCH])
    pool["lcb"] = pool.mu - pool.sigma_tree
    strat = {"selected batch (rule with caps)": set(pool.name[pool.selected]), "greedy (lowest mu)": top("mu"),
             "LCB (mu - sigma)": top("lcb"), "acquisition score without caps": top("acquisition_score")}
    summary["strategies"] = {name: {key: int(hit[pool.name.isin(names)].sum()) for key, hit in outcomes.items()}
                             for name, names in strat.items()}
    # Which cap kept the Fe and Co frameworks out: the same score with each cap lifted in turn.
    sys.path.insert(0, str(ROOT / "src"))
    from mofal.acquisition import select_batch
    rules = json.loads((ROOT / "data/al/iter2/selection_rules.json").read_text(encoding="utf-8"))
    caps = dict(max_per_topology=rules["max_per_topology"], max_per_metal=rules["max_per_metal"],
                max_per_substituent=rules["max_per_substituent"])
    summary["cap_sensitivity"] = {}
    for name, lift in (("caps of iteration 2", ()), ("no cap per metal", ("max_per_metal",)),
                       ("no cap per net", ("max_per_topology",)), ("no cap per metal or net", ("max_per_metal", "max_per_topology"))):
        kw = {k: (99 if k in lift else v) for k, v in caps.items()}
        names = set(select_batch(pool, N_BATCH, **kw).name)
        m = pool.name.isin(names)
        summary["cap_sensitivity"][name] = dict(caps=kw, metals=pool.metal[m].value_counts().to_dict(),
                                                **{key: int(hit[m].sum()) for key, hit in outcomes.items()})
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
    (OUT / "pool_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")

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
    write_si_tables(pool, summary)
    print(json.dumps(summary, indent=1))


LINKER = {("short", "H"): "BDC", ("short", "NH2"): "NH2-BDC", ("short", "Nring1"): "N-ring-BDC", ("short", "F4"): "F4-BDC",
          ("long", "H"): "BPDC", ("long", "F8"): "F8-BPDC", ("long", "Nring1"): "N-ring-BPDC", ("long", "Nring2"): "N2-ring-BPDC"}
NODE = {"M4(CO2)8": "{m}4 bcu", "M2(CO2)4-paddlewheel": "{m}2 cds", "Zn4O(CO2)6": "Zn4O pcu"}


def write_si_tables(pool, summary):
    """Tables S22 to S25 of the Supporting Information, as CSV files in results/tables/."""
    tab = ROOT / "results/tables"
    p = pool.sort_values("acquisition_score")
    rows = []
    for _, r in p.iterrows():
        length = r["name"].split("__")[-1].split("-")[0]
        gap = f"{r.gap_eV:.2f}" if r.label else ("no label (relaxation not converged)" if "relaxation" in str(r.reason)
                                                 else "no label (static SCF not converged)")
        rows.append({"Framework": NODE[r.node_family].format(m=r.metal), "Linker": LINKER[(length, r.substituent)],
                     "Selected": "yes" if r.selected else "no", "mu (eV)": f"{r.mu:.2f}", "Score": f"{r.acquisition_score:.2f}",
                     "PBE-D3(BJ) gap (eV)": gap, "Core-hours": f"{r.core_h:,.0f}",
                     "Within budget": "yes" if r.finished_within_budget else "no"})
    pd.DataFrame(rows).to_csv(tab / "table_S22_pool.csv", index=False)
    rows = []
    for key, lab in (("gap_lt_0p5", "gap < 0.5 eV"), ("gap_lt_1", "gap < 1 eV"), ("accepted_label", "accepted label")):
        for part, name in (("with_budget_cap", "budget fixed beforehand"), ("complete_pool", "complete pool")):
            d = summary[part][key]
            rows.append({"Outcome": lab, "Pool": name, "Hits in pool": d["hits_in_pool"],
                         "Expected in a random batch of 8": f"{d['expected_random_batch']:.2f}",
                         "Hits in selected batch": d["hits_in_selected_batch"],
                         "P(random >= selected)": f"{d['prob_random_batch_at_least_as_good']:.2f}"})
    pd.DataFrame(rows).to_csv(tab / "table_S23_pool_vs_random.csv", index=False)
    shown = {"greedy (lowest mu)": "Lowest μ", "LCB (mu - sigma)": "Lowest μ − σ"}      # names of the Supporting Information
    pd.DataFrame([{"Selection of 8 from the pool": shown.get(k, k[0].upper() + k[1:]), "gap < 0.5 eV": v["gap_lt_0p5"], "gap < 1 eV": v["gap_lt_1"],
                   "Accepted label": v["accepted_label"]} for k, v in summary["strategies"].items()]
                 ).to_csv(tab / "table_S24_pool_strategies.csv", index=False)
    f = OUT / "pool_predictions.csv"
    if f.exists():
        q = pd.read_csv(f).pivot_table(index=["group", "n"], columns="estimate", values="MAE_eV", sort=False).reset_index()
        q = q.rename(columns={"mu_iter2": "Model of iteration 2", "mu_iter3": "Final model", "qmof_metal_median": "QMOF median of the metal",
                              "xtb_prerelaxed": "GFN1-xTB", "chemistry_rule": "Model for Fe, Co, Cu; GFN1-xTB for Zn4O"})
        q = q.rename(columns={"group": "Group"})
        q["Group"] = q.Group.replace("all", "All")
        for c in q.columns[2:]:
            q[c] = q[c].map("{:.2f}".format)        # two decimals in every cell (0.30, not 0.3)
        q.to_csv(tab / "table_S25_pool_predictions.csv", index=False)


if __name__ == "__main__":
    sys.exit(main())
