#!/usr/bin/env python3
"""Retrospective benchmark, run again with the selected structures recorded.

scripts/15_retrospective_al.py stores the metrics of each repeat but not which structures each
strategy selected. This script repeats the same benchmark (same functions, seeds, pools and
schedule, imported from script 15) and also writes the identity, metal, topology and PBE gap of
every selected structure, so that the diversity of the selections can be measured. It then checks
that the number of hits of every repeat, strategy and batch equals the archived
results/retro_al/retro_al_runs.csv.

No DFT. About 40 minutes on two cores.

Usage:  python scripts/26_retro_selections.py --qmof data/external/qmof.csv
Output: results/revision/retro_selected.csv, results/revision/retro_rerun_check.txt
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.features import featurize_qmof  # noqa: E402

OUT = ROOT / "results/revision"


def load_benchmark():
    spec = importlib.util.spec_from_file_location("retro", ROOT / "scripts/15_retrospective_al.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_repeat(b, rep: int, train: pd.DataFrame, cand: pd.DataFrame) -> pd.DataFrame:
    """The loop of script 15, keeping the selected structures."""
    seed = 1000 + rep
    pool = cand.sample(b.POOL_SIZE, random_state=seed)
    m0 = b.fit(train, None, seed)
    pred0 = pd.concat([pool[["topology", "metal", "name"]], m0.predict(pool)], axis=1)
    rows = []
    for strategy in b.STRATEGIES:
        rng = np.random.default_rng(seed)
        pred, labelled = pred0, []
        for it, n in enumerate(b.SCHEDULE):
            batch = b.choose(strategy, pred, labelled, n, rng)
            for rank, idx in enumerate(batch, 1):
                rows.append(dict(repeat=rep, strategy=strategy, iteration=it, rank_in_batch=rank,
                                 qmof_id=pool.at[idx, "name"], metal=pool.at[idx, "metal"],
                                 topology=pool.at[idx, "topology"], gap_PBE=pool.at[idx, "gap_PBE"],
                                 mu=pred.at[idx, "mu"], sigma_tree=pred.at[idx, "sigma_tree"]))
            labelled += batch
            if strategy in b.RETRAIN and it < len(b.SCHEDULE) - 1:
                model = b.fit(train, pool.loc[labelled], seed)
                pred = pd.concat([pool[["topology", "metal", "name"]], model.predict(pool)], axis=1)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qmof", default=str(ROOT / "data/external/qmof.csv"))
    ap.add_argument("--repeats", type=int, default=20)
    args = ap.parse_args()
    b = load_benchmark()
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "retro_selected.csv"
    done = set(pd.read_csv(out).repeat) if out.exists() else set()
    train, cand = b.split_qmof(featurize_qmof(pd.read_csv(args.qmof, low_memory=False)))
    print(f"training set {len(train)}, candidate structures {len(cand)}", flush=True)
    for rep in range(args.repeats):
        if rep in done:
            continue
        df = run_repeat(b, rep, train, cand)
        df.to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"repeat {rep} done", flush=True)

    sel = pd.read_csv(out)
    arch = pd.read_csv(ROOT / "results/retro_al/retro_al_runs.csv").dropna(subset=["n_after"])
    sel["hit"] = sel.gap_PBE < 0.5
    cum = (sel.groupby(["repeat", "strategy", "iteration"]).hit.sum()
              .groupby(level=[0, 1]).cumsum().rename("hits_rerun").reset_index())
    m = arch.merge(cum, on=["repeat", "strategy", "iteration"], how="left")
    same = int((m.hits_lt_0p5 == m.hits_rerun).sum())
    lines = [f"rows compared: {len(m)}", f"identical cumulative hits (PBE gap < 0.5 eV): {same}",
             f"different: {len(m) - same}"]
    if len(m) - same:
        d = m[m.hits_lt_0p5 != m.hits_rerun]
        lines.append(d.groupby("strategy").size().to_string())
    (OUT / "retro_rerun_check.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
