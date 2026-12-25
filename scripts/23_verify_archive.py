#!/usr/bin/env python3
"""Check that the archived results follow from the archived inputs.

Three checks, each independent of the others:

1. Batches. For every iteration the ranking in data/al/iter<k>/acquisition_ranking.csv is
   computed again from predictions.csv and the settings recorded in selection_rules.json, and
   the batch in selected_batch.csv is selected again from that ranking and compared name by
   name, in order.
2. Labels (needs the raw VASP outputs of the data archive, see the README). Every run is
   parsed again with scripts/08_parse_dft.py and the result is compared, column by column,
   with data/dft/dft_results.csv and data/dft/spin_solutions.csv (rows matched by name, and by
   name and initial moments). If raw/pool_completion is there, the 18 frameworks of the
   completed pool are compared in the same way with data/dft/pool_completion_results.csv and
   data/dft/pool_completion_spin_solutions.csv.
3. Relaxation inputs. The INCAR of every relaxation in runs/ is read and the values of the
   parameters reported in the paper are counted, so that the table of VASP settings can be
   compared with the files that were run.

Usage
-----
    python scripts/23_verify_archive.py                    # checks 1 and 3
    python scripts/23_verify_archive.py --raw /path/raw    # also check 2; raw/iter0, raw/iter1, raw/iter2
                                                           # and, if present, raw/pool_completion

Exit code 0 when every check that ran passed.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.acquisition import acquisition_score, select_batch  # noqa: E402

TOL = 1e-6
INCAR_KEYS = ("IBRION", "ISIF", "NSW", "EDIFF", "EDIFFG", "NELM", "ALGO", "ISMEAR", "SIGMA", "ENCUT", "IVDW")


def check_ranking(d: Path, rules: dict, ranking: pd.DataFrame) -> bool:
    """The archived ranking follows from the predictions, the eligibility rules and the labels
    that existed when the batch was selected (their number per net is in the rules)."""
    pred = pd.read_csv(d / "predictions.csv")
    k = rules["iteration"]
    earlier = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    computed = set(earlier[earlier.iteration < k].name)
    pool = pred[~pred.name.isin(computed)]
    not_yet = len(pool)
    if rules["exclude_family"]:
        pool = pool[~pool.node_family.isin(rules["exclude_family"])]
    for combo in rules["exclude_combo"]:
        family, net, metal = combo.split(":")
        pool = pool[~((pool.node_family == family) & (pool.topology == net) & (pool.metal == metal))]
    if rules["max_atoms"]:
        pool = pool[pool.n_atoms <= rules["max_atoms"]]
    problems = []
    if not_yet != rules["n_not_yet_computed"]:
        problems.append(f"{not_yet} frameworks not yet computed, the rules say {rules['n_not_yet_computed']}")
    if set(pool.name) != set(ranking.name):
        problems.append(f"the eligible pool differs from the ranking by {len(set(pool.name) ^ set(ranking.name))} frameworks")
    else:
        score = acquisition_score(pool.set_index("name"), rules["n_topo_labels"], sigma_col=f"sigma_{rules['sigma']}",
                                  kappa=rules["kappa"], alpha=rules["alpha"], beta=rules["beta"])
        worst = float((score - ranking.set_index("name").acquisition_score).abs().max())
        if worst > 1e-9:
            problems.append(f"acquisition scores differ by up to {worst:.2e}")
    print(f"[rank]  {d.name}: {len(pred)} predictions, {not_yet} not yet computed, {len(pool)} eligible: "
          + ("ranking reproduced" if not problems else "; ".join(problems)))
    return not problems


def check_batches() -> bool:
    ok = True
    for d in sorted((ROOT / "data/al").glob("iter*")):
        if not (d / "selected_batch.csv").exists():
            continue  # the final model (no batch was selected with it)
        rules_file = d / "selection_rules.json"
        if not rules_file.exists():
            print(f"[batch] {d.name}: FAILED, no selection_rules.json")
            ok = False
            continue
        rules = json.loads(rules_file.read_text(encoding="utf-8"))
        ranking = pd.read_csv(d / "acquisition_ranking.csv")
        ok &= check_ranking(d, rules, ranking)
        archived = list(pd.read_csv(d / "selected_batch.csv")["name"])
        again = list(select_batch(ranking, rules["n"], rules["max_per_topology"], rules["max_per_metal"],
                                  forced=rules["forced"], max_per_substituent=rules["max_per_substituent"])["name"])
        same = again == archived
        ok &= same
        for cap in rules.get("max_per_topology_reproducing", []):      # iteration 0: the cap per net was not recorded
            other = list(select_batch(ranking, rules["n"], 10 ** 6 if cap == "no cap" else cap, rules["max_per_metal"],
                                      forced=rules["forced"], max_per_substituent=rules["max_per_substituent"])["name"])
            if other != archived:
                same = ok = False
                print(f"        a cap of {cap} per net does NOT reproduce the batch")
        caps = f"{rules['max_per_topology']} per net, {rules['max_per_metal']} per metal, " \
               f"{rules['max_per_substituent']} per substituent"
        print(f"[batch] {d.name}: {len(ranking)} eligible, batch of {rules['n']}, caps {caps}, "
              f"forced {len(rules['forced'])}: {'reproduced' if same else 'NOT reproduced'}")
        if not same:
            print("        archived only:", sorted(set(archived) - set(again)))
            print("        selected now only:", sorted(set(again) - set(archived)))
    return ok


def _compare(archived: Path, again: Path, keys: list[str]) -> list[str]:
    """Differences between two tables, as text lines; empty when they agree."""
    a = pd.read_csv(archived).set_index(keys).sort_index()
    b = pd.read_csv(again).set_index(keys).sort_index()
    problems = []
    if "label_reasons" in a.columns and "label_reasons" in b.columns and list(a.index) == list(b.index):
        # Rejected frameworks carry a note written by hand ("excluded: ...") in front of the
        # reasons the parser gives. The note is kept in the archive and is not compared.
        noted = a.label_reasons.astype(str).str.startswith("excluded:")
        for key in a.index[noted]:
            if str(a.at[key, "label_reasons"]).endswith(str(b.at[key, "label_reasons"])):
                a.at[key, "label_reasons"] = b.at[key, "label_reasons"]
        if noted.any():
            print(f"        ({int(noted.sum())} rejected frameworks carry a note written by hand in "
                  "label_reasons; the notes are not compared)")
    if list(a.index) != list(b.index):
        problems.append(f"rows differ: {sorted(set(a.index) ^ set(b.index))[:5]}")
        return problems
    for column in a.columns:
        if column not in b.columns:
            problems.append(f"column {column} is missing")
            continue
        for key, x, y in zip(a.index, a[column], b[column]):
            if (pd.isna(x) or x == "") and (pd.isna(y) or y == ""):
                continue
            try:
                same = abs(float(x) - float(y)) <= TOL
            except (TypeError, ValueError):
                same = str(x) == str(y)
            if not same:
                problems.append(f"{column} of {key}: archived {x!r}, parsed again {y!r}")
    return problems


def check_labels(raw: Path) -> bool:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "dft_results.csv"
        for k in (0, 1, 2):
            folder = raw / f"iter{k}"
            if not folder.is_dir():
                print(f"[labels] FAILED, {folder} not found")
                return False
            run = subprocess.run([sys.executable, str(ROOT / "scripts/08_parse_dft.py"), "--runs", str(folder),
                                  "--iteration", str(k), "--out", str(out)], capture_output=True, text=True)
            if run.returncode != 0:
                print(f"[labels] FAILED, the parser stopped on {folder}:\n{run.stderr[-800:]}")
                return False
        ok = True
        for name, keys in (("dft_results.csv", ["name"]), ("spin_solutions.csv", ["name", "start"])):
            problems = _compare(ROOT / "data/dft" / name, Path(tmp) / name, keys)
            n = len(pd.read_csv(ROOT / "data/dft" / name))
            print(f"[labels] {name}: {n} rows, " + ("identical to the raw outputs parsed again"
                                                    if not problems else f"{len(problems)} difference(s)"))
            for line in problems[:20]:
                print("        " + line)
            ok &= not problems
        accepted = pd.read_csv(out)
        accepted = accepted[accepted.label_ok.astype(bool)]
        print(f"[labels] {len(accepted)} accepted labels, gaps {accepted.gap_eV.min():.3f} to "
              f"{accepted.gap_eV.max():.3f} eV")
    return ok & check_pool_labels(raw)


def check_pool_labels(raw: Path) -> bool:
    """The 18 frameworks of the completed pool of iteration 2, parsed again in a folder of their own."""
    folder = raw / "pool_completion"
    if not folder.is_dir():
        print(f"[labels] completed pool NOT CHECKED ({folder} not found)")
        return True
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "pool_completion_results.csv"
        run = subprocess.run([sys.executable, str(ROOT / "scripts/08_parse_dft.py"), "--runs", str(folder),
                              "--iteration", "3", "--out", str(out)], capture_output=True, text=True)
        if run.returncode != 0:
            print(f"[labels] FAILED, the parser stopped on {folder}:\n{run.stderr[-800:]}")
            return False
        ok = True
        for name, again, keys in (("pool_completion_results.csv", out, ["name"]),
                                  ("pool_completion_spin_solutions.csv", Path(tmp) / "spin_solutions.csv", ["name", "start"])):
            problems = _compare(ROOT / "data/dft" / name, again, keys)
            n = len(pd.read_csv(ROOT / "data/dft" / name))
            print(f"[labels] {name}: {n} rows, " + ("identical to the raw outputs parsed again"
                                                    if not problems else f"{len(problems)} difference(s)"))
            for line in problems[:20]:
                print("        " + line)
            ok &= not problems
        accepted = pd.read_csv(out)
        accepted = accepted[accepted.label_ok.astype(bool)]
        print(f"[labels] completed pool: {len(accepted)} accepted labels, gaps {accepted.gap_eV.min():.3f} to "
              f"{accepted.gap_eV.max():.3f} eV")
    return ok


def read_incar(path: Path) -> dict[str, str]:
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#")[0].split("!")[0]
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip().upper()] = value.strip()
    return values


def check_relax_inputs() -> bool:
    files = sorted((ROOT / "runs").glob("iter*/*/relax/INCAR")) + sorted((ROOT / "runs").glob("iter*/*/attempt*/relax/INCAR")) \
        + sorted((ROOT / "runs").glob("pool_completion/*/relax/INCAR"))
    counts: dict[str, Counter] = {key: Counter() for key in INCAR_KEYS}
    for path in files:
        incar = read_incar(path)
        for key in INCAR_KEYS:
            counts[key][incar.get(key, "(not set)")] += 1
    print(f"[inputs] {len(files)} relaxation INCAR files in runs/")
    for key in INCAR_KEYS:
        print(f"        {key:7s} " + ", ".join(f"{value} ({n})" for value, n in counts[key].most_common()))
    return bool(files)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--raw", default=None, help="folder with iter0, iter1, iter2 and pool_completion of the raw VASP outputs")
    args = ap.parse_args()
    ok = check_batches()
    ok &= check_relax_inputs()
    if args.raw:
        ok &= check_labels(Path(args.raw))
    else:
        print("[labels] not checked (give --raw with the raw VASP outputs of the data archive)")
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
