"""The archive is consistent with itself: batches, tables and the map of results."""
import importlib.util
import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mofal.labels import chem  # noqa: E402


def _script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_batches_and_rankings_follow_from_the_archived_rules():
    verify = _script("23_verify_archive")
    assert verify.check_batches()
    assert verify.check_relax_inputs()


def test_iteration_0_used_three_per_net():
    rules = json.loads((ROOT / "data/al/iter0/selection_rules.json").read_text(encoding="utf-8"))
    assert (rules["max_per_topology"], rules["max_per_metal"], rules["max_per_substituent"]) == (3, 2, 3)
    batch = pd.read_csv(ROOT / "data/al/iter0/selected_batch.csv")
    assert len(batch) == 11 and batch.topology.value_counts().max() == 3
    table = pd.read_csv(ROOT / "results/tables/table_S09_acquisition.csv")
    assert table["Diversity caps"].iloc[0] == "3 or more per net, 2 per metal, 3 per substituent"
    # the cap per net was not recorded: every listed value gives the archived batch, 2 does not
    from mofal.acquisition import select_batch
    ranking = pd.read_csv(ROOT / "data/al/iter0/acquisition_ranking.csv")
    pick = lambda cap: set(select_batch(ranking, 11, cap, 2, forced=rules["forced"], max_per_substituent=3)["name"])
    assert rules["max_per_topology_reproducing"] == [3, 4, 5, "no cap"]
    assert all(pick(cap) == set(batch.name) for cap in (3, 4, 5, 10 ** 6))
    assert pick(2) != set(batch.name)


def test_every_relaxation_input_has_the_nsw_of_the_table():
    values = set()
    for path in (ROOT / "runs").glob("iter*/*/relax/INCAR"):
        values.add(re.search(r"^\s*NSW\s*=\s*(\d+)", path.read_text(encoding="utf-8"), re.M).group(1))
    assert values == {"300"}
    table = pd.read_csv(ROOT / "results/tables/table_S10_vasp.csv").set_index("Parameter")
    assert table.loc["IBRION / ISIF / NSW", "Relaxation"].startswith("2 / 3 / 300 per round")


def test_the_map_names_files_that_exist():
    text = (ROOT / "docs/RESULTS_MAP.md").read_text(encoding="utf-8")
    paths = set(re.findall(r"`((?:results|data|scripts|src|hpc)/[^`*<> ]+)", text))
    paths |= {f"results/tables/{name}" for name in re.findall(r"`((?:table_\w+|dft_settings_per_label|numbers_in_text)\.(?:csv|json))`", text)}
    paths |= {f"results/figures/{name}" for name in re.findall(r"`((?:fig_\w+|graphical_abstract)\.pdf)`", text)}
    assert len(paths) > 80
    missing = sorted(p for p in paths if not (ROOT / p).exists())
    assert not missing, missing
    tables = {p.name for p in (ROOT / "results/tables").glob("table_*.csv")}
    assert tables == set(re.findall(r"`(table_\w+\.csv)`", text))


def test_chemical_labels_get_subscripts():
    assert chem("Fe4 bcu") == "Fe$_{4}$ bcu" and chem("F4-BDC") == "F$_{4}$-BDC"
    assert chem("Fe4 bcu, F4-BDC") == "Fe$_{4}$ bcu, F$_{4}$-BDC"
    assert chem("Zn4O pcu") == "Zn$_{4}$O pcu" and chem("N2-ring-BPDC") == "N$_{2}$-ring-BPDC"
    assert chem("NH2-BDC (IRMOF-3)") == "NH$_{2}$-BDC (IRMOF-3)"
    for unchanged in ("BDC (MOF-5)", "PBE-D3 label", "open-shell 3d", "N-ring-BDC", "F$_4$-BDC"):
        assert chem(unchanged) == unchanged


def test_reviewed_numbers():
    errors = pd.read_csv(ROOT / "results/checks/error_summary.csv").set_index(["group", "estimate"])
    model = errors.loc[("open-shell 3d", "model before DFT")]
    assert model.n == 13 and model.MAE_eV == 0.233 and abs(model.mean_dft_gap_eV - 0.405) < 1e-9
    assert errors.loc[("closed-shell Zn4O", "GFN1-xTB, pre-relaxed geometry")].max_abs_error_eV == 0.419
    cost = pd.read_csv(ROOT / "results/checks/cost_summary.csv").set_index("iteration").loc["all"]
    assert (cost.core_h_total, cost.core_h_frameworks_without_label, cost.pct_core_h_without_label) == (24604.0, 11894.0, 48.3)
    provenance = pd.read_csv(ROOT / "results/checks/qmof_provenance.csv").set_index("set")
    assert tuple(provenance.loc["all", ["n", "hypothetical"]]) == (20372, 3491)
    assert tuple(provenance.loc["hold-out (20 %)", ["n", "hypothetical"]]) == (4075, 706)


def test_the_xtb_sample_is_described_as_stratified():
    sample = pd.read_csv(ROOT / "data/xtb/qmof_validation_subset.csv")
    assert sample.tier.value_counts().sort_index().tolist() == [800, 800, 400]
    edges = sample.groupby("tier").bandgap_pbe_eV.agg(["min", "max"]).sort_index()
    assert edges["max"].iloc[0] <= 0.5 < edges["min"].iloc[1] and edges["max"].iloc[1] <= 1.5 < edges["min"].iloc[2]
    for page in ("README.md", "data/README.md", "docs/RESULTS_MAP.md"):
        assert "stratified by PBE" in (ROOT / page).read_text(encoding="utf-8"), page
    assert "OneDrive" not in (ROOT / "data/xtb/selection_report.txt").read_text(encoding="utf-8")



def test_revision_results_are_consistent():
    """The second run of the retrospective benchmark reproduces the archived hits, and the
    weights of the method-selection test recover the known error of the model."""
    import pandas as pd
    rev = ROOT / "results/revision"
    check = (rev / "retro_rerun_check.txt").read_text(encoding="utf-8")
    assert "different: 0" in check
    w = pd.read_csv(rev / "routing_weight_check.csv").set_index("group")
    assert abs(w.at["all", "model_MAE_pool_eV"] - w.at["all", "model_MAE_sample_weighted_eV"]) < 0.01
    h = pd.read_csv(rev / "retro_hits_ci.csv").set_index(["labels", "strategy"])
    assert abs(h.at[(27, "paper"), "mean_hits"] - 13.35) < 1e-9


def test_pool_completion_batch_is_the_rest_of_the_iteration_2_pool():
    import pandas as pd
    pool = pd.read_csv(ROOT / "data/al/iter2/acquisition_ranking.csv")
    sel = pd.read_csv(ROOT / "data/al/iter2/selected_batch.csv")
    rest = pd.read_csv(ROOT / "data/al/pool_completion/selected_batch.csv")
    assert set(rest.name) == set(pool.name) - set(sel.name) and len(rest) == 18
    pred = pd.read_csv(ROOT / "data/al/pool_completion/predictions_before_dft.csv")
    assert set(pred.name) == set(rest.name) and pred.xtb_prerelaxed.notna().all()
    for name in rest.name:
        assert (ROOT / "runs/pool_completion" / name / "relax/INCAR").exists()
        assert (ROOT / "data/prerelaxed" / f"{name}.vasp").exists()


def test_table_s3_counts_each_quality_test_once():
    """Regression: the "pairs <" test used to match the "heavy/H-H pairs <" reasons too."""
    t = pd.read_csv(ROOT / "results/tables/table_S03_qc.csv")
    counts = dict(zip(t.iloc[:, 0], t.iloc[:, 1]))
    assert counts["any pair closer than 0.70 Å"] == 1
    cat = pd.read_csv(ROOT / "data/catalogue/catalogue.csv")
    assert int((~cat.passed & cat.min_distance.lt(0.70)).sum()) == 1
    assert list(t.iloc[:, 1]) == [18, 16, 8, 5, 5, 3, 1]


def test_training_labels_of_each_iteration_are_recorded():
    for k, n in ((1, 6), (2, 11), (3, 18)):
        labels = pd.read_csv(ROOT / f"data/al/iter{k}/training_labels.csv")
        info = json.loads((ROOT / f"data/al/iter{k}/model_info.json").read_text(encoding="utf-8"))
        assert len(labels) == n == info["n_dft"] and labels.iteration.max() < k
    assert "cds__Co-N317__short-F4" not in set(pd.read_csv(ROOT / "data/al/iter2/training_labels.csv").name)


def test_review_checks_of_december_2026():
    spin = pd.read_csv(ROOT / "results/checks/spin_state_moments.csv")
    labels = spin[spin.label]
    assert len(spin) == 54 and len(labels) == 28
    assert sorted(labels[labels.state == "mixed"].name) == [
        "bcu__Co-N35__short-F4", "cds__Co-N317__long-Nring1", "cds__Cu-N409__long-Nring2",
        "cds__Cu-N409__short-F4", "cds__Fe-N355__short-H"]
    feasible = pd.read_csv(ROOT / "results/pool_completion/cap_feasible_batches.csv")
    hits = feasible[feasible.outcome == "gap_lt_0p5"]
    assert hits.batches.sum() == 2022 and dict(zip(hits.hits, hits.batches)) == {3: 352, 4: 1079, 5: 591}
    assert hits[hits.selected_batch == "yes"].hits.iloc[0] == 3
    sens = pd.read_csv(ROOT / "results/pool_completion/pool_sensitivity.csv")
    assert sens.prob_random_at_least_as_good.min() > 0.05          # no way of counting makes the batch beat chance
    base = pd.read_csv(ROOT / "results/revision/baseline_by_metal.csv").set_index(["set", "metal"])
    row = base.loc[("18 labels of the three iterations", "Fe, Co, Cu")]
    assert (row.MAE_model_eV, row.MAE_metal_median_eV) == (0.233, 0.302)
    spins = pd.read_csv(ROOT / "results/tables/table_S12_spin.csv")
    assert set(spins[spins["SCF conv."] == "no"]["ΔE (eV)"]) == {"–"}


def test_magnetic_controls_are_prepared_as_planned():
    """Inputs of docs/MAGNETIC_CONTROLS_PLAN.md: geometry and settings of the label, new initial moments only."""
    runs = ROOT / "runs/magnetic_controls"
    batch = pd.read_csv(runs / "batch.csv")
    assert len(batch) == 19 and batch.name.nunique() == 7 and dict(batch.tier.value_counts()) == {1: 7, 2: 6, 3: 6}
    allowed = {"SYSTEM", "MAGMOM", "ISYM", "ISTART", "ICHARG", "NUPDOWN", "LCHARG"}

    def incar(path):
        return dict(tuple(x.strip() for x in ln.split("=", 1)) for ln in path.read_text(encoding="utf-8").splitlines() if "=" in ln)

    def moments(text):
        out = []
        for tok in text.split():
            n, v = tok.split("*") if "*" in tok else (1, tok)
            out += [float(v)] * int(n)
        return out

    for b in batch.itertuples():
        d, old = runs / b.name / b.branch, ROOT / "runs" / b.archive / b.name
        ref, new = incar(old / "static" / "INCAR"), incar(d / "INCAR")
        assert {k for k in set(ref) | set(new) if ref.get(k) != new.get(k)} <= allowed, b.folder
        assert (new["ISYM"], new["ISTART"], new["NELM"], new["EDIFF"], new["NSW"]) == ("0", "0", "300", "1E-6", "0")
        assert (d / "KPOINTS").read_text() == (old / "static" / "KPOINTS").read_text()
        if (old / "static" / "POSCAR").exists():
            assert (d / "POSCAR").read_text() == (old / "static" / "POSCAR").read_text()
        natoms = sum(int(x) for x in (d / "POSCAR").read_text().splitlines()[6].split())
        seed = moments(new["MAGMOM"])
        assert len(seed) == natoms == b.atoms
        two_steps = (d / "INCAR.step1").exists()
        assert two_steps == (str(b.nupdown_step1) not in ("nan", ""))
        if two_steps:           # the constraint is only in step 1; the run that counts starts from its density
            s1 = incar(d / "INCAR.step1")
            assert "NUPDOWN" in s1 and "NUPDOWN" not in new and new["ICHARG"] == "1" and s1["LCHARG"] == ".TRUE."
        else:                   # an initial moment that no archived static run of the framework used
            assert new["ICHARG"] == "2"
            for run in ("static", "static_bs"):
                if (old / run / "INCAR").exists():
                    assert moments(incar(old / run / "INCAR")["MAGMOM"]) != seed, b.folder
    for folder in (runs, ROOT / "runs/budget_control"):
        assert not [f for f in folder.rglob("*") if f.name in ("POTCAR", "WAVECAR", "CHGCAR")]
    b = ROOT / "runs/budget_control/cds__Fe-N355__short-NH2"
    assert (b / "relax/POSCAR").read_text() == (ROOT / "runs/iter2/cds__Fe-N355__short-NH2/relax/CONTCAR").read_text()
    assert (b / "relax/INCAR").read_text() == (ROOT / "runs/iter2/cds__Fe-N355__short-NH2/relax/INCAR").read_text()
    plan = (ROOT / "docs/MAGNETIC_CONTROLS_PLAN.md").read_text(encoding="utf-8")
    assert "before any of the calculations below was run" in plan and "The labels of the study do not change" in plan


def test_control_solution_is_the_lowest_converged_run_of_any_cluster():
    mc = _script("32_magnetic_controls")
    old = pd.DataFrame([dict(run="archive fm-start", label=True, scf_converged=True, energy_eV=-10.0, gap_eV=0.3)])
    new = pd.DataFrame([dict(run="a (Grace)", scf_converged=True, energy_eV=-10.0005, gap_eV=0.8),
                        dict(run="a (FASTER)", scf_converged=False, energy_eV=-12.0, gap_eV=0.1)])
    # 0.0005 eV lower is inside the rule of 0.001 eV, and a run that did not converge is not a solution
    assert mc.control_solution(old, new)[0].run == "archive fm-start"
    new.loc[0, "energy_eV"] = -10.2
    assert mc.control_solution(old, new)[0].run == "a (Grace)"
    new.loc[1, ["scf_converged", "energy_eV"]] = [True, -10.3]
    assert mc.control_solution(old, new)[0].run == "a (FASTER)"


def test_cluster_scripts_of_the_controls():
    for f in ("runs/magnetic_controls/collect_results.sh", "runs/budget_control/collect_results.sh"):
        text = (ROOT / f).read_text(encoding="utf-8")
        # with set -e a "[ -f x ] && echo x" at the end of the list ends the script when x is missing
        code = [line.split("#")[0] for line in text.split("tar czf")[0].splitlines()]
        assert not [line for line in code if "] && echo" in line], f
    submit = (ROOT / "runs/magnetic_controls/submit_all.sh").read_text(encoding="utf-8")
    assert "sbatch_extra" in submit and ".cluster" in submit          # a second cluster only in its own copy of the folder
    plan = (ROOT / "docs/MAGNETIC_CONTROLS_PLAN.md").read_text(encoding="utf-8")
    assert "Written before any job was submitted on FASTER" in plan and "not a second attempt" in plan


def test_magnetic_controls_results_of_faster():
    runs = pd.read_csv(ROOT / "data/dft/magnetic_controls.csv")
    f = runs[(runs.cluster == "FASTER") & (runs.status == "finished")].set_index(["name", "branch"])
    assert len(f) == 13 and f.incar_as_prepared.all() and (f.cores == 64).all() and int(f.scf_converged.sum()) == 12
    checks = pd.read_csv(ROOT / "results/magnetic_controls/checks/runs_FASTER.csv")
    assert checks.inputs_are_the_prepared_files.all() and checks.potcar_titles_as_archived.all()
    assert ((checks["gap_occ_1e-8_eV"] - checks.gap_parser_eV).abs() < 2e-4).all() and (checks.fractional_states == 0).all()
    labels = pd.concat([pd.read_csv(ROOT / "data/dft/dft_results.csv"), pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")])
    labels = labels[labels.label_ok.astype(bool)].set_index("name")
    # a uniform solution below three of the mixed labels, with a gap inside the range of its family
    for name, branch, low, high in (("cds__Cu-N409__short-F4", "afm_ud_ud_m1", 0.69, 0.90), ("cds__Cu-N409__long-Nring2", "afm_ud_du_m1_O", 0.69, 0.90),
                                    ("cds__Co-N317__long-Nring1", "afm_ud_ud_m1", 0.64, 0.76)):
        r = f.loc[(name, branch)]
        assert r.energy_eV < labels.energy_eV[name] - 0.05 and low <= r.gap_eV <= high and r.state in ("AFM", "NM (low spin)")
    # the positive control gives back its label; the high spin solution of Co4 F4-BDC lies above the label
    pc = f.loc["cds__Cu-N409__short-H"]
    assert ((pc.energy_eV - labels.energy_eV["cds__Cu-N409__short-H"]).abs() < 0.005).all() and ((pc.gap_eV - 0.8934).abs() < 0.02).all()
    assert (f.loc["bcu__Co-N35__short-F4"].energy_eV > labels.energy_eV["bcu__Co-N35__short-F4"] + 0.4).all()
    # the labels of the study are the archived ones
    assert abs(labels.gap_eV["cds__Cu-N409__short-F4"] - 0.339) < 1e-3 and abs(labels.gap_eV["cds__Co-N317__long-Nring1"] - 0.026) < 1e-3
    log = pd.read_csv(ROOT / "data/dft/magnetic_controls_compute_log.csv")
    jobs = log[log.cluster == "FASTER"]
    assert len(jobs) == 13 and (jobs.state == "COMPLETED").all() and jobs.submit.min() > "2026-12-24 02:50:12"   # after the push of the deviation


def test_magnetic_controls_replicates_on_two_clusters():
    runs = pd.read_csv(ROOT / "data/dft/magnetic_controls.csv")
    g = runs[(runs.cluster == "Grace") & (runs.status == "finished")]
    assert len(g) == 13 and g.incar_as_prepared.all() and (g.cores == 48).all() and g.scf_converged.all()
    checks = pd.read_csv(ROOT / "results/magnetic_controls/checks/runs_Grace.csv")
    assert checks.inputs_are_the_prepared_files.all() and checks.potcar_titles_as_archived.all()
    assert ((checks["gap_occ_1e-8_eV"] - checks.gap_parser_eV).abs() < 2e-4).all() and (checks.fractional_states == 0).all()
    reps = pd.read_csv(ROOT / "results/magnetic_controls/replicates.csv")
    assert len(reps) == 12 and int(reps.same_solution.sum()) == 6          # the same input, a different solution in half of the branches
    assert reps[reps.same_solution].E_Grace_minus_FASTER_eV.abs().max() < 1e-3
    counts = json.loads((ROOT / "results/magnetic_controls/counts.json").read_text(encoding="utf-8"))
    assert counts["positive_control"]["passed"] == {"FASTER": True, "Grace": True}
    assert counts["open_shell_labels_of_the_three_iterations"]["with_control_solutions"] == {"below_0p5": 7, "below_1": 13}
    pool = counts["pool_of_iteration_2"]
    assert (pool["archived"]["hits_in_pool"], pool["with_control_solutions"]["hits_in_pool"]) == (10, 8)
    assert pool["with_control_solutions"]["prob_random_at_least_as_good"] == 0.48 and pool["archived"]["prob_random_at_least_as_good"] == 0.69
    summary = pd.read_csv(ROOT / "results/magnetic_controls/summary.csv").set_index("name")
    assert dict(summary.control_run[summary.changed]) == {"cds__Cu-N409__short-F4": "afm_ud_ud_m1 (FASTER)",
                                                          "cds__Cu-N409__long-Nring2": "afm_ud_ud_m1 (Grace)",
                                                          "cds__Co-N317__long-Nring1": "afm_ud_ud_m1 (FASTER)"}
    s31 = pd.read_csv(ROOT / "results/tables/table_S31_control_solutions.csv", dtype=str).set_index(["Framework", "Linker"])
    assert dict(s31["Lowest solution: gap (eV)"]) == {("Cu2 cds", "F4-BDC"): "0.89", ("Co4 bcu", "F4-BDC"): "0.53", ("Cu2 cds", "BDC"): "0.89",
                                                      ("Cu2 cds", "N2-ring-BPDC"): "0.79", ("Co2 cds", "N-ring-BPDC"): "0.70"}
    assert list(s31["Converged runs within 0.001 eV of it"]) == ["2 of 6", "0 of 4", "3 of 4", "3 of 5", "5 of 6"]
    s32 = pd.read_csv(ROOT / "results/tables/table_S32_control_runs.csv", dtype=str)
    assert len(s32) == 13 and dict(s32["Same solution"].value_counts()) == {"yes": 6, "no": 6, "–": 1}
    log = pd.read_csv(ROOT / "data/dft/magnetic_controls_compute_log.csv")
    assert len(log) == 26 and (log.state == "COMPLETED").all() and log.core_h.sum() < 3000
    assert log.submit.min() > "2026-12-23 16:20:37"                         # every job after the plan was public
