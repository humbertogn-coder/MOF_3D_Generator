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
    # the table says that the cap per net is not known, as the Supporting Information does; the rules file
    # records which values give the batch
    assert table["Diversity caps"].iloc[0] == "Net limit unknown, 2 per metal, 3 per substituent"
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
    new = pd.DataFrame([dict(run="a (Grace)", status="finished", scf_converged=True, energy_eV=-10.0005, gap_eV=0.8),
                        dict(run="a (FASTER)", status="finished", scf_converged=False, energy_eV=-12.0, gap_eV=0.1)])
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


def test_a_control_solution_needs_a_control_that_finished_and_converged():
    mc = _script("32_magnetic_controls")
    label = pd.DataFrame([dict(run="archive fm-start", label=True, scf_converged=True, energy_eV=-10.0, gap_eV=0.3)])
    lower = dict(run="a (Grace)", scf_converged=True, energy_eV=-10.2, gap_eV=0.8)
    # a lower run that is not finished is not a solution: the label stays
    assert mc.control_solution(label, pd.DataFrame([dict(lower, status="running")]))[0].run == "archive fm-start"
    assert mc.control_solution(label, pd.DataFrame([dict(lower, status="finished")]))[0].run == "a (Grace)"
    # a framework without a label: its archived solution is not a control solution; a finished control gives one
    archived = pd.DataFrame([dict(run="archive afmbs-start", label=False, scf_converged=True, energy_eV=-10.0, gap_eV=0.6)])
    not_run = pd.DataFrame([dict(run="nm (Grace)", status="not run", scf_converged=None, energy_eV=None, gap_eV=None)])
    assert mc.control_solution(archived, not_run) == (None, None)
    assert mc.control_solution(archived, pd.DataFrame([dict(lower, status="finished")]))[0].run == "a (Grace)"

    # the archive: Cu2 N-ring-BPDC (no label, tier 3 not run) has no control solution
    cu = "cds__Cu-N409__long-Nring1"
    summary = pd.read_csv(ROOT / "results/magnetic_controls/summary.csv").set_index("name")
    assert summary.runs_finished[cu] == 0 and not summary.control_is_label[cu] and not summary.changed[cu]
    assert pd.isna(summary.control_run[cu]) and pd.isna(summary.control_gap_eV[cu]) and pd.isna(summary.label_gap_eV[cu])
    branches = pd.read_csv(ROOT / "results/magnetic_controls/branches.csv")
    old = branches[(branches.name == cu) & (branches.branch == "archive afmbs-start")].iloc[0]
    assert abs(old.gap_eV - 0.6232) < 1e-4 and not old.control_solution and not old.label          # still listed, as an archived solution
    assert not branches[branches.name == cu].control_solution.any()
    counts = json.loads((ROOT / "results/magnetic_controls/counts.json").read_text(encoding="utf-8"))
    assert counts["pool_of_iteration_2"]["with_control_solutions_and_Cu2_N_ring_BPDC_labelled"] is None
    # every control solution that is a new run finished and converged; only frameworks with such a run change
    chosen = branches[branches.control_solution & branches.new]
    assert len(chosen) == 3 and (chosen.status == "finished").all() and chosen.scf_converged.astype(bool).all()
    assert not summary.changed[summary.runs_converged == 0].any()
    runs = pd.read_csv(ROOT / "data/dft/magnetic_controls.csv")
    done = runs[runs.status == "finished"]
    assert dict(runs.groupby("cluster").size()) == {"FASTER": 19, "Grace": 19} and dict(done.groupby("cluster").size()) == {"FASTER": 13, "Grace": 13}
    assert int(done.scf_converged.astype(bool).sum()) == 25
    # the labels of the study are the archived ones, in the label files and in the training sets
    first = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    first = first[first.label_ok.astype(bool) & ~first.name.str.contains("__afm")].set_index("name")
    later = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    later = later[later.label_ok.astype(bool) & ~later.name.str.contains("__afm")].set_index("name")
    assert len(first) == 18 and len(later) == 18 and not set(first.index) & set(later.index)
    gaps = pd.concat([first.gap_eV, later.gap_eV])
    archived_gap = {"cds__Cu-N409__short-F4": 0.339, "cds__Cu-N409__long-Nring2": 0.462, "cds__Co-N317__long-Nring1": 0.026}
    assert dict(summary.control_gap_eV[summary.changed]) == {"cds__Cu-N409__short-F4": 0.8855, "cds__Cu-N409__long-Nring2": 0.788,
                                                             "cds__Co-N317__long-Nring1": 0.6957}
    for name, gap in archived_gap.items():
        assert abs(gaps[name] - gap) < 5e-4 and abs(summary.label_gap_eV[name] - gap) < 5e-4
    trained = pd.read_csv(ROOT / "data/al/iter3/training_labels.csv").set_index("name")
    assert abs(trained.gap_eV["cds__Cu-N409__short-F4"] - 0.339) < 5e-4
    # sensitivity, kept apart: 15 and 12 of the 28 open-shell labels below 0.5 eV; 10 and 8 of the pool of 26
    open_shell = gaps[pd.concat([first.metal, later.metal]) != "Zn"]
    control = open_shell.copy()
    control.update(summary.control_gap_eV[summary.changed])
    assert len(open_shell) == 28 and (open_shell < 1).all() and (control < 1).all()
    assert (int((open_shell < 0.5).sum()), int((control < 0.5).sum())) == (15, 12)
    pool = counts["pool_of_iteration_2"]
    assert (pool["archived"]["hits_in_pool"], pool["archived"]["hits_in_selected_batch"]) == (10, 3)
    assert (pool["with_control_solutions"]["hits_in_pool"], pool["with_control_solutions"]["hits_in_selected_batch"]) == (8, 3)
    primary = json.loads((ROOT / "results/pool_completion/pool_summary.json").read_text(encoding="utf-8"))["complete_pool"]["gap_lt_0p5"]
    assert (primary["hits_in_pool"], primary["hits_in_selected_batch"], round(primary["prob_random_batch_at_least_as_good"], 2)) == (10, 3, 0.69)
    # no script other than the two of the controls reads their results: models, batches, tables of the labels and the
    # prospective comparison are built from the archived labels only
    readers = sorted(f.name for f in list((ROOT / "scripts").glob("*.py")) + list((ROOT / "src/mofal").glob("*.py"))
                     if "magnetic_controls" in f.read_text(encoding="utf-8"))
    # script 34 reads the control solutions for the rows that carry their name and for nothing else
    # (test_closing_checks_follow_from_the_archive checks it)
    assert readers == ["32_magnetic_controls.py", "33_magnetic_controls_checks.py", "34_closing_checks.py"]


def test_table_s29_is_rounded_once():
    rc = _script("31_review_checks")
    archived = pd.read_csv(ROOT / "results/revision/baseline_by_metal.csv")
    table = pd.read_csv(ROOT / "results/tables/table_S29_baseline_by_metal.csv", dtype=str)
    med = pd.read_csv(ROOT / "results/revision/qmof_metal_medians.csv").set_index("primary_metal").QMOF_median_gap_eV
    first = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    first = first[first.label_ok.astype(bool) & ~first.name.str.contains("__afm")].copy()
    first["mu"] = [pd.read_csv(ROOT / f"data/al/iter{int(k)}/predictions.csv").set_index("name").mu[n] for n, k in zip(first.name, first.iteration)]
    first["median"] = first.metal.map(med)
    rec = pd.read_csv(ROOT / "data/al/pool_completion/predictions_before_dft.csv").set_index("name")
    later = pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")
    later = later[later.label_ok.astype(bool) & ~later.name.str.contains("__afm")].copy()
    later["mu"], later["median"] = later.name.map(rec.mu_iter2), later.name.map(rec.qmof_metal_median)
    sets = {"18 labels of the three iterations": first, "18 labels of the completed pool": later}
    assert len(table) == 12 and list(table.Labels) == list(archived.set) and list(table.Metal) == list(archived.metal)
    for row in table.itertuples():
        g = sets[row.Labels]
        x = g if row.Metal == "all" else g[g.metal != "Zn"] if row.Metal == "Fe, Co, Cu" else g[g.metal == row.Metal]
        assert int(row.n) == len(x)
        for column, value in (("MAE model (eV)", (x.mu - x.gap_eV).abs().mean()), ("Bias model (eV)", (x.mu - x.gap_eV).mean()),
                              ("MAE QMOF median of the metal (eV)", (x["median"] - x.gap_eV).abs().mean()),
                              ("Bias median (eV)", (x["median"] - x.gap_eV).mean())):
            assert table.at[row.Index, column] == (f"{value:+.2f}" if "Bias" in column else f"{value:.2f}"), (row.Labels, row.Metal, column)
    # the cell that two roundings had moved: -0.0949 eV is -0.09, not -0.10 (through -0.095)
    co = (table.Labels == "18 labels of the completed pool") & (table.Metal == "Co")
    x = later[later.metal == "Co"]
    assert len(x) == 7 and abs((x["median"] - x.gap_eV).mean() + 0.0949) < 1e-6 and table[co]["Bias median (eV)"].iloc[0] == "-0.09"
    assert "base_full" in (ROOT / "scripts/31_review_checks.py").read_text(encoding="utf-8") and callable(rc.baseline_by_metal)


def test_documented_xtb_comparisons_and_core_hours():
    from scipy.stats import spearmanr
    xtb = pd.read_csv(ROOT / "results/xtb_candidates/xtb_candidates.csv")
    labels = pd.read_csv(ROOT / "data/dft/dft_results.csv")
    labels = labels[labels.label_ok.astype(bool) & ~labels.name.str.contains("__afm")].set_index("name")
    # 1. GFN1-xTB at the DFT geometry against the PBE-D3 labels of the 13 open-shell frameworks
    at_dft = xtb[(xtb.geometry == "dft") & (xtb.status == "ok")].set_index("name").gap_eV
    o = labels[labels.metal != "Zn"]
    assert len(o) == 13 and at_dft.reindex(o.index).notna().all()
    assert abs((at_dft[o.index] - o.gap_eV).abs().mean() - 0.515069) < 1e-6
    assert abs(spearmanr(at_dft[o.index], o.gap_eV)[0] + 0.445055) < 1e-6
    # 2. GFN1-xTB at the pre-relaxed geometry against the initial model: two predictors, 56 of 131 frameworks
    first = pd.read_csv(ROOT / "data/al/iter0/predictions.csv").set_index("name")
    pre = xtb[(xtb.geometry == "chgnet") & (xtb.status == "ok") & xtb.gap_eV.notna()].set_index("name").join(first[["mu", "open_shell"]])
    assert len(first) == 131 and len(pre) == 56 and pre.mu.notna().all()
    closed, opened = pre[~pre.open_shell.astype(bool)], pre[pre.open_shell.astype(bool)]
    assert (len(closed), len(opened)) == (33, 23)
    assert abs(spearmanr(closed.gap_eV, closed.mu)[0] - 0.589906) < 1e-6 and abs(spearmanr(opened.gap_eV, opened.mu)[0] - 0.163043) < 1e-6
    readme = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
    assert "Against the PBE-D3(BJ) labels, at the DFT geometry" in readme and "−0.45 (n = 13" in readme
    assert "Against the prediction μ of the initial model" in readme and "agreement between two predictors, not an accuracy" in readme
    assert "56 frameworks of the catalogue of 131" in readme
    # 3. core-hours: the three stages are added once; the OUTCAR timing of the controls is not a further cost
    stages = [pd.read_csv(ROOT / f"data/dft/{f}").core_h.sum() for f in ("compute_log.csv", "pool_completion_compute_log.csv", "magnetic_controls_compute_log.csv")]
    assert [round(float(s), 1) for s in stages] == [24604.0, 13400.1, 1909.8] and round(sum(stages)) == 39914
    counts = json.loads((ROOT / "results/magnetic_controls/counts.json").read_text(encoding="utf-8"))
    assert counts["core_hours"]["used"] == 1905.7
    assert "about 39,914" in readme and "not a cost to add" in readme
    # the title of the manuscript, as in the submitted file
    assert "Active-learning-guided screening of three-dimensional metal-organic frameworks: Prospective validation and limits of band-gap prediction" in readme


def test_forces_are_recorded_at_the_solution_that_gave_the_label():
    runs = pd.read_csv(ROOT / "results/checks/spin_state_moments.csv")
    assert len(runs) == 54 and runs.fmax_eV_A.notna().all()
    files = pd.concat([pd.read_csv(ROOT / "data/dft/dft_results.csv"), pd.read_csv(ROOT / "data/dft/pool_completion_results.csv")])
    files = files[~files.name.str.contains("__afm")].set_index("name")
    fm = runs[runs.start == "fm-start"]
    # static_fmax of the label files is the force at the ferromagnetic start, whatever solution gave the label
    assert len(fm) == 29 and ((fm.fmax_eV_A.values - files.static_fmax[fm.name].values).__abs__() < 2e-3).all()
    other = runs[runs.label & (runs.start != "fm-start")].set_index("name")
    assert len(other) == 13 and other.fmax_eV_A.idxmax() == "cds__Co-N317__short-F4" and abs(other.fmax_eV_A.max() - 0.660) < 1e-9
    assert abs(files.static_fmax["cds__Co-N317__short-F4"] - 0.593) < 1e-9          # the other number, at the other solution
    numbers = json.loads((ROOT / "results/checks/review_numbers.json").read_text(encoding="utf-8"))
    assert numbers["largest_force_at_such_a_label_eV_A"] == 0.66 and numbers["labels_from_another_start_than_the_ferromagnetic_one"] == 13


def test_table_s19_is_rounded_once_and_the_xtb_version_is_recorded():
    xbe = pd.read_csv(ROOT / "results/band_edges/xtb_vs_dft_band_edges.csv")
    text = pd.read_csv(ROOT / "results/band_edges/xtb_vs_dft_band_edges.csv", dtype=str)
    assert all(len(v.split(".")[1]) == 6 for v in text.VB_xtb_Ocarb)                  # enough decimals to round once
    be = pd.read_csv(ROOT / "results/band_edges/band_edge_character.csv").set_index("name")
    table = pd.read_csv(ROOT / "results/tables/table_S19_xtb_edges.csv", dtype=str)
    assert list(xbe.label) == ["NH$_2$", "long-N$_2$-ring", "long-N-ring", "N-ring", "H"] and len(table) == 5
    columns = {"Gap xTB": "gap_xtb", "VB linker xTB": "VB_xtb_linker", "VB O_{carb} xTB": "VB_xtb_Ocarb", "VB μ_{4}-O xTB": "VB_xtb_oxo",
               "CB linker xTB": "CB_xtb_linker", "CB O_{carb} xTB": "CB_xtb_Ocarb"}
    for i, r in xbe.iterrows():
        for shown, column in columns.items():
            assert table.at[i, shown] == f"{r[column]:.2f}", (r["name"], column)
        for shown, column in (("VB linker DFT", "VB_linker"), ("VB O_{carb} DFT", "VB_Ocarb"), ("CB linker DFT", "CB_linker")):
            assert table.at[i, shown] == f"{be.at[r['name'], column]:.2f}"            # the same numbers as Table S15
    cell = xbe.set_index("name").VB_xtb_Ocarb["pcu__Zn-N16__long-Nring2"]
    assert 0.04500 < cell < 0.04505 and table.at[1, "VB O_{carb} xTB"] == "0.05"      # 0.045 in the old file, shown as 0.04
    # the archived gaps of script 16 at the DFT geometry are the gaps of this file (one version of tblite made both)
    cand = pd.read_csv(ROOT / "results/xtb_candidates/xtb_candidates.csv")
    cand = cand[(cand.geometry == "dft") & (cand.status == "ok")].set_index("name").gap_eV
    assert ((xbe.set_index("name").gap_xtb - cand[xbe.name]).abs() < 6e-5).all()
    req = (ROOT / "requirements.txt").read_text(encoding="utf-8")
    assert "tblite==0.7.0" in req and "tblite==0.4" not in req


def test_closing_checks_follow_from_the_archive(monkeypatch):
    """Script 34 without raw outputs gives the archived files again, and the numbers quoted in the text."""
    c = _script("34_closing_checks")
    written = {}
    monkeypatch.setattr(c, "write", lambda df, path, **kw: written.__setitem__(path.name, df))
    lab = c.labels()
    nb = c.node_baseline(lab)
    feas = c.feasible_by_treatment()
    forces = c.label_forces(lab)
    for name, new in written.items():
        folder = "pool_completion" if name.startswith("cap_feasible") else "checks"
        old = pd.read_csv(ROOT / "results" / folder / name)
        pd.testing.assert_frame_equal(pd.read_csv(pd.io.common.StringIO(new.to_csv(index=False))), old, check_exact=False, atol=1e-9)
    s = nb["summary"].set_index("estimate")
    assert round(s.MAE_all_eV["mean_earlier_labels_of_node"], 3) == 0.147 and round(s.MAE_all_eV["mu_iter3"], 3) == 0.369
    assert s.closer_than_final_model["mean_earlier_labels_of_node"] == 13
    assert list(nb["node"].earlier_labels) == [5, 4, 1, 2] and list(nb["node"].later_labels) == [3, 3, 7, 5]
    # the model did not get better on these labels as labels were added
    assert s.MAE_all_eV[["mu_iter0", "mu_iter1", "mu_iter2", "mu_iter3"]].round(2).tolist() == [0.39, 0.37, 0.37, 0.37]
    assert list(feas.hits_in_pool) == [9, 10, 8] and list(feas.hits_in_selected_batch) == [3, 3, 3]
    old = pd.read_csv(ROOT / "results/pool_completion/cap_feasible_batches.csv")
    old = old[old.outcome == "gap_lt_0p5"]
    assert feas.distribution[1] == "; ".join(f"{h}: {b}" for h, b in zip(old.hits, old.batches))
    assert (feas.share_allowed_with_more_hits > 0.67).all() and (feas.prob_random_at_least_selected > 0.47).all()
    assert len(forces) == 36 and int((forces.fmax_eV_A > 0.05).sum()) == 20 and int((forces.fmax_eV_A > 0.25).sum()) == 10
    co2 = forces[forces.framework == "Co2 cds"]
    assert len(co2) == 8 and co2.fmax_eV_A.min() > 0.45
    t = pd.read_csv(ROOT / "results/tables/table_S37_label_forces.csv")
    assert t.Labels.tolist()[-1] == 36 and t["Relaxation stopped by hand"].tolist()[-1] == 9
    # the control solutions enter only the rows that carry their name: without them nothing else changes
    monkeypatch.setattr(c, "control_gaps", lambda: pd.Series(dtype=float))
    nb0, feas0 = c.node_baseline(lab), c.feasible_by_treatment()
    pd.testing.assert_frame_equal(nb0["summary"], nb["summary"])
    pd.testing.assert_frame_equal(nb0["node"], nb["node"])
    pd.testing.assert_frame_equal(nb0["table"], nb["table"])
    pd.testing.assert_frame_equal(feas0.iloc[:2], feas.iloc[:2])
    assert feas0.hits_in_pool[2] == feas0.hits_in_pool[1] and "control" in feas.treatment[2]
    assert {k: v for k, v in nb0["numbers"].items() if k != "with_control_solutions"} == \
           {k: v for k, v in nb["numbers"].items() if k != "with_control_solutions"}


def test_projection_and_geometry_checks_of_the_labels():
    p = pd.read_csv(ROOT / "results/checks/projection_convention.csv")
    cols = [c for c in p.columns if c.startswith("max_change_of_a_share")]
    assert len(p) == 36 and int((p.n_fractional_occupations > 0).sum()) == 7
    assert p.loc[p.n_fractional_occupations == 0, cols].abs().max().max() < 1e-9     # integer occupations: nothing changes
    assert p[cols].max().max() < 0.12 and p.largest_group_unchanged.all()
    assert (p.gap_A_eV - p.gap_label_eV).abs().max() < 2e-3                           # the labels use the 1e-8 threshold
    g = pd.read_csv(ROOT / "results/checks/label_geometry_coordination.csv")
    assert len(g) == 36 and (g.dimensionality_label == "3D").all()
    changed = g[g.coordination_changed]
    assert len(changed) == 4 and changed.framework.isin(["Co4 bcu", "Fe4 bcu"]).all()
    for col in ("coordination_changed_factor_1p1", "coordination_changed_factor_1p25"):
        assert g.loc[g[col], "framework"].isin(["Co4 bcu", "Fe4 bcu"]).all() and g[col].sum() >= 3
    assert len(pd.read_csv(ROOT / "results/tables/table_S38_projection_convention.csv")) == 7


def test_table_s5_compares_with_the_qmof_entries_of_the_same_framework():
    e = pd.read_csv(ROOT / "results/validation_known_mofs_entries.csv")
    assert len(e) == 7 and int(e.same_framework.sum()) == 5
    out = e[~e.same_framework].set_index("mof")
    assert out.catenation["MOF-5 (IRMOF-1)"] == "cat1" and out.linker_of_mofid["IRMOF-3"].startswith("Nc1cc(")
    t = pd.read_csv(ROOT / "results/tables/table_S05_known.csv").set_index("Known MOF")
    assert t["QMOF entries"].tolist() == ["2 of 3", "1 of 1", "2 of 3"]
    assert t["QMOF PBE gap (eV)"]["MOF-5 (IRMOF-1)"] == "3.54 to 3.55" and t["Density QMOF"]["MOF-5 (IRMOF-1)"] == "0.58 to 0.60"
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "scripts/34_closing_checks.py" in readme and "table_S39_label_geometry.csv" in (ROOT / "docs/RESULTS_MAP.md").read_text(encoding="utf-8")


def test_tables_follow_the_final_supporting_information():
    """Cells that the submitted Supporting Information states and that the tables of release 1.2 did not."""
    t = lambda name: pd.read_csv(ROOT / "results/tables" / name, dtype=str, keep_default_na=False)
    cat = pd.read_csv(ROOT / "data/catalogue/catalogue.csv")
    mn = cat[cat.node_id == "N288"].groupby("topology").passed.agg(["size", "sum"])
    assert mn["size"].to_dict() == {"cds": 8, "nbo": 8} and mn["sum"].to_dict() == {"cds": 8, "nbo": 0}
    s1 = t("table_S01_nodes.csv").set_index("PORMAKE node")
    assert s1.Nets["N288"] == "cds, nbo" and s1["Frameworks passing QC"]["N288"] == "8"
    s4 = t("table_S04_catalogue.csv")
    nbo = s4[s4.Net == "nbo"].iloc[0]
    assert nbo.Mn == "0" and nbo.Ni == "–"                       # built and none passed, against not built
    assert cat.groupby(["node_id", "topology"]).ngroups == 21
    # Table S11 gives the QMOF gap of the entries that are the same framework, as Table S5 does
    e = pd.read_csv(ROOT / "results/validation_known_mofs_entries.csv")
    mean = e[e.same_framework].groupby("mof").gap_PBE_qmof.mean()
    s11 = t("table_S11_labels_full.csv").set_index("Framework")
    assert s11["QMOF PBE (eV)"]["Zn_{4}O pcu, BDC"] == f"{mean['MOF-5 (IRMOF-1)']:.2f}" == "3.54"
    assert s11["QMOF PBE (eV)"]["Zn_{4}O pcu, NH_{2}-BDC"] == f"{mean['IRMOF-3']:.2f}" == "2.34"
    assert (s11["QMOF PBE (eV)"] != "–").sum() == 2
    assert s11["Relax. stopped"]["Co_{4} bcu, BDC"] == "no*" and (s11["Relax. stopped"] == "no*").sum() == 1
    assert t("table_S12_spin.csv").columns[-1] == "Use"
    s38 = t("table_S38_projection_convention.csv")
    assert s38["Gap of the label (eV)"].tolist()[0] == "0.014" and s38["Gap, threshold 0.5 (eV)"].tolist()[0] == "0.006"
    assert t("table_S25_pool_predictions.csv")["QMOF median of the metal"].tolist()[0] == "0.30"
