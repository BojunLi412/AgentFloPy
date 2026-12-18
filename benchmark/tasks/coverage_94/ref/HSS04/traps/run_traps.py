"""HSS04 trap runs: one variant of the reference per listed trap; shift of every key over its tolerance.
    python run_traps.py          (about 3 minutes; run it on a compute node with drafts/special_sites/sr)
Writes trap<n>_<name>.json (common.save_trap) and traps_summary.json.
"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import model
from common import scratch, save_trap

TID = "HSS04"
TOL = json.loads((HERE.parent / "tol.json").read_text())
REF = json.loads((HERE.parent / "answer.json").read_text())

TRAPS = [
    (1, "tvk_k_without_k33", "mf6_behavior",
     "TVK lists only K for the caved cells: in MF6 6.8.1 K33 never follows a TVK change of K (also when NPF has no "
     "K33), so the caved zone keeps the vertical conductivity of the intact rock and does not drain to the seam.",
     {"tvk_k33": False}),
    (2, "tvs_skipped_without_sto_period_block", "mf6_behavior",
     "The STO file has PERIOD blocks only for the steady period and the first transient period (the usual way to "
     "write it): MF6 6.8.1 reads TVS data only in stress periods for which STO has its own PERIOD block, so every "
     "storage change of the caved zone is skipped without a message.",
     {"tvs": "skip"}),
    (3, "tvs_heads_kept_instead_of_water", "mf6_behavior",
     "The storage change is made with DISABLE_STORAGE_CHANGE_INTEGRATION (or by stopping and restarting the run "
     "from its heads with new storage values): the head is kept, so the new pore space counts as full of water and "
     "that water is created; the TVS default keeps the stored water, as the text asks.",
     {"tvs": "disable"}),
    (4, "ten_equal_steps_per_period", "time_discretization",
     "Stress periods only at the stated dates, 10 equal time steps in each (about 32 days): the pulse of water after "
     "caving is smeared and the 30-day inflow is interpolated inside one step.",
     {"one_step": 10, "no_window_break": True}),
    (5, "drain_conductance_not_converted", "unit_conversion",
     "The drain conductance of 2 L/s per metre is entered as 2 m2/d instead of 172.8 m2/d.",
     {"drain_unit_factor": 1.0}),
    (6, "bedrock_layers_confined", "storage_setting",
     "Layers 2 to 6 are set non-convertible (ICELLTYPE / ICONVERT 0) because they are confined before mining: they "
     "cannot desaturate, the specific yield (also the one set by TVS) is never used, and the transmissivity of "
     "drained rock stays full.",
     {"iconvert_bedrock": 0}),
]
EXTRA = [   # further wrong set-ups, for the notes (not listed traps)
    ("one_step_per_period", {"one_step": 1, "no_window_break": True}),
    ("k_in_m_per_s_used_as_m_per_d", {"k_unit_factor": 1.0}),
    ("no_tvk_no_tvs", {"no_tvk": True, "tvs": "none"}),
    ("storage_steady_everywhere", {"all_steady": True}),
]

if __name__ == "__main__":
    only = sys.argv[1:]
    summary = {}
    for n, name, ttype, desc, var in TRAPS:
        if only and str(n) not in only:
            continue
        a = model.solve(var, scratch(TID, f"trap{n}"))
        rec = save_trap(TID, n, name, ttype, desc, REF, a, TOL,
                        note=f"variant {var}; IMS set {a['_diag']['ims_set']}; TVS 'Setting' lines in the listing: "
                             f"{a['_diag']['n_tvs_set_lines']}; farm-bore drawdown max {a['_diag']['farm_dd_max']:.3f} m")
        summary[f"trap{n}_{name}"] = {"type": ttype, "max_shift_over_tol": rec["max_shift_over_tol"],
                                      "answers": {k: a[k] for k in model.KEYS}}
    if not only or "extra" in only:
        for name, var in EXTRA:
            try:
                a = model.solve(var, scratch(TID, "trapx_" + name))
                summary["extra_" + name] = {"answers": {k: a[k] for k in model.KEYS},
                                            "farm_dd_max": a["_diag"]["farm_dd_max"]}
                print("[extra]", name, {k: a[k] for k in model.KEYS})
            except Exception as ex:
                summary["extra_" + name] = {"error": str(ex)[-300:]}
                print("[extra]", name, "FAILED", str(ex)[-200:])
    old = {}
    f = HERE / "traps_summary.json"
    if f.exists() and only:
        old = json.loads(f.read_text())
    old.update(summary)
    f.write_text(json.dumps(old, indent=1, default=float))
