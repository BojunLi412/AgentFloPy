"""XSS09 trap runs: one variant of the reference per listed trap; shift of every key over its tolerance.
    python run_traps.py          (about 2 minutes)
Writes trap<n>_<name>.json (common.save_trap) and traps_summary.json.
"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import model
from common import scratch, save_trap

TID = "XSS09"
TOL = json.loads((HERE.parent / "tol.json").read_text())
REF = json.loads((HERE.parent / "answer.json").read_text())

TRAPS = [
    (1, "tvs_skipped_without_sto_period_blocks", "mf6_behavior",
     "The STO file keeps its STEADY-STATE block for period 1 and gets one TRANSIENT block for period 2 only: MF6 "
     "6.8.1 reads TVS data only in periods for which STO has its own PERIOD block, so the void of stages 2 and 3 "
     "keeps the storage of rock without any message and the pit lake rises far too fast.",
     {"tvs": "skip"}),
    (2, "tvk_k_without_k33", "mf6_behavior",
     "TVK lists only K for the mined-out cells: K33 never follows K in MF6 6.8.1, so the void keeps the vertical "
     "conductivity of rock; after pumping stops the water that seeps into the upper benches cannot drop into the "
     "deep part of the pit and the lake level at the gauge lags.",
     {"tvk_k33": False}),
    (3, "tvs_heads_kept_instead_of_water", "mf6_behavior",
     "The storage of the void is set with DISABLE_STORAGE_CHANGE_INTEGRATION (or by restarting from saved heads with "
     "new storage arrays): the head is kept, so a mined-out cell counts as full of water (specific yield 1) up to the "
     "old water level and that water, which never existed, runs to the sump.",
     {"tvs": "disable"}),
    (4, "disu_layer_offset_forgotten", "grid_numbering",
     "MB3 is looked up by its coordinates among the cells and the node of layer 1 is used (the DISU grid has no "
     "layer index; layer 3 is node + 2 x 739): the head of the wrong layer is reported.",
     {"mb3_layer_offset_forgotten": True}),
    (5, "delivered_solver_settings_and_continue", "solver_convergence",
     "The delivered IMS file (6 outer iterations, closure 0.05 m) and the CONTINUE option of mfsim.nam are kept: "
     "the run ends with 'Normal termination' although 34 time steps did not converge; the drain flows of those "
     "steps are wrong.",
     {"loose_solver": True}),
    (6, "layers_2_and_3_left_non_convertible", "existing_model_setting",
     "ICELLTYPE (NPF) and ICONVERT (STO) of layers 2 and 3 are left at 0 as delivered: the deep part of the pit "
     "cannot hold a free water level, its specific yield of 1 is never used and the lake gauge jumps up at once.",
     {"keep_confined": True}),
    (7, "bore_rates_not_converted", "unit_conversion",
     "The bore rates of 6 and 4 L/s are entered as 6 and 4 m3/d instead of 518.4 and 345.6 m3/d.",
     {"bore_rate_factor": 1.0}),
    (8, "sump_volume_from_drn_term_only", "output_extraction",
     "The sump volume is summed from the DRN budget term alone: with the mover that term holds only the 35 % that is "
     "not moved; the other 65 % is under DRN-TO-MVR.",
     {"sump_from_drn_term": True}),
    (9, "creek_flow_from_model_outflow", "output_extraction",
     "The creek flow is taken from the outflow of the SFR package at the model edge (EXT-OUTFLOW of the last reach) "
     "instead of the flow leaving the gauge reach, 11 reaches upstream.",
     {"gauge_from_outlet": True}),
    (10, "transient_run_started_from_the_ic_file", "storage_setting",
     "The mining run is made transient from its first period, starting from the IC file of the delivered model, "
     "which holds the starting guess of the steady solver (190 m everywhere) and not the pre-mining heads: the "
     "initial state and the reference of the drawdown are wrong. The run needs a steady-state first period (STO: "
     "STEADY-STATE in period 1, TRANSIENT in every later period).",
     {"no_steady_start": True}),
]
EXTRA = [   # further wrong set-ups, for the notes (not listed traps)
    ("sump_volume_from_drn_to_mvr_only", {"sump_from_mvr_term": True}),
    ("mb3_node_off_by_one", {"mb3_node_shift": 1}),
    ("no_tvk_no_tvs", {"no_void": True}),
    ("all_mine_water_to_creek", {"creek_share": 1.0}),
    ("no_ghost_nodes", {"no_gnc": True}),
    ("ten_equal_steps_per_period", {"equal_steps": 10}),
]

if __name__ == "__main__":
    only = sys.argv[1:]
    summary = {}
    for n, name, ttype, desc, var in TRAPS:
        if only and str(n) not in only:  
            continue
        a = model.solve(var, scratch(TID, f"trap{n}"))
        d = a["_diag"]
        rec = save_trap(TID, n, name, ttype, desc, REF, a, TOL,
                        note=f"variant {var}; non-converged steps {d['n_nonconverged_steps']}; TVS 'Setting' lines "
                             f"{d['n_tvs_set_lines']}; largest step discrepancy {d['max_abs_percent_discrepancy']:.2f} %")
        summary[f"trap{n}_{name}"] = {"type": ttype, "max_shift_over_tol": rec["max_shift_over_tol"],
                                      "answers": {k: a[k] for k in model.KEYS}}
    if not only or "extra" in only:
        for name, var in EXTRA:
            try:
                a = model.solve(var, scratch(TID, "trapx_" + name))
                summary["extra_" + name] = {"answers": {k: a[k] for k in model.KEYS}}
                print("[extra]", name, {k: a[k] for k in model.KEYS})
            except Exception as ex:
                summary["extra_" + name] = {"error": str(ex)[-300:]}
                print("[extra]", name, "FAILED", str(ex)[-200:])
    f = HERE / "traps_summary.json"
    old = json.loads(f.read_text()) if (f.exists() and only) else {}
    old.update(summary)
    f.write_text(json.dumps(old, indent=1, default=float))
