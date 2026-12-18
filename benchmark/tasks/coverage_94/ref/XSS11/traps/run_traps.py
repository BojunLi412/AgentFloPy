"""XSS11 - one run per listed trap (shift of every key over its tolerance), plus a few extra wrong variants.
    sr <workdir> run_traps.py        (about 2 minutes on a compute node)
"""
import json, sys
from pathlib import Path
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import REF, scratch, save_trap, shifts, clean_binaries, DRAFT  # noqa: E402
import model as M  # noqa: E402

TID = "XSS11"
ref = M.solve({}, ws=scratch(TID, "traps/ref"))
stored = json.loads((REF / TID / "answer.json").read_text())
assert all(abs(ref[k] - stored[k]) < 1e-6 * max(1.0, abs(stored[k])) for k in M.KEYS), "answer.json is not the current reference"

TRAPS = [
    (1, "tvk_k_only", "mf6_behavior", dict(liner="k_only"),
     "TVK changes K of the lined layer-1 cells only. The NPF package uses K33OVERK: the ratio was turned into an "
     "absolute K33 when NPF was read, TVK leaves it alone, so the liner does not act vertically."),
    (2, "lak_conductance_not_updated", "mf6_behavior", dict(liner="tvk"),
     "TVK sets K = 0.003 and K33 = 1.0 (ratio) correctly, but LAK keeps the lake-to-cell conductance it computed at the "
     "start from the old K33 (half of the 2-ft layer): only the lower half of the liner acts."),
    (3, "start_stage_flat_floor", "package_geometry", dict(start="flat"),
     "Starting stage from 60 acre-ft with a flat floor at the lowest bench (5202 ft + V / total area) instead of the "
     "stage-volume relation of the lake's own connections (three benches)."),
    (4, "delivered_solver_settings", "solver_convergence", dict(ims="delivered"),
     "The IMS file of the delivered model is kept (OUTER_DVCLOSE 0.2 ft, INNER_DVCLOSE 0.1 ft, INNER_RCLOSE 10000 ft3/d): "
     "normal termination, budget errors of several percent."),
    (5, "cellid_file_numbers_in_flopy", "grid_numbering", dict(cells="shift"),
     "The 1-based (layer, cell2d) numbers of the text files are used as 0-based flopy indices for the TVK cells and "
     "for the piezometer: the liner lands in layer 2, one cell further, the head is read in the wrong cell."),
    (6, "weir_without_unit_conversion", "existing_model_setting", dict(weir=False),
     "LAK is left without LENGTH_CONVERSION and TIME_CONVERSION: the weir equation uses g = 9.81 in a model in feet "
     "and days, the overflow passes almost nothing and the reservoir rises above the crest in August."),
    (7, "drn_record_only", "output_extraction", dict(drain="drn_only"),
     "Toe-drain discharge read from the DRN budget record alone: with the mover active that record holds only the water "
     "that is not moved (south reach); the pumped-back water is in DRN-TO-MVR."),
]
out = {}
for n, name, typ, var, desc in TRAPS:
    a = M.solve(dict(var, allow_fail=True), ws=scratch(TID, f"traps/t{n}"))
    nf = a.pop("_nonconverged_steps")
    out[name] = save_trap(TID, n, name, typ, desc, ref, a, M.TOL,
                          note=f"time steps reported as not converged in this trap run: {nf} (the run ends with normal termination)")

EXTRA = {
    "k33_as_absolute_value": dict(liner="k33_abs"),          # K33 = 0.003 in TVK is read as a ratio -> K33 = 9e-6 ft/d
    "drn_to_mvr_record_only": dict(drain="mvr_only"),
    "start_stage_mean_floor": dict(start="mean"),
    "start_stage_of_delivered_model": dict(start="delivered"),
    "liner_from_the_start": dict(liner="from_start"),
    "no_liner": dict(liner="none"),
    "delivered_solver_and_plain_tvk": dict(ims="delivered", liner="tvk"),
}
extra = {}
for name, var in EXTRA.items():
    a = M.solve(dict(var, allow_fail=True), ws=scratch(TID, f"traps/x_{name}"))
    nf = a.pop("_nonconverged_steps")
    s = shifts(ref, a, M.TOL)
    extra[name] = {k: dict(value=v["value"], ratio=v["ratio"]) for k, v in s.items()}
    extra[name]["nonconverged_steps"] = nf
    print(f"[extra {name}] " + ", ".join(f"{k}: {v['ratio']:.2f}" for k, v in s.items()))
(REF / TID / "traps" / "extra_variants.json").write_text(json.dumps(extra, indent=1))
clean_binaries(DRAFT / "scratch" / TID / "traps")
print("smallest max shift/tol over the listed traps:", min(r["max_shift_over_tol"] for r in out.values()))
