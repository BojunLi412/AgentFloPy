"""HRD02 verification: uniqueness of the search (monotone capture), refinement, alternative formulation, choices
left open by the text.  Writes verify.json."""
import json
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent
out = {}
scan = {q: model.run(q) for q in range(0, 41)}
cap = [scan[q]["captured"] for q in range(0, 41)]
out["scan_captured_by_gpm_0_to_40"] = cap
out["scan_monotone"] = all(b >= a for a, b in zip(cap[:-1], cap[1:]))
out["scan_first_full"] = next(q for q in range(0, 41) if cap[q] == 144)
out["scan_min_head_layer1_ft_at_40gpm"] = scan[40]["head_min_l1"]
out["scan_well_cell_head_ft"] = {q: round(scan[q]["head_well"], 2) for q in (0, 6, 13, 20, 40)}
# layers 2-4 are stated to stay saturated: the head in the well cell (layer 2) must stay above the layer top (86 ft)
out["scan_lowest_well_cell_head_ft_1_to_40gpm"] = min(scan[q]["head_well"] for q in range(1, 41))
assert out["scan_lowest_well_cell_head_ft_1_to_40gpm"] > model.BOTM[0]
out["scan_fates_6gpm"] = {k: scan[6][k] for k in ("captured", "drain", "east", "other", "status_counts")}
out["scan_fates_0gpm"] = {k: scan[0][k] for k in ("captured", "drain", "east", "other", "status_counts")}
assert out["scan_monotone"]
ref = model.answers()
out["reference"] = ref
cases = {
    "grid_10ft_cells": dict(refine=2),
    "alt_prt_in_second_simulation_via_fmi": dict(separate=True),
    "open_newton_off": dict(newton=False),
    "open_recharge_as_distributed_source": dict(rch_face=False),
    "open_solver_tolerance_1e-5": dict(dvclose=1e-5),
}
for name, kw in cases.items():
    a = model.answers(**kw)
    out[name] = {**a, "change": {k: (a[k] - ref[k]) for k in model.KEYS}}
    print(name, {k: a[k] for k in model.KEYS}, out[name]["change"], flush=True)
(HERE / "verify.json").write_text(json.dumps(out, indent=1))
print("monotone", out["scan_monotone"], "first full capture at", out["scan_first_full"], cap)
