"""XRD07 verification: time-step and grid refinement, alternative formulation of the source, mass balance,
choices left open, the flow model itself (ghost nodes, comparison with a uniform fine grid).  Writes verify.json."""
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
import model
import site_model as S

HERE = Path(__file__).resolve().parent
KEYS = model.KEYS
out = {}
ref = model.run()
out["reference"] = {k: v for k, v in ref.items()}


def rec(name, r, note=None):
    out[name] = {"keys": {k: r[k] for k in KEYS}, "rel_change": {k: (r[k] - ref[k]) / ref[k] for k in KEYS},
                 "balance_residual_kg": r["_balance_residual_kg"], "runtime_s": r["_runtime_s"]}
    if note:
        out[name]["note"] = note
    print(name, {k: round(r[k], 4) for k in KEYS}, {k: round(v, 4) for k, v in out[name]["rel_change"].items()}, flush=True)


rec("time_steps_24_per_year", model.run(steps_per_year=24))
# one more quadtree level everywhere inside the nested boxes (40 m ring, 10 m cells in the fine box)
tmp = Path(tempfile.mkdtemp(prefix="xrd07fine_", dir=model.tmp_base()))
gp = S.grid(levels=(2, 3))
sim, gp, geo = S.build_flow(tmp, gp=gp)
sim.write_simulation(silent=True)
r = model.run(model_dir=tmp)
rec("grid_one_more_quadtree_level", r, f"{geo['nodes']} nodes, 10 m cells around the depot; start plume mapped from the "
    "handed-over cells; ghost nodes rebuilt with the same rule")
shutil.rmtree(tmp, ignore_errors=True)
rec("alt_source_as_mass_loading_SRC", model.run(source="src"),
    "recharge without concentration, the same mass per time entered with the SRC package")
rec("open_gnc_removed", model.run(gnc=False), "the model without its ghost-node correction")
rec("fixed_adv_upstream", model.run(scheme="UPSTREAM"))
rec("fixed_dsp_xt3d_off", model.run(xt3d_off=True))
rec("mapping_atv_0.8", model.run(dsp=dict(atv=0.8)), "ATV = transverse horizontal value")
rec("mapping_alv_default", model.run(dsp=dict(alv=None)))
rec("open_transport_solver_rclose_1e-11", model.run(gwt_rclose=1e-11))
rec("open_node_numbers_taken_from_0", model.run(node_base=0),
    "start plume shifted by one node (file numbers used as 0-based indices): below tolerance on three keys, "
    "5 % on the time key; listed only as part of the numbering trap")
out["mass_balance_reference_kg"] = {k: ref[k] for k in ("_mass_start_kg", "_leachate_in_kg", "_river_out_kg", "_chd_out_kg",
                                                         "mass_degraded_kg", "_mass_end_kg", "_balance_residual_kg")}
out["expected_leachate_kg"] = S.RCH * 2400.0 * (2000.0 * 3 + 200.0 * 27) * S.YEAR_S * 1e-6
(HERE / "verify.json").write_text(json.dumps(out, indent=1))
print(out["mass_balance_reference_kg"], out["expected_leachate_kg"])
