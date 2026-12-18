"""XRD05 verification: time-step and grid refinement, alternative formulations, choices left open, state checks.
Writes verify.json."""
import json
import shutil
import tempfile
from pathlib import Path

import model
import site_model as S

HERE = Path(__file__).resolve().parent
KEYS = model.KEYS
out = {}
ref = model.run()
out["reference"] = {k: (float(v) if hasattr(v, "dtype") else v) for k, v in ref.items()}


def rec(name, r, note=None):
    out[name] = {"keys": {k: (float(r[k]) if r[k] is not None else None) for k in KEYS},
                 "change": {k: (float((r[k] - ref[k]) / ref[k]) if k != "capture_fraction_ew1" else float(r[k] - ref[k]))
                            for k in KEYS if r[k] is not None}}
    if note:
        out[name]["note"] = note
    print(name, {k: (round(float(r[k]), 4) if r[k] is not None else None) for k in KEYS},
          {k: round(v, 4) for k, v in out[name]["change"].items()}, round(r["_runtime_s"], 1), flush=True)


rec("time_steps_halved", model.run(periods=[(365.0, 24), (365.0, 24), (2920.0, 192)]))
tmp = Path(tempfile.mkdtemp(prefix="xrd05fine_", dir=model.tmp_base()))
sim = S.build_flow(tmp, refine=2, well_subcells="one")
sim.write_simulation(silent=True)
r2 = model.run(model_dir=tmp, well_subcells="one")
rec("grid_10ft_cells", r2,
    "site model rebuilt with 10 ft cells (site_model.build_flow, refine=2), each well connected to one 10 ft cell "
    "per layer so that the THIEM well-to-cell relation stays valid (borehole cross-flow in the first step: "
    f"{r2['_maw_flows_first_step'][:2]} against {ref['_maw_flows_first_step'][:2]} ft3/d). The capture key is not "
    "comparable: it is defined by entry into the 20 ft cell of EW-1 on the handed-over grid, here a 10 ft cell.")
shutil.rmtree(tmp, ignore_errors=True)
tmp = Path(tempfile.mkdtemp(prefix="xrd05fine_", dir=model.tmp_base()))
sim = S.build_flow(tmp, refine=2, well_subcells="all")
sim.write_simulation(silent=True)
r3 = model.run(model_dir=tmp, well_subcells="all")
rec("grid_10ft_cells_wells_on_four_cells_NOT_EQUIVALENT", r3,
    "same, but each well connected to the four 10 ft cells of its 20 ft cell: this is a different object (the "
    f"THIEM relation is applied four times; borehole cross-flow {sum(r3['_maw_flows_first_step'][:4]):.0f} instead "
    f"of {ref['_maw_flows_first_step'][0]:.0f} ft3/d), kept only to document why it must not be used as a "
    "convergence test. Its capture count uses the same 20 ft footprint as the reference.")
shutil.rmtree(tmp, ignore_errors=True)
rec("alt_capture_with_stop_at_weak_sink", model.run(stop_rule="weak"),
    "STOP_AT_WEAK_SINK instead of a stop zone on the EW-1 cells: same capture count")
rec("open_adv_upstream", model.run(scheme="UPSTREAM"))
rec("open_dsp_xt3d_off", model.run(xt3d_off=True))
rec("mapping_atv_1ft", model.run(dsp=dict(atv=1.0)), "ATV (transverse dispersivity for vertical flow) 1 ft instead of 0.1 ft")
rec("mapping_alv_default", model.run(dsp=dict(alv=None)), "ALV not given (defaults to ALH)")
rec("mapping_alv_1ft", model.run(dsp=dict(alv=1.0)), "ALV = 1 ft: longitudinal dispersivity for vertical flow is part of the answer")
rec("stated_decay_also_on_sorbed", model.run(decay_sorbed=0.693147 / model.HALF_LIFE_D), "the text says dissolved only")
for name, kw in {"open_solver_closure_0.05ft_2000ft3d": dict(outer_dvclose=0.05, inner_dvclose=0.05, rcloserecord=2000.0, inner_maximum=30),
                 "open_solver_closure_1e-8ft": dict(outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-5)}.items():
    tmp = Path(tempfile.mkdtemp(prefix="xrd05ims_", dir=model.tmp_base()))
    sim = S.build_flow(tmp)
    ims = sim.get_package("ims")
    for a, v in kw.items():
        setattr(ims, a, v)
    sim.write_simulation(silent=True)
    rr = model.run(model_dir=tmp)
    rec(name, rr, f"handed-over model rewritten with other IMS closure criteria; largest flow budget discrepancy "
                  f"of a time step {rr['_flow_budget_discrepancy_max_pct']} %")
    shutil.rmtree(tmp, ignore_errors=True)
(HERE / "verify.json").write_text(json.dumps(out, indent=1))
