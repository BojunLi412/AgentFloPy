"""HRD03 verification: finer grid around the gate, steady state, analytical checks of the gate keys, spread over
the plausible range of the missing half-life, choices fixed by the text.  Writes verify.json."""
import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import make_inputs
import model

HERE = Path(__file__).resolve().parent
KEYS = model.KEYS
out = {}
ref = model.run()
out["reference"] = ref


def rec(name, r):
    out[name] = {"keys": {k: r[k] for k in KEYS},
                 "rel_change": {k: (r[k] - ref[k]) / ref[k] for k in KEYS if r[k] is not None}}
    print(name, {k: (round(r[k], 4) if r[k] is not None else None) for k in KEYS},
          {k: round(v, 4) for k, v in out[name]["rel_change"].items()}, flush=True)


# 1. finer quadtree level (0.25 m cells) in the box around the gate
tmp = Path(tempfile.mkdtemp(prefix="hrd03fine_", dir=model.tmp_base()))
make_inputs.build(tmp, refine_gate=1, write_aux=False)
r = model.run(model_dir=tmp)
rec("grid_0.25m_around_gate", r)
out["grid_0.25m_around_gate"]["n_gate_cells"] = r["_n_gate_cells"]
shutil.rmtree(tmp, ignore_errors=True)
# 2. time stepping and duration (the concentration key is a steady-state value)
rec("time_steps_5d", model.run(tdis=(3650.0, 730)))
rec("duration_7300d", model.run(tdis=(7300.0, 730)))
# 3. analytical checks
lam = np.log(2.0) / model.HALF_LIFE_D
tau_pv = None
sat = ref["_gate_sat_thickness"]
pore = 4.0 * 6.0 * sat * model.PORO_GATE
tau_pv = pore / ref["gate_flow_m3_d"]
v = 4.0 / tau_pv
L = 3.75                                                  # upstream face to the centre of the MP-3 cell
ratio = float(np.exp(L / (2 * model.AL) * (1 - np.sqrt(1 + 4 * lam * model.AL / v))))
out["analytical"] = {
    "gate_pore_volume_m3": pore, "residence_pore_volume_over_flow_d": tau_pv,
    "median_particle_residence_d": ref["median_gate_residence_d"],
    "conc_ratio_1d_advection_dispersion_decay": ratio,
    "model_conc_ratio_mp3_over_inflow_face": ref["conc_mp3_ug_L"] / ref["_conc_gate_inflow_face"],
    "note": "1-D steady solution C/C0 = exp[L/(2 aL) (1 - sqrt(1 + 4 lambda aL / v))] with C0 taken in the cells "
            "just upstream of the gate; the model value is higher because C0 is itself lowered by back-dispersion "
            "into the gate and the gate flow is not uniform."}
print(out["analytical"])
# 4. missing value: spread of the keys over the plausible range of the half-life
for hl in (0.25, 0.5, 1.0, 1.5, 3.0, 6.0):
    rec(f"half_life_{hl}d", model.run(half_life_d=hl))
# 5. choices fixed by the text
rec("fixed_adv_upstream", model.run(scheme="UPSTREAM"))
rec("fixed_dsp_xt3d_off", model.run(xt3d_dsp=False))
(HERE / "verify.json").write_text(json.dumps(out, indent=1))
