"""HFL06 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_ANGLE1_set_to_grid_rotation_35deg": dict(angle1=35.0),
    "trap2_azimuth_55_used_as_grid_rotation": dict(azimuth_trap=True),
    "trap3_gouge_K_used_as_HYDCHR": dict(hydchr_trap=True),
    "trap4_FLOW_JA_FACE_sign_reversed": dict(fja_sign_trap=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in ref}
    shift = {"h_obs_m_abs": res["h_obs_m"] - ref["h_obs_m"], "q_fault_rel": res["q_fault_m3_per_d"] / ref["q_fault_m3_per_d"] - 1}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
