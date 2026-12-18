"""HFL02 trap runs: re-calibrate the gouge K with each trap made wrong."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_gouge_K_used_as_HYDCHR": dict(hydchr_trap=True),
    "trap2_barrier_along_whole_column_line": dict(full_length=True),
    "trap3_static_period_not_steady_state": dict(sp1_transient=True),
    "trap4_storativity_used_as_Ss": dict(ss_trap=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    try:
        kf = model.calibrate(os.path.join(here, "ws_" + name), **kw)
        res = {"K_gouge_m_per_d": kf}; shift = {"K_rel": kf / ref["K_gouge_m_per_d"] - 1}
    except AssertionError as e:
        res = {"K_gouge_m_per_d": None, "note": str(e)}; shift = {"K_rel": None}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
