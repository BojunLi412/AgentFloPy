"""HFL05 trap runs: re-optimise the dewatering rate with each trap made wrong."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_icelltype0_confined": dict(confined=True),
    "trap2_river_as_GHB_no_bottom": dict(riv_as_ghb=True),
    "trap3_criterion_checked_at_centre_only": dict(center_only=True),
    "trap4_riverbed_conductance_per_metre_used_per_cell": dict(cond_per_cell=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    try:
        hi = 3000.0 if kw.get("confined") else 750.0     # a confined layer never dewaters
        q = model.optimise(os.path.join(here, "ws_" + name), hi=hi, **kw)
        res = {"Q_total_gpm": q}; shift = {"Q_rel": q / ref["Q_total_gpm"] - 1}
        if q > hi - 1.0:
            res["note"] = "target not reached within 750 gpm (wells start to dewater their cells)"
    except AssertionError as e:
        res = {"Q_total_gpm": None, "note": str(e)}; shift = {"Q_rel": None}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift, flush=True)
