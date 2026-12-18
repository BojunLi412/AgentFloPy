"""HFL01 trap runs: re-calibrate K with each trap made wrong."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_icelltype0_confined": dict(confined=True),
    "trap2_river_as_GHB_no_bottom": dict(riv_as_ghb=True),
    "trap3_extinction_depth_6ft_used_as_6m": dict(ext_ft_as_m=True),
    "trap4_mountain_front_flux_per_cell_not_per_length": dict(mf_per_cell=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    try:
        K = model.calibrate(os.path.join(here, "ws_" + name), lo=2.5, hi=100.0, **kw)
        res = {"K_m_per_d": K}
        shift = {"K_rel": K / ref["K_m_per_d"] - 1}
    except AssertionError as e:
        res = {"K_m_per_d": None, "note": f"no K in [2.5, 100] m/d reproduces the observed head: {e}"}
        shift = {"K_rel": None}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
