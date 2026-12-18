"""HPK05 verification: time-step halving, 3x grid refinement (cells 3.33 m; well/MW stay at cell centres),
MAW conductance check against the CUMULATIVE formula, and water balance of the bore."""
import json, os, sys, math
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import model
CASES = {"base": {}, "dt_half": {"dt_d": 365.25 / 24}, "grid_3x": {"refine": 3}}
def f(item):
    n, kw = item
    return n, model.run(os.path.join(here, "verify", n), **kw)
if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        out = dict(ex.map(f, CASES.items()))
    b = out["base"]
    keys = ["bore_downflow_m3_per_d", "wellbore_head_m", "conc_mw_10yr_ug_per_L"]
    ch = {n: {"bore_downflow_rel": (r[keys[0]] - b[keys[0]]) / b[keys[0]], "wellbore_head_abs": r[keys[1]] - b[keys[1]],
              "conc_rel": (r[keys[2]] - b[keys[2]]) / b[keys[2]]} for n, r in out.items()}
    # hand check of the CUMULATIVE conductances and Q = dh / (1/C1 + 1/C3)
    FT, IN = 0.3048, 0.0254
    rw, rs, r0 = 4 * IN, 7 * IN, math.sqrt(100.0 / (8 * math.pi))
    def C(K, Ks, bb):
        return 2 * math.pi * K * bb / (math.log(r0 / rw) + (K / Ks - 1) * math.log(rs / rw))
    C1, C3 = C(40 * FT, 0.1, 18.0), C(150 * FT, 150.0, 25.0)
    Qhand = (b["_h_L1"] - b["_h_L3"]) / (1 / C1 + 1 / C3)
    hw_hand = b["_h_L1"] - Qhand / C1
    res = {"results": out, "changes": ch, "hand_C1": C1, "hand_C3": C3, "hand_Q_from_cell_heads": Qhand,
           "hand_wellbore_head": hw_hand}
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
