"""Post-process the completed XTH04 verification workspaces (verify.py runs) into verification.json.
The relaxed classic-TVD variant (dvclose 0.05 C) does not converge (outer-iteration limit cycle) and is reported."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nstp12": {"nstp": 12}, "refine2": {"refine": 2}, "upstream": {"scheme": "upstream"}}
out = {}
for nm, v in RUNS.items():
    ref = int(v.get("refine", 1))
    d = M.D0 / ref
    cells = {w: (int((M.LY - y) // d), int(x // d)) for w, (x, y) in M.WELLS.items()}
    r = M.post(HERE / "ws_verify" / nm, M.read_ops(), v, d, cells)
    out[nm] = {k: r[k] for k in M.KEYS}
base = out["base"]
for nm in RUNS:
    if nm != "base":
        out[nm]["_change"] = {k: out[nm][k] - base[k] for k in M.KEYS}
        print(nm, {k: round(out[nm]["_change"][k], 4) for k in M.KEYS})
lst = (HERE / "ws_verify" / "tvd_dv0.05" / "mfsim.lst").read_text()
out["tvd_dv0.05"] = {"status": "classic TVD with outer_dvclose 0.05 C: " + str(lst.count("did not converge")) +
                     " convergence failures, premature termination (outer-iteration limit cycle next to the injecting MAW)"}
(HERE / "verification.json").write_text(json.dumps(out, indent=1))


def energy_check(ws):
    """Heat stored in the temperature field (reported heat capacities) vs net energy delivered by the wells,
    both relative to 11.5 C, at the end of September 2029."""
    import numpy as np
    import flopy
    ops = M.read_ops()
    mw = np.genfromtxt(ws / "mwe.csv", delimiter=",", names=True)
    mq = np.genfromtxt(ws / "maw.csv", delimiter=",", names=True)
    t = mw["time"]
    dt = np.diff(np.r_[0.0, t])
    ends = np.cumsum([o["nd"] for o in ops])
    mi = np.searchsorted(ends, t - 1e-6)
    tend = float(ends[[o["month"] for o in ops].index("2029-09")])
    sel = t <= tend + 1e-6
    e_wells = 0.0
    for q, tw, which in ((mq["QW"], mw["TW"], "tw"), (mq["QC"], mw["TC"], "tc")):
        tinj = np.array([ops[i][which] if ops[i][which] is not None else M.T_AMB for i in mi])
        temp = np.where(q > 0, tinj, tw)            # injected water at the injection temperature, pumped at the well T
        e_wells += np.sum(q[sel] * (temp[sel] - M.T_AMB) * dt[sel])
    e_wells *= M.RHO_W * M.CP_W                      # J
    ucn = flopy.utils.HeadFile(str(ws / "gwe.ucn"), text="TEMPERATURE")
    T = ucn.get_data(totim=tend)
    cap = []
    for aq in M.IS_AQ:
        mat = M.SAND if aq else M.CLAY
        rho_grain = mat["rho_dry"] / (1 - mat["n"])
        cap.append(mat["n"] * M.RHO_W * M.CP_W + (1 - mat["n"]) * rho_grain * mat["cs"])
    tops = [M.TOP] + M.BOTM[:-1]
    e_field = 0.0
    for k in range(M.NL):
        e_field += np.sum((T[k] - M.T_AMB)) * M.D0 * M.D0 * (tops[k] - M.BOTM[k]) * cap[k]
    return {"energy_from_wells_J": float(e_wells), "energy_in_temperature_field_J": float(e_field),
            "relative_difference": float(abs(e_field - e_wells) / abs(e_wells)),
            "note": "relative to 11.5 C at the end of 30 Sep 2029; residual = heat carried across the CHD edges"}


if __name__ == "__main__":
    out = json.loads((HERE / "verification.json").read_text())
    out["energy_balance"] = energy_check(HERE / "ws_verify" / "base")
    print(out["energy_balance"])
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
