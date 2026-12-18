"""Minimal evidence models (MF6 develop build) for the CHF unit-conversion behaviours.

Straight rectangular channel, 10 reaches x 1000 m (= 3280.84 ft), width 20 m, bed slope 5e-4, n = 0.035,
inflow 50 m3/s at reach 1, ZDG (normal depth) or CDB (critical depth) at reach 10.  Built in feet and seconds.
Analytic: normal depth (wide channel, R = d) = 7.4385 ft; critical depth = (q^2/g)^(1/3) = 2.8234 ft.

Findings (run this script to reproduce):
  a) DFW LENGTH_CONVERSION 3.28081, ZDG rough = n            -> outlet depth 9.434 ft (+27 %): ZDG ignores the DFW conversion
  b) same, ZDG rough = n / 3.28081**(1/3)                       -> 7.4387 ft everywhere (exact)
  c) LENGTH_CONVERSION 1.486 (US Manning constant), ZDG as b)   -> upstream depth 8.70 ft (+17 %): MF6 cube-roots LENGTH_CONVERSION
  d) no LENGTH/TIME_CONVERSION (LENGTH_UNITS feet only)         -> 9.434 ft everywhere (+27 %): units are not taken from DISV1D/TDIS
  e) CDB outlet, LENGTH_CONVERSION 3.28081                      -> outlet depth 4.195 ft instead of 2.823 ft: CDB uses g = 9.81 regardless
"""
import os, shutil, subprocess, json
import numpy as np
import flopy

NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
FT = 3.28084


def w(p, t):
    open(p, "w").write(t)


def case(name, lconv, tconv, zrough, outlet="zdg"):
    ws = os.path.join(HERE, name)
    if os.path.exists(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    nr = 10; L = 1000.0 * FT; W = 20.0 * FT; S = 5e-4; n = 0.035; Q = 50.0 * FT ** 3
    w(f"{ws}/mfsim.nam", "BEGIN options\nEND options\nBEGIN timing\n  TDIS6 sim.tdis\nEND timing\nBEGIN models\n  CHF6 chf.nam chan\nEND models\nBEGIN exchanges\nEND exchanges\nBEGIN solutiongroup 1\n  IMS6 sim.ims chan\nEND solutiongroup\n")
    w(f"{ws}/sim.tdis", "BEGIN options\n  TIME_UNITS seconds\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\nBEGIN perioddata\n  86400.0 1 1.0\nEND perioddata\n")
    w(f"{ws}/sim.ims", "BEGIN nonlinear\n  OUTER_DVCLOSE 1e-8\n  OUTER_MAXIMUM 300\n  UNDER_RELAXATION dbd\nEND nonlinear\nBEGIN linear\n  INNER_MAXIMUM 100\n  INNER_DVCLOSE 1e-10\n  INNER_RCLOSE 1e-4\n  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    bpk = "  ZDG6 chf.zdg zdg" if outlet == "zdg" else "  CDB6 chf.cdb cdb"
    w(f"{ws}/chf.nam", "BEGIN packages\n  DISV1D6 chf.disv1d disv1d\n  DFW6 chf.dfw dfw\n  IC6 chf.ic ic\n  FLW6 chf.flw flw\n" + bpk + "\n  OC6 chf.oc oc\nEND packages\n")
    bots = [100.0 - S * L * (i + 0.5) for i in range(nr)]
    s = "BEGIN options\n  LENGTH_UNITS feet\nEND options\nBEGIN dimensions\n  NODES 10\n  NVERT 11\nEND dimensions\n"
    s += f"BEGIN griddata\n  WIDTH\n    CONSTANT {W}\n  BOTTOM\n    INTERNAL\n      " + " ".join(f"{b:.6f}" for b in bots) + "\nEND griddata\n"
    s += "BEGIN vertices\n" + "".join(f"  {i+1} {i*L:.4f} 0.0\n" for i in range(nr + 1)) + "END vertices\n"
    s += "BEGIN cell1d\n" + "".join(f"  {i+1} 0.5 2 {i+1} {i+2}\n" for i in range(nr)) + "END cell1d\n"
    w(f"{ws}/chf.disv1d", s)
    o = ""
    if lconv: o += f"  LENGTH_CONVERSION {lconv}\n"
    if tconv: o += f"  TIME_CONVERSION {tconv}\n"
    w(f"{ws}/chf.dfw", f"BEGIN options\n{o}END options\nBEGIN griddata\n  MANNINGSN\n    CONSTANT {n}\n  IDCXS\n    CONSTANT 0\nEND griddata\n")
    w(f"{ws}/chf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n      " + " ".join(f"{b+6:.6f}" for b in bots) + "\nEND griddata\n")
    w(f"{ws}/chf.flw", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 {Q}\nEND period 1\n")
    if outlet == "zdg":
        w(f"{ws}/chf.zdg", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  10 0 {W} {S} {zrough}\nEND period 1\n")
    else:
        w(f"{ws}/chf.cdb", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  10 0 {W}\nEND period 1\n")
    w(f"{ws}/chf.oc", "BEGIN options\n  STAGE FILEOUT chf.stage\nEND options\nBEGIN period 1\n  SAVE STAGE ALL\nEND period 1\n")
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout, r.stdout[-800:]
    st = flopy.utils.HeadFile(f"{ws}/chf.stage", text="STAGE", precision="double").get_data().ravel()
    d = st - np.array(bots)
    return dict(depth_reach1_ft=round(float(d[0]), 4), depth_reach5_ft=round(float(d[4]), 4), depth_outlet_ft=round(float(d[9]), 4))


if __name__ == "__main__":
    n = 0.035
    out = {}
    out["analytic_normal_depth_ft"] = round((50 * FT ** 3 * n / (3.28081 ** (1 / 3) * 20 * FT * 5e-4 ** 0.5)) ** 0.6, 4)
    out["analytic_critical_depth_ft"] = round(((50 * FT ** 3 / (20 * FT)) ** 2 / 32.174) ** (1 / 3), 4)
    out["a_LENGTH_CONVERSION_3.28081__ZDG_rough_n"] = case("a", 3.28081, None, n)
    out["b_LENGTH_CONVERSION_3.28081__ZDG_rough_n_over_1.48614"] = case("b", 3.28081, None, n / 3.28081 ** (1 / 3))
    out["c_LENGTH_CONVERSION_1.486__ZDG_compensated"] = case("c", 1.486, None, n / 3.28081 ** (1 / 3))
    out["d_no_conversion_options"] = case("d", None, None, n)
    out["e_CDB_LENGTH_CONVERSION_3.28081"] = case("e", 3.28081, None, None, outlet="cdb")
    for k in "abcde":
        shutil.rmtree(os.path.join(HERE, k), ignore_errors=True)
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "evidence_results.json"), "w"), indent=1)
