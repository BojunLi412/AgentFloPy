"""Minimal OLF evidence (MF6 develop build): CDB ignores the model length/time units (g = 9.80665 hard-wired)
and DFW LENGTH_CONVERSION is cube-rooted.

Tilted plane, 1 row x 20 cells of 5 m (16.4042 ft), slope 1 %, Manning n 0.05, steady rain 2e-5 m/s, CDB at the
downslope cell (width = cell edge).  Run to equilibrium (2 h, 30-s steps) in SI and in ft-s.
Equilibrium outflow per unit width q = rain x length = 2e-3 m2/s -> critical depth at the brink cell
(q^2/g)^(1/3) = 0.007415 m = 0.02433 ft.
Result: SI -> brink depth equals the critical depth; ft-s with CDB width = 16.4042 ft -> brink depth 1.486x too
large (g = 9.807 used as ft/s2); ft-s with CDB width x sqrt(32.174/9.80665) -> exact.  Upslope depths change by
1.486**0.6 = 1.268 when LENGTH_CONVERSION is omitted and by (3.28081/1.486)**0.2 = 1.172 when it is 1.486.
"""
import os, shutil, subprocess, json
import numpy as np
import flopy
NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
FT = 0.3048


def w(p, t):
    open(p, "w").write(t)


def case(name, lunit, lconv, wfac=1.0):
    ws = os.path.join(HERE, name)
    shutil.rmtree(ws, ignore_errors=True); os.makedirs(ws)
    fL = 1.0 if lunit == "m" else 1.0 / FT
    nc, dx, S, n, rain = 20, 5.0 * fL, 0.01, 0.05, 2e-5 * fL
    w(f"{ws}/mfsim.nam", "BEGIN timing\n  TDIS6 sim.tdis\nEND timing\nBEGIN models\n  OLF6 olf.nam olf\nEND models\nBEGIN exchanges\nEND exchanges\nBEGIN solutiongroup 1\n  IMS6 sim.ims olf\nEND solutiongroup\n")
    w(f"{ws}/sim.tdis", "BEGIN options\n  TIME_UNITS seconds\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\nBEGIN perioddata\n  7200.0 240 1.0\nEND perioddata\n")
    w(f"{ws}/sim.ims", "BEGIN nonlinear\n  OUTER_DVCLOSE 1e-7\n  OUTER_MAXIMUM 300\n  UNDER_RELAXATION dbd\nEND nonlinear\nBEGIN linear\n  INNER_MAXIMUM 100\n  INNER_DVCLOSE 1e-9\n  INNER_RCLOSE 1e-10\n  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    w(f"{ws}/olf.nam", "BEGIN packages\n  DIS2D6 olf.dis2d dis\n  DFW6 olf.dfw dfw\n  IC6 olf.ic ic\n  STO6 olf.sto sto\n  PCP6 olf.pcp pcp\n  CDB6 olf.cdb cdb\n  OC6 olf.oc oc\nEND packages\n")
    bot = [100.0 * fL - S * dx * (j + 0.5) for j in range(nc)]
    w(f"{ws}/olf.dis2d", f"BEGIN dimensions\n  NROW 1\n  NCOL {nc}\nEND dimensions\nBEGIN griddata\n  DELR\n    CONSTANT {dx}\n  DELC\n    CONSTANT {dx}\n  BOTTOM\n    INTERNAL\n      " + " ".join(f"{b:.8f}" for b in bot) + "\nEND griddata\n")
    o = f"  LENGTH_CONVERSION {lconv}\n" if lconv else ""
    w(f"{ws}/olf.dfw", f"BEGIN options\n{o}END options\nBEGIN griddata\n  MANNINGSN\n    CONSTANT {n}\nEND griddata\n")
    w(f"{ws}/olf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n      " + " ".join(f"{b:.8f}" for b in bot) + "\nEND griddata\n")
    w(f"{ws}/olf.sto", "BEGIN period 1\n  TRANSIENT\nEND period 1\n")
    w(f"{ws}/olf.pcp", f"BEGIN dimensions\n  MAXBOUND {nc}\nEND dimensions\nBEGIN period 1\n" + "".join(f"  1 {j+1} {rain}\n" for j in range(nc)) + "END period 1\n")
    w(f"{ws}/olf.cdb", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 {nc} 0 {dx * wfac}\nEND period 1\n")
    w(f"{ws}/olf.oc", "BEGIN options\n  STAGE FILEOUT olf.stage\nEND options\nBEGIN period 1\n  SAVE STAGE LAST\nEND period 1\n")
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout, r.stdout[-600:]
    st = flopy.utils.HeadFile(f"{ws}/olf.stage", text="STAGE", precision="double").get_data().ravel()
    d = (st - np.array(bot)) / fL          # back to metres
    shutil.rmtree(ws)
    return dict(brink_depth_m=round(float(d[-1]), 6), mid_slope_depth_m=round(float(d[9]), 6))


if __name__ == "__main__":
    out = dict(critical_depth_m=round(((2e-5 * 100.0) ** 2 / 9.80665) ** (1 / 3), 6))
    out["SI"] = case("si", "m", None)
    out["ft_s_LENGTH_CONVERSION_3.28081_cdb_width_cell"] = case("a", "ft", 3.28081)
    out["ft_s_LENGTH_CONVERSION_3.28081_cdb_width_x_sqrt(32.174/9.80665)"] = case("b", "ft", 3.28081, np.sqrt(32.174 / 9.80665))
    out["ft_s_LENGTH_CONVERSION_1.486_cdb_compensated"] = case("c", "ft", 1.486, np.sqrt(32.174 / 9.80665))
    out["ft_s_no_LENGTH_CONVERSION_cdb_compensated"] = case("d", "ft", None, np.sqrt(32.174 / 9.80665))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "evidence_results.json"), "w"), indent=1)
