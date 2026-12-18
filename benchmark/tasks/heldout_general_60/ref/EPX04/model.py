"""EPX04 reference: steady flow in a rectangular concrete channel with the MF6 CHF model (nightly build).

flopy 3.11 has no CHF classes, so all input files are written directly.
MF6 nightly: /opt/agentflopy/envs/mf6-develop/mf6
Graded: water depth in reach 15 (normal depth for a rectangular section, R = A/P).
Run: python model.py | --verify | --traps
"""
import json, os, subprocess, sys
import numpy as np
from scipy.optimize import brentq
import flopy

NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# MF6 run folders live outside the project tree (scratch); only small json results are kept in HERE
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))


def trap_out(name, res):
    d = os.path.join(HERE, "traps", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "trap_answer.json"), "w") as f:
        json.dump(res, f, indent=1)

NREACH, DX = 30, 100.0
W, WALL = 4.0, 3.0          # m
N_MAN = 0.016               # s m^-1/3
SLOPE = 0.0009
QIN = 6.5                   # m3/s
Z_UP = 120.0                # channel invert at the upstream end (x = 0)


def write(ws, name, txt):
    with open(os.path.join(ws, name), "w") as f:
        f.write(txt)


def build_run(ws, nreach=NREACH, use_cxs=True, tunit="seconds"):
    os.makedirs(ws, exist_ok=True)
    dx = NREACH * DX / nreach
    tconv = {"seconds": 1.0, "days": 86400.0}[tunit]
    xc = (np.arange(nreach) + 0.5) * dx
    bot = Z_UP - SLOPE * xc
    write(ws, "mfsim.nam", """BEGIN options
END options
BEGIN timing
  TDIS6 sim.tdis
END timing
BEGIN models
  CHF6 chf.nam chf
END models
BEGIN exchanges
END exchanges
BEGIN solutiongroup 1
  IMS6 sim.ims chf
END solutiongroup
""")
    write(ws, "sim.tdis", f"""BEGIN options
  TIME_UNITS {tunit}
END options
BEGIN dimensions
  NPER 1
END dimensions
BEGIN perioddata
  1.0 1 1.0
END perioddata
""")
    write(ws, "sim.ims", """BEGIN options
END options
BEGIN nonlinear
  OUTER_DVCLOSE 1e-10
  OUTER_MAXIMUM 300
  UNDER_RELAXATION dbd
  UNDER_RELAXATION_THETA 0.9
  UNDER_RELAXATION_KAPPA 0.0001
  UNDER_RELAXATION_GAMMA 0.0
END nonlinear
BEGIN linear
  INNER_MAXIMUM 100
  INNER_DVCLOSE 1e-12
  INNER_RCLOSE 1e-10
  LINEAR_ACCELERATION bicgstab
END linear
""")
    pk = ["  DISV1D6 chf.disv1d disv1d", "  DFW6 chf.dfw dfw", "  IC6 chf.ic ic"]
    if use_cxs:
        pk.append("  CXS6 chf.cxs cxs")
    pk += ["  FLW6 chf.flw flw", "  ZDG6 chf.zdg zdg", "  OC6 chf.oc oc"]
    write(ws, "chf.nam", "BEGIN options\n  SAVE_FLOWS\n  NEWTON\nEND options\nBEGIN packages\n" + "\n".join(pk) + "\nEND packages\n")
    verts = "\n".join(f"  {i + 1} {i * dx:.4f} 0.0" for i in range(nreach + 1))
    cells = "\n".join(f"  {i + 1} 0.5 2 {i + 1} {i + 2}" for i in range(nreach))
    write(ws, "chf.disv1d", f"""BEGIN options
  LENGTH_UNITS meters
END options
BEGIN dimensions
  NODES {nreach}
  NVERT {nreach + 1}
END dimensions
BEGIN griddata
  width
    CONSTANT {W}
  bottom
    INTERNAL
      {" ".join(f"{b:.6f}" for b in bot)}
END griddata
BEGIN vertices
{verts}
END vertices
BEGIN cell1d
{cells}
END cell1d
""")
    idc = 1 if use_cxs else 0
    write(ws, "chf.dfw", f"""BEGIN options
  SAVE_FLOWS
  {'TIME_CONVERSION ' + str(tconv) if tconv != 1.0 else ''}
END options
BEGIN griddata
  manningsn
    CONSTANT {N_MAN}
  idcxs
    CONSTANT {idc}
END griddata
""")
    if use_cxs:
        write(ws, "chf.cxs", f"""BEGIN options
END options
BEGIN dimensions
  NSECTIONS 1
  NPOINTS 4
END dimensions
BEGIN packagedata
  1 4
END packagedata
BEGIN crosssectiondata
  1 0.0 {WALL} 1.0
  1 0.0 0.0 1.0
  1 1.0 0.0 1.0
  1 1.0 {WALL} 1.0
END crosssectiondata
""")
    write(ws, "chf.ic", "BEGIN griddata\n  strt\n    INTERNAL\n      " + " ".join(f"{b + 1.0:.6f}" for b in bot) + "\nEND griddata\n")
    write(ws, "chf.flw", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 {QIN * tconv}\nEND period\n")
    # ZDG roughness: ZDG does not apply DFW TIME_CONVERSION (verified), so convert explicitly
    write(ws, "chf.zdg", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  {nreach} {idc} {W} {SLOPE} {N_MAN / tconv}\nEND period\n")
    write(ws, "chf.oc", "BEGIN options\n  BUDGET FILEOUT chf.bud\n  STAGE FILEOUT chf.stage\nEND options\nBEGIN period 1\n  SAVE BUDGET ALL\n  SAVE STAGE ALL\nEND period\n")
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout, r.stdout[-800:]
    st = flopy.utils.HeadFile(os.path.join(ws, "chf.stage"), text="STAGE").get_data().ravel()
    depth = st - bot
    # reach containing x = 1450 m (reach 15 of 30)
    i15 = int(1450.0 // dx)
    return {"depth_reach15_m": float(depth[i15]), "depth_min": float(depth.min()), "depth_max": float(depth.max())}


def normal_depth(wide=False):
    f = lambda h: (W * h) * (h if wide else W * h / (W + 2 * h)) ** (2 / 3) / N_MAN * SLOPE ** 0.5 - QIN
    return brentq(f, 1e-4, 10.0)


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"normal_depth_rect": normal_depth(), "normal_depth_wide": normal_depth(True)}
        out["primary_30"] = build_run(os.path.join(WORK, "primary"))
        out["refined_120"] = build_run(os.path.join(WORK, "n120"), nreach=120)
        out["days_units_with_conversion"] = build_run(os.path.join(WORK, "days"), tunit="days")
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        ws = os.path.join(WORK, "traps", "no_cxs_hydraulically_wide")
        r = build_run(ws, use_cxs=False)
        trap_out(os.path.basename(ws), r); print(r)
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r, normal_depth(), normal_depth(True))
        json.dump({"depth_reach15_m": r["depth_reach15_m"]}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
