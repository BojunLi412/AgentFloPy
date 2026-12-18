"""Minimal evidence (MF6 develop build libmf6 via xmipy): the CHF FLW inflow lives in the 'Q' array; writing the
legacy 'BOUND' array is silently ignored.  A change to Q persists in later steps (no PERIOD block, no time series).
Also: modflowapi cannot load a CHF model (get_grid_type fails for DISV1D), so raw xmipy is needed.
Straight 10-reach SI channel (1000 m reaches, 20 m wide, slope 5e-4, n 0.035), FLW 50 m3/s, ZDG outlet,
transient (STO), 4 steps of 6 h; the API writes 80 m3/s in step 2 only."""
import os, shutil, json, subprocess
import numpy as np
import flopy
from xmipy import XmiWrapper
LIB = "/opt/agentflopy/envs/mf6-develop/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))


def w(p, t):
    open(p, "w").write(t)


def build(ws):
    shutil.rmtree(ws, ignore_errors=True); os.makedirs(ws)
    w(f"{ws}/mfsim.nam", "BEGIN timing\n  TDIS6 sim.tdis\nEND timing\nBEGIN models\n  CHF6 chf.nam chan\nEND models\nBEGIN exchanges\nEND exchanges\nBEGIN solutiongroup 1\n  IMS6 sim.ims chan\nEND solutiongroup\n")
    w(f"{ws}/sim.tdis", "BEGIN options\n  TIME_UNITS seconds\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\nBEGIN perioddata\n  86400.0 4 1.0\nEND perioddata\n")
    w(f"{ws}/sim.ims", "BEGIN nonlinear\n  OUTER_DVCLOSE 1e-7\n  OUTER_MAXIMUM 300\n  UNDER_RELAXATION dbd\nEND nonlinear\nBEGIN linear\n  INNER_MAXIMUM 100\n  INNER_DVCLOSE 1e-9\n  INNER_RCLOSE 1e-6\n  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    w(f"{ws}/chf.nam", "BEGIN options\n  SAVE_FLOWS\nEND options\nBEGIN packages\n  DISV1D6 chf.disv1d disv1d\n  DFW6 chf.dfw dfw\n  IC6 chf.ic ic\n  STO6 chf.sto sto\n  FLW6 chf.flw inflow\n  ZDG6 chf.zdg zdg\n  OC6 chf.oc oc\nEND packages\n")
    bots = [100.0 - 0.5 * (i + 0.5) for i in range(10)]
    s = "BEGIN dimensions\n  NODES 10\n  NVERT 11\nEND dimensions\nBEGIN griddata\n  WIDTH\n    CONSTANT 20.0\n  BOTTOM\n    INTERNAL\n      " + " ".join(f"{b:.4f}" for b in bots) + "\nEND griddata\n"
    s += "BEGIN vertices\n" + "".join(f"  {i+1} {i*1000.0} 0.0\n" for i in range(11)) + "END vertices\nBEGIN cell1d\n" + "".join(f"  {i+1} 0.5 2 {i+1} {i+2}\n" for i in range(10)) + "END cell1d\n"
    w(f"{ws}/chf.disv1d", s)
    w(f"{ws}/chf.dfw", "BEGIN griddata\n  MANNINGSN\n    CONSTANT 0.035\nEND griddata\n")
    w(f"{ws}/chf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n      " + " ".join(f"{b + 2.2673:.4f}" for b in bots) + "\nEND griddata\n")
    w(f"{ws}/chf.sto", "BEGIN period 1\n  TRANSIENT\nEND period 1\n")
    w(f"{ws}/chf.flw", "BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 50.0\nEND period 1\n")
    w(f"{ws}/chf.zdg", "BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  10 0 20.0 0.0005 0.035\nEND period 1\n")
    w(f"{ws}/chf.oc", "BEGIN options\n  BUDGET FILEOUT chf.bud\nEND options\nBEGIN period 1\n  SAVE BUDGET ALL\nEND period 1\n")


def run(ws, var):
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory="."); mf6.initialize()
    k = 0
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step()); mf6.prepare_solve(1)
        if var and k == 1:
            mf6.get_value_ptr(f"CHAN/INFLOW/{var}").ravel()[0] = 80.0
        for _ in range(300):
            if mf6.solve(1): break
        mf6.finalize_solve(1); mf6.finalize_time_step(); k += 1
    mf6.finalize(); os.chdir(cwd)
    cbc = flopy.utils.CellBudgetFile(f"{ws}/chf.bud", precision="double")
    return [round(float(r["q"].sum()), 3) for r in cbc.get_data(text="FLW")]


if __name__ == "__main__":
    out = {}
    for var in [None, "BOUND", "Q"]:
        ws = os.path.join(HERE, "runs", str(var))
        build(ws)
        out[f"write_{var}_80_in_step2_FLW_per_step_m3s"] = run(ws, var)
    try:
        import modflowapi
        ws = os.path.join(HERE, "runs", "mfapi"); build(ws)
        modflowapi.run_simulation(LIB, ws, lambda sim, step: None)
        out["modflowapi_on_CHF"] = "ran"
    except Exception as e:
        out["modflowapi_on_CHF"] = "fails: " + str(e)[-160:]
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "evidence_results.json"), "w"), indent=1)
    shutil.rmtree(os.path.join(HERE, "runs"), ignore_errors=True)
