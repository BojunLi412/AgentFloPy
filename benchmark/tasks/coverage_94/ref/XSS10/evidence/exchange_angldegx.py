"""Evidence for the exchange trap of XSS10 (MF6 6.8.1, exg-gwfgwf.f90, calc_cond_sat / condcalc).

For a horizontal connection the GWF-GWF exchange starts from K11 of the two cells and asks the NPF packages for the
conductivity in the direction of the connection only through the auxiliary column ANGLDEGX.  When a model has K22,
MF6 refuses to run without that column, but it cannot check the values: a column of zeros (every connection 'in the
x direction') is accepted and joins the models with K11, also across faces where K22 applies.
(flopy: Lgr.get_exchange_data(angldegx=True) writes the right angles; the default is without the column.)

Minimal model: two models of 1 layer, 2 rows, 1 column (10 m cubes), 'north' above 'south', one exchange across
their common face.  K = 1e-5 m/s, K22 = 0.3 K (K22OVERK) in both; heads 10 m and 0 m fixed at the two ends, so the
flow runs in the y direction: by hand Q = K22 * A * dh / L = 3e-6 * 100 * 10 / 30 = 1.0e-4 m3/s.
Run:  python exchange_angldegx.py   -> prints and writes exchange_angldegx.txt
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, clean_binaries

K, R22 = 1.0e-5, 0.3


def run(name, angle):
    ws = scratch("XSS10", "ev_" + name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=1, perioddata=[(1.0, 1, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11)
    ms = []
    for nm, y0 in (("north", 20.0), ("south", 0.0)):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=nm)
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=2, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0, yorigin=y0)
        flopy.mf6.ModflowGwfic(gwf, strt=5.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k22overk=True, k22=R22)
        flopy.mf6.ModflowGwfoc(gwf)
        ms.append(gwf)
    flopy.mf6.ModflowGwfchd(ms[0], stress_period_data=[((0, 0, 0), 10.0)], observations={"q.csv": [("q", "chd", (0, 0, 0))]})
    flopy.mf6.ModflowGwfchd(ms[1], stress_period_data=[((0, 1, 0), 0.0)])
    sim.register_ims_package(ims, ["north", "south"])
    row = [(0, 1, 0), (0, 0, 0), 1, 5.0, 5.0, 10.0]
    kw = {}
    if angle is not None:
        row += [angle]
        kw["auxiliary"] = ["ANGLDEGX"]
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="north", exgmnameb="south", nexg=1,
                            exchangedata=[row], **kw)
    sim.write_simulation(silent=True)
    p = subprocess.run([str(MF6)], cwd=str(ws), capture_output=True, text=True)
    if "Normal termination" not in p.stdout:
        msg = " ".join(p.stdout[p.stdout.find("ERROR REPORT"):].split())[:220]
        clean_binaries(ws)
        return None, msg
    q = float(np.genfromtxt(ws / "q.csv", delimiter=",", names=True)["Q"])
    clean_binaries(ws)
    return q, ""


hand = R22 * K * 100.0 * 10.0 / 30.0
hand_k11 = 100.0 * 10.0 / (20.0 / (R22 * K) + 10.0 / K)          # the 10 m exchange link with K11, the rest with K22
(q0, m0), (qz, _), (qr, _) = run("exg_none", None), run("exg_zero", 0.0), run("exg_right", 270.0)
txt = (f"hand, K22 on the whole path                   : Q = {hand:.4e} m3/s\n"
       f"hand, K11 on the exchange link, K22 elsewhere : Q = {hand_k11:.4e} m3/s\n"
       f"MF6, exchange without ANGLDEGX                : {'run stops: ' + m0 if q0 is None else q0}\n"
       f"MF6, ANGLDEGX = 0 (zeros)                     : Q = {qz:.4e} m3/s\n"
       f"MF6, ANGLDEGX = 270 (the true direction)      : Q = {qr:.4e} m3/s\n"
       "-> with a column of zeros the exchange conductance is built from K11 although the connection runs north-south;\n"
       "   the run ends normally and no warning is written.\n")
print(txt)
Path(__file__).with_suffix(".txt").write_text(txt)
