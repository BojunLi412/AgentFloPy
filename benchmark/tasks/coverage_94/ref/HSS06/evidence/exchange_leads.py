"""Small experiments on the GWF-GWF exchange of MF6 6.8.1 (leads of NOTES.md section 3), results in exchange_leads.txt.

A  IHC of a vertically refined connection. A parent strip (one 10 m layer) meets a child strip with two 5 m layers.
   Exact flow for a uniform K: 33.333. IHC = 2 reproduces it; IHC = 1 uses the mean of the two cell thicknesses per
   connection and overstates the interface conductance.
B  Overlap. The parent cell that the child replaces is left active: MF6 terminates normally, no warning, and the
   strip carries water twice.
C  GNC together with XT3D on the exchange.
D  NEWTON: models with NEWTON in their name files, exchange without the NEWTON option (and the reverse).
E  CELL_AVERAGING of the exchange is its own option (models LOGARITHMIC, exchange default)."""
import sys, subprocess
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

OUT = [__doc__, ""]


def run(ws):
    p = subprocess.run([str(C.MF6)], cwd=str(ws), capture_output=True, text=True)
    return ("Normal termination" in p.stdout), p.stdout


def strip(tag, ihc=2, parent_overlap=False, xt3d=False, gnc=False, newton_models=False, newton_exg=False, icelltype=0,
          avg_models=None, kc=1.0, hl=10.0, hr=0.0):
    ws = C.scratch("HSS06", "ev_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, outer_maximum=200, linear_acceleration="BICGSTAB")
    opt = {"newtonoptions": "NEWTON"} if newton_models else {}
    # parent: 1 layer, 3 rows, 4 columns; column 3-4 region of the middle row is where the child sits (cols 3..4)
    gp = flopy.mf6.ModflowGwf(sim, modelname="p", save_flows=True, **opt)
    idom = np.ones((1, 1, 4), dtype=int)
    if not parent_overlap:
        idom[0, 0, 2:] = 0
    flopy.mf6.ModflowGwfdis(gp, nlay=1, nrow=1, ncol=4, delr=10.0, delc=10.0, top=10.0, botm=0.0, idomain=idom)
    kw = {"alternative_cell_averaging": avg_models} if avg_models else {}
    flopy.mf6.ModflowGwfnpf(gp, icelltype=icelltype, k=1.0, **kw)
    flopy.mf6.ModflowGwfic(gp, strt=9.0)
    chdp = [[(0, 0, 0), hl]] + ([[(0, 0, 3), hr]] if parent_overlap else [])
    flopy.mf6.ModflowGwfchd(gp, stress_period_data=chdp)
    flopy.mf6.ModflowGwfoc(gp, budget_filerecord="p.cbc", saverecord=[("BUDGET", "ALL")])
    gc = flopy.mf6.ModflowGwf(sim, modelname="c", save_flows=True, **opt)
    flopy.mf6.ModflowGwfdis(gc, nlay=2, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=[5.0, 0.0], xorigin=20.0)
    flopy.mf6.ModflowGwfnpf(gc, icelltype=icelltype, k=kc, **kw)
    flopy.mf6.ModflowGwfic(gc, strt=9.0)
    flopy.mf6.ModflowGwfchd(gc, stress_period_data=[[(0, 0, 1), hr], [(1, 0, 1), hr]])
    flopy.mf6.ModflowGwfoc(gc, budget_filerecord="c.cbc", saverecord=[("BUDGET", "ALL")])
    exd = [[(0, 0, 1), (0, 0, 0), ihc, 5.0, 5.0, 10.0, 0.0, 10.0], [(0, 0, 1), (1, 0, 0), ihc, 5.0, 5.0, 10.0, 0.0, 10.0]]
    kwx = {}
    if gnc:
        kwx["gnc_filerecord"] = "ev.gnc"
    ex = flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="p", exgmnameb="c", nexg=2, exchangedata=exd,
                                 auxiliary=["ANGLDEGX", "CDIST"], xt3d=xt3d, newton=newton_exg, **kwx)
    if gnc:
        flopy.mf6.ModflowGwfgnc(ex, numgnc=2, numalphaj=1, filename="ev.gnc",
                                gncdata=[[(0, 0, 1), (0, 0, 0), (0, 0, 0), 0.1], [(0, 0, 1), (1, 0, 0), (0, 0, 0), 0.1]])
    sim.write_simulation(silent=True)
    ok, txt = run(ws)
    q = None
    if ok:
        cb = flopy.utils.CellBudgetFile(str(ws / "p.cbc"), precision="double")
        q = float(sum(x for x in cb.get_data(text="CHD")[0]["q"] if x > 0))
    err = " | ".join(l.strip() for l in txt.splitlines() if l.strip() and ("ERROR" in l.upper() or "XT3D" in l or "GNC" in l or "ewton" in l))[:400]
    C.clean_binaries(ws)
    return ok, q, err


ok, q2, _ = strip("ihc2", ihc=2)
ok, q1, _ = strip("ihc1", ihc=1)
OUT.append(f"A  inflow at the parent CHD: IHC=2 -> {q2:.4f} (exact 33.3333);  IHC=1 -> {q1:.4f}  (+{100 * (q1 / q2 - 1):.1f} %)")
ok, qo, err = strip("overlap", parent_overlap=True)
OUT.append(f"B  parent cells under the child left active: normal termination = {ok}; inflow {qo:.4f} instead of {q2:.4f}; messages: '{err}'")
ok, q, err = strip("gnc_xt3d", gnc=True, xt3d=True)
OUT.append(f"C  GNC + XT3D on the exchange: normal termination = {ok}; q = {q}; messages: '{err}'")
ok, q, err = strip("gnc_only", gnc=True)
OUT.append(f"C' GNC without XT3D: normal termination = {ok}; q = {q}")
r = {}
for tag, nm, nx in (("nn", True, True), ("n0", True, False), ("0n", False, True), ("00", False, False)):
    ok, q, err = strip("newton_" + tag, icelltype=1, newton_models=nm, newton_exg=nx, hl=9.0, hr=6.0)
    r[tag] = (ok, q, err)
    OUT.append(f"D  unconfined strip (heads 9 -> 6 m, cell top 10): NEWTON in models = {nm}, in exchange = {nx}: "
               f"normal termination = {ok}; inflow = {q if q is None else round(q, 4)}; messages: '{err}'")
ok, qa, _ = strip("avg_log", avg_models="LOGARITHMIC", kc=0.1)
ok, qb, _ = strip("avg_def", kc=0.1)
OUT.append(f"E  child K = 0.1, parent K = 1: models with CELL_AVERAGING LOGARITHMIC -> {qa:.4f}; models with the default -> {qb:.4f} "
           f"(equal: the exchange keeps its own default, harmonic; the interface is the only K contrast)")
txt = "\n".join(OUT)
print(txt)
(Path(__file__).resolve().parent / "exchange_leads.txt").write_text(txt + "\n")
