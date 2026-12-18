"""Minimal evidence for the mf6_behavior trap of HSS06 (MF6 6.8.1).

Two one-layer strips, A (4 cells) and B (4 cells), joined end to end by a GWF-GWF exchange. A has a fixed head of
10 m in its first cell; B has a fixed head of 0 m in its FIRST cell, i.e. in the cell at the exchange. All water
that reaches B's fixed-head cell arrives through the exchange. Analytical flow: K * area * dh / L = 1*100*10/40 = 25.

Result: the CHD term of model B (listing budget and the CHD record of the budget file) is 0; the 25 m3/d appear
only as FLOW-JA-FACE / FLOW-JA-FACE-CHD of the exchange. A CHD budget therefore misses whatever a constant-head
cell exchanges with another model."""
import sys
from pathlib import Path
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

ws = C.scratch("HSS06", "ev_chd")
sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(C.MF6))
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11)
for name, chd in (("a", [[(0, 0, 0), 10.0]]), ("b", [[(0, 0, 0), 0.0]])):
    g = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=4, delr=10.0, delc=10.0, top=10.0, botm=0.0,
                            xorigin=0.0 if name == "a" else 40.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(g, budget_filerecord=f"{name}.cbc", head_filerecord=f"{name}.hds",
                           saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")], printrecord=[("BUDGET", "ALL")])
flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="a", exgmnameb="b", nexg=1,
                        exchangedata=[[(0, 0, 3), (0, 0, 0), 1, 5.0, 5.0, 10.0]], save_flows=True)
sim.write_simulation(silent=True)
C.run_mf6(ws)
lines = [__doc__, ""]
for name in ("a", "b"):
    cbc = flopy.utils.CellBudgetFile(str(ws / f"{name}.cbc"), precision="double")
    chd = cbc.get_data(text="CHD")[0]
    exg = [r for r in cbc.get_data(text="FLOW-JA-FACE") if hasattr(r, "dtype") and r.dtype.names and "node2" in r.dtype.names][0]
    lines.append(f"model {name}: CHD record q = {[round(float(q), 6) for q in chd['q']]}; exchange record q = {[round(float(q), 6) for q in exg['q']]}")
    lst = (ws / f"{name}.lst").read_text()
    k = lst.index("VOLUME BUDGET FOR ENTIRE MODEL")
    tab = [l for l in lst[k:k + 2500].splitlines() if any(t in l for t in ("CHD =", "FLOW-JA-FACE", "IN:", "OUT:"))]
    lines += ["  listing budget of model " + name + ":"] + ["    " + " ".join(l.split()) for l in tab]
qb = float(flopy.utils.CellBudgetFile(str(ws / "b.cbc"), precision="double").get_data(text="CHD")[0]["q"][0])
assert abs(qb) < 1e-9
txt = "\n".join(lines)
print(txt)
(Path(__file__).resolve().parent / "chd_exchange_budget.txt").write_text(txt + "\n")
C.clean_binaries(ws)
