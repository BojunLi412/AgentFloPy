"""Evidence model for the TVK behaviour used in HSC02 (MF6 6.8.1): K, K22 and K33 are separate TVK settings.
If the NPF file specifies K33, a TVK line "K <value>" changes only the horizontal conductivity; the vertical
conductivity keeps its old value until a line "K33 <value>" is given.

Column of 3 cells (1 m thick, 1 m2), head 1 m at the top and 0 m at the bottom. NPF: K = 1 m/d, K33 = 1e-3 m/d in the
middle cell (an aquitard). Period 2: TVK raises the middle cell to open-water values.
Prints the vertical flow through the column in both periods."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(with_k33):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=3, nrow=1, ncol=1, delr=1.0, delc=1.0, top=3.0, botm=[2.0, 1.0, 0.0])
    npf = flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=1.0, k33=[1.0, 1.0e-3, 1.0])
    rows = [[(1, 0, 0), "K", 100.0]] + ([[(1, 0, 0), "K33", 100.0]] if with_k33 else [])
    npf.tvk.initialize(filename="m.npf.tvk", perioddata={1: rows})
    flopy.mf6.ModflowGwfic(g, strt=1.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 1.0], [(2, 0, 0), 0.0]])
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cb = flopy.utils.CellBudgetFile(ws / "m.cbc")
    q = [float(cb.get_data(text="CHD", kstpkper=(0, kper))[0]["q"][0]) for kper in (0, 1)]
    cb.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q


for with_k33 in (False, True):
    q = run(with_k33)
    print(("TVK: K and K33 = 100" if with_k33 else "TVK: K = 100 only   "),
          "-> downward flow period 1: %.5f m3/d, period 2: %.5f m3/d" % (q[0], q[1]))
