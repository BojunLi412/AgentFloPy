"""Evidence for the mf6_behavior trap of XSC05 (MF6 6.8.1): the weir (and Manning) outlet of the LAK package is
evaluated with g = 9.80665 m/s2 unless LENGTH_CONVERSION and TIME_CONVERSION are given. In a model in feet and days the
defaults (1.0, 1.0) make the weir pass far too little water and the lake stands much too high.

One lake on one cell (bed 90 ft), inflow 1 cfs = 86,400 ft3/d, no seepage (bed leakance 0), weir crest 100.0 ft, width
8 ft. Steady stage by hand with Q = (2/3) 0.61 w h sqrt(2 g h), g = 32.174 ft/s2: h = (1 / 26.10)^(2/3) = 0.114 ft."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(conv):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(3650.0, 200, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200)
    g = flopy.mf6.ModflowGwf(sim, modelname="m", newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, length_units="feet", nlay=1, nrow=1, ncol=3, delr=500.0, delc=500.0, top=90.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=10.0)
    flopy.mf6.ModflowGwfic(g, strt=80.0)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.1, ss=1e-6, transient={0: True})
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 80.0]])
    kw = dict(length_conversion=3.28081, time_conversion=86400.0) if conv else {}
    flopy.mf6.ModflowGwflak(g, nlakes=1, noutlets=1, packagedata=[[0, 100.5, 1]],
                            connectiondata=[[0, 0, (0, 0, 1), "VERTICAL", 0.0, 0.0, 0.0, 0.0, 0.0]],
                            outlets=[[0, 0, -1, "WEIR", 100.0, 8.0, 0.0, 0.0]], perioddata={0: [[0, "inflow", 86400.0]]},
                            stage_filerecord="m.stg", **kw)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])   # the stage file follows SAVE HEAD
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    sf = flopy.utils.HeadFile(ws / "m.stg", text="STAGE")
    st = float(sf.get_alldata()[-1, 0, 0, 0]); sf.close()
    shutil.rmtree(ws, ignore_errors=True)
    return ok, st


for conv in (True, False):
    ok, st = run(conv)
    print(("LENGTH_CONVERSION 3.28081, TIME_CONVERSION 86400" if conv else "conversions left at the defaults (1.0, 1.0)      "),
          "| normal termination:", ok, "| lake stage after 10 years: %.3f ft (crest 100.0 ft)" % st)
