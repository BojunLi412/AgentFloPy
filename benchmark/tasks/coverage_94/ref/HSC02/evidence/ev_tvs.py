"""Evidence model for the TVS behaviour of MF6 6.8.1 used in HSC02.

Closed box of 5 cells (no boundaries), unconfined, head 8 m above the bottom, Sy 0.2, 3 stress periods, all transient.
TVS sets Sy = 1.0 in the middle cell at the start of period 2. In period 3 a well removes 100 m3.

(1) Storage-change integration (the default): when Sy rises, the extra storage of the cell at the old head,
    (1.0 - 0.2) * 8 m * 100 m2 = 640 m3, is taken from the box: all heads fall and the drainable water is conserved.
    With DISABLE_STORAGE_CHANGE_INTEGRATION the heads stay at 8 m (640 m3 of water appear from nowhere).
(2) MF6 6.8.1 reads the TVS period data only in stress periods for which the STO file itself has a PERIOD block
    (gwf-sto.f90, sto_rp: "if (this%iper /= kper) return" stands before "call this%tvs%rp()"). If the STO file has
    only "BEGIN period 1 / TRANSIENT", a TVS change in period 2 is ignored without any message: heads, storage and
    the later drawdown are those of Sy = 0.2. Repeating TRANSIENT in the STO block of the period of the change makes
    TVS work.
"""
import shutil, tempfile
from pathlib import Path
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(sto_blocks, disable=False):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(10.0, 1, 1.0), (1000.0, 4, 1.0), (1000.0, 4, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-7, "strict"], outer_maximum=200,
                         linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=5, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=100.0)
    flopy.mf6.ModflowGwfic(g, strt=8.0)
    sto = flopy.mf6.ModflowGwfsto(g, iconvert=1, ss=0.0, sy=0.2, transient={k: True for k in sto_blocks})
    sto.tvs.initialize(filename="m.sto.tvs", perioddata={1: [[(0, 0, 2), "SY", 1.0]]},
                       disable_storage_change_integration=disable)
    flopy.mf6.ModflowGwfwel(g, stress_period_data={2: [[(0, 0, 0), -0.1]]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hf = flopy.utils.HeadFile(ws / "m.hds")
    h = hf.get_alldata()[:, 0, 0, :]
    hf.close()
    shutil.rmtree(ws, ignore_errors=True)
    return h


for label, blocks, disable in [("STO blocks in periods 1 and 2, integration on (default)", (0, 1), False),
                               ("STO blocks in periods 1 and 2, DISABLE_STORAGE_CHANGE_INTEGRATION", (0, 1), True),
                               ("STO block in period 1 only (TVS change of period 2 is ignored)", (0,), False)]:
    h = run(blocks, disable)
    print(label)
    print("   mean head: end of period 1 %.4f, end of period 2 %.4f, end of period 3 %.4f" % (h[0].mean(), h[4].mean(), h[-1].mean()))
    print("   drop caused by pumping 100 m3 in period 3: %.4f m  (1.0 m if Sy is 0.2 everywhere, 0.5556 m if the middle cell has Sy 1.0)"
          % (h[4].mean() - h[-1].mean()))
