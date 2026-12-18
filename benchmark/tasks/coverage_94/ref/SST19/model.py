import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
BINARY = {".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin", ".grb"}


def make_sim(ws, perioddata):
    """New simulation in a clean folder; perioddata = [(perlen, nstp, tsmult), ...] in days."""
    ws = Path(ws)
    shutil.rmtree(ws, ignore_errors=True)
    ws.mkdir(parents=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata)
    return sim


def add_ims(sim, model, tight=True, **extra):
    """tight=True: strict closure used by the reference; tight=False: the flopy/MF6 default solver settings."""
    kw = dict(outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-7, "strict"], outer_maximum=300,
              inner_maximum=500, linear_acceleration="BICGSTAB") if tight else {}
    kw.update(extra)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{model.name}.ims", print_option="SUMMARY", **kw)
    sim.register_ims_package(ims, [model.name])


def run(sim):
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 did not terminate normally")


def drop_binary(ws):
    """Delete MF6 binary output (disk quota); text inputs and listings stay."""
    for p in Path(ws).iterdir():
        if p.suffix.lower() in BINARY:
            p.unlink()


def finish(answer, t0):
    out = {k: float(v) for k, v in answer.items()}
    (HERE / "answer.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))
    print("build_and_run_s", round(time.time() - t0, 2))


# SST19 reference: pumping from a closed (fault-bounded) confined aquifer block for 30 days; pumping rate given
# in L/min.  k = refinement factor (odd); nstp = number of equal time steps.
TOL = {"drawdown_obs_m": ("rel", 0.03), "drawdown_far_corner_m": ("rel", 0.03)}
Q_M3D = 500.0 * 1.44                     # 500 L/min = 720 m3/d


def build_run(ws=HERE / "ws", tight=True, k=1, q=Q_M3D, nstp=30, tsmult=1.0, icelltype=0, iconvert=0):
    nrow0, ncol0, d0 = 30, 40, 50.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(30.0, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=0.0, botm=-40.0)
    flopy.mf6.ModflowGwfic(gwf, strt=60.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=2.0, icelltype=icelltype)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=5.0e-6, sy=0.1, transient={0: True})

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(20, 10), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    ho = gwf.output.head()
    assert abs(ho.get_times()[-1] - 30.0) < 1e-9
    h = ho.get_data(totim=ho.get_times()[-1])
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(20, 10) == (475.0, 525.0) and cc(10, 30) == (1475.0, 1025.0) and cc(1, 40) == (1975.0, 1475.0)
    return {"drawdown_obs_m": 60.0 - h[cell(10, 30)], "drawdown_far_corner_m": 60.0 - h[cell(1, 40)],
            "_hmin": h.min(), "_mean_dd": 60.0 - h.mean()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 0.0        # the block stays confined
    ans.pop("_mean_dd")
    drop_binary(HERE / "ws")
    finish(ans, t0)
