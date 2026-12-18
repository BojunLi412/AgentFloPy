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


# SST21 reference: one day of pumping and one day of recovery in a confined aquifer.  The request gives the
# storativity S (dimensionless); MF6 needs the specific storage Ss = S / thickness (or the STORAGECOEFFICIENT
# option).  k = grid refinement factor (odd); nstp = equal time steps per stress period.
TOL = {"drawdown_end_pumping_m": ("rel", 0.03), "drawdown_end_recovery_m": ("rel", 0.05)}
STORATIVITY, THICK = 1.2e-3, 20.0
SS = STORATIVITY / THICK                 # 6e-5 1/m


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=40, tsmult=1.0, ss=SS, storagecoefficient=False,
              icelltype=0, iconvert=0, transient=True):
    n0, d0 = 61, 30.0
    n, d = n0 * k, d0 / k
    sim = make_sim(ws, [(1.0, nstp, tsmult), (1.0, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=45.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=7.5, icelltype=icelltype)
    kw = {"storagecoefficient": True} if storagecoefficient else {}
    kw.update({"transient": {0: True}} if transient else {})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=ss, sy=0.1, **kw)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [(cell(31, 31), -600.0)], 1: []})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    ho = gwf.output.head()
    times = ho.get_times()
    assert abs(times[0] - 1.0) < 1e-9 and abs(times[-1] - 2.0) < 1e-9
    h1, h2 = ho.get_data(totim=times[0]), ho.get_data(totim=times[-1])
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(31, 31) == (915.0, 915.0) and cc(31, 34) == (1005.0, 915.0)
    return {"drawdown_end_pumping_m": 45.0 - h1[cell(31, 34)], "drawdown_end_recovery_m": 45.0 - h2[cell(31, 34)],
            "_hmin": min(h1.min(), h2.min())}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 20.0       # confined throughout
    drop_binary(HERE / "ws")
    finish(ans, t0)
