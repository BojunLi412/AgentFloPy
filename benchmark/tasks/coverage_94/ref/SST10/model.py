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


# SST10 reference: steady flow from a reservoir to a river through a sand aquifer crossed by a silt-filled
# channel (two K zones in series).
TOL = {"flow_m3_per_d": ("rel", 0.02), "head_downstream_m": ("abs", 0.02)}


def build_run(ws=HERE / "ws", tight=True, icelltype=0, averaging=None):
    nrow, ncol, d = 8, 50, 20.0
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=40.0, botm=28.0)
    flopy.mf6.ModflowGwfic(gwf, strt=56.0)
    kh = np.full((nrow, ncol), 30.0)
    kh[:, 15:22] = 0.5                                       # columns 16-22: silt
    assert (kh[0] == 0.5).sum() * d == 140.0
    kw = {} if averaging is None else {"alternative_cell_averaging": averaging}
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, icelltype=icelltype, **kw)
    chd = [((0, i, 0), 60.0) for i in range(nrow)] + [((0, i, ncol - 1), 52.0) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="CHD")[-1]["q"]
    mg = gwf.modelgrid
    assert (mg.xcellcenters[3, 29], mg.ycellcenters[3, 29]) == (590.0, 90.0)
    assert h.min() > 40.0
    return {"flow_m3_per_d": q[q > 0].sum(), "head_downstream_m": h[0, 3, 29]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)
