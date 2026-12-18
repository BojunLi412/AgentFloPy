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


# SST13 reference: unconfined hillside aquifer, recharge given in mm/year, groundwater divide in the west,
# stream (fixed head) along the eastern edge, steady state.  k = refinement factor in x, used only by verify.py.
TOL = {"head_divide_m": ("abs", 0.05), "head_mid_m": ("abs", 0.05), "stream_gain_m3_per_d": ("rel", 0.03)}
RCH_MD = 300.0 / 1000.0 / 365.0          # 300 mm/yr


def build_run(ws=HERE / "ws", tight=True, k=1, rch=RCH_MD, icelltype=1, newton=False, check=True, strt=12.0, ims=None):
    nrow, ncol0, d0 = 5, 40, 15.0
    ncol, d = ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    kw = {"newtonoptions": "NEWTON"} if newton else {}
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, **kw)
    # ims: IMS options (a COMPLEXITY preset, closure values) varied only by verify.py; the request states a
    # starting head and an outer and inner head-change closure of 1e-6 m, the reference uses the tighter add_ims
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=6.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    chd = [((0, i, j), 10.0) for i in range(nrow) for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - 1e-6]
    if k == 1:
        assert len(chd) == 5
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    rarr = np.full((nrow, ncol), rch)
    rarr[:, [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - 1e-6]] = 0.0    # none on the stream cells
    if k == 1:
        assert (rarr[0] > 0).sum() == 39
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rarr)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="CHD")[-1]["q"]
    mg = gwf.modelgrid
    if k == 1:
        assert (mg.xcellcenters[2, 0], mg.ycellcenters[2, 0]) == (7.5, 37.5)
        assert (mg.xcellcenters[2, 19], mg.ycellcenters[2, 19]) == (292.5, 37.5)
    if check:
        assert h.max() < 20.0 and h.min() > 0.0             # water table inside the layer everywhere
    return {"head_divide_m": h[0, 2, k // 2], "head_mid_m": h[0, 2, 19 * k + k // 2], "stream_gain_m3_per_d": -q.sum()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)
