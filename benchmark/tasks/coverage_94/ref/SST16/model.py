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


# SST16 reference: a grove of trees takes groundwater by evapotranspiration (EVT, maximum rate given in mm/d)
# from a water-table (unconfined) aquifer whose edge is held by ditches (fixed-head ring), steady state.
# k = grid refinement factor (odd), used only by verify.py.
TOL = {"et_flow_m3_per_d": ("rel", 0.02), "head_grove_m": ("abs", 0.03)}
ET_MD = 6.0 / 1000.0                     # 6 mm/d


def build_run(ws=HERE / "ws", tight=True, k=1, et=ET_MD, icelltype=1, newton=False, strt=9.0, ims=None):
    nrow0, ncol0, d0 = 21, 25, 20.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    kw = {"newtonoptions": "NEWTON"} if newton else {}
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, **kw)
    # ims: IMS options (a COMPLEXITY preset, closure values) varied only by verify.py; the request states a
    # starting head and an outer and inner head-change closure of 1e-6 m, the reference uses the tighter add_ims
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=4.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    yc = (np.arange(nrow) + 0.5) * d
    eps = 1e-6
    ex = (xc <= d0 / 2 + eps) | (xc >= ncol0 * d0 - d0 / 2 - eps)
    ey = (yc <= d0 / 2 + eps) | (yc >= nrow0 * d0 - d0 / 2 - eps)
    chd = [((0, i, j), 9.0) for i in range(nrow) for j in range(ncol) if ey[i] or ex[j]]
    if k == 1:
        assert len(chd) == 2 * 25 + 2 * 19
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    evt = [((0, i, j), 10.0, et, 4.0) for i in range(6 * k, 15 * k) for j in range(8 * k, 17 * k)]   # rows 7-15, columns 9-17
    assert abs(len(evt) * d * d - 180.0 * 180.0) < 1e-6
    flopy.mf6.ModflowGwfevt(gwf, nseg=1, stress_period_data=evt)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="EVT")[-1]["q"]
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(11, 13) == (250.0, 210.0) and cc(7, 9) == (170.0, 290.0) and cc(15, 17) == (330.0, 130.0)
    grove = h[0][6 * k:15 * k, 8 * k:17 * k]
    return {"et_flow_m3_per_d": -q.sum(), "head_grove_m": h[0, 10 * k + k // 2, 12 * k + k // 2],
            "_grove_min": grove.min(), "_grove_max": grove.max()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    lo, hi = ans.pop("_grove_min"), ans.pop("_grove_max")
    assert 6.0 < lo and hi < 10.0        # between the extinction elevation (6 m) and the ET surface (10 m)
    drop_binary(HERE / "ws")
    finish(ans, t0)
