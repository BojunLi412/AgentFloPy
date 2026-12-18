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


# SST18 reference: steady pumping from a water-table (unconfined) aquifer block with a fixed-head ring; the
# pumping rate is given in megalitres per day.  k = grid refinement factor (odd), used only by verify.py.
TOL = {"drawdown_east_m": ("rel", 0.03), "drawdown_north_m": ("rel", 0.03)}
Q_M3D = 0.82 * 1000.0                    # 0.82 megalitres per day = 820 m3/d


def build_run(ws=HERE / "ws", tight=True, k=1, q=Q_M3D, icelltype=1, newton=False, strt=20.0, ims=None):
    n0, d0 = 31, 40.0
    n, d = n0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    kw = {"newtonoptions": "NEWTON"} if newton else {}
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, **kw)
    # ims: IMS options (a COMPLEXITY preset, closure values) varied only by verify.py; the request states a
    # starting head and an outer and inner head-change closure of 1e-6 m, the reference uses the tighter add_ims
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=25.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=8.0, icelltype=icelltype)
    xc = (np.arange(n) + 0.5) * d
    eps = 1e-6
    edge = (xc <= d0 / 2 + eps) | (xc >= n0 * d0 - d0 / 2 - eps)
    chd = [((0, i, j), 20.0) for i in range(n) for j in range(n) if edge[i] or edge[j]]
    if k == 1:
        assert len(chd) == 120
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(16, 16), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(16, 16) == (620.0, 620.0) and cc(16, 20) == (780.0, 620.0) and cc(10, 16) == (620.0, 860.0)
    return {"drawdown_east_m": 20.0 - h[cell(16, 20)], "drawdown_north_m": 20.0 - h[cell(10, 16)],
            "_hmin": h.min(), "_hmax": h.max()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 5.0 and ans.pop("_hmax") <= 20.0 + 1e-9   # water table inside the layer, no dry cell
    drop_binary(HERE / "ws")
    finish(ans, t0)
