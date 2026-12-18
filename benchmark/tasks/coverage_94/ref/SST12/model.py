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


# SST12 reference: well between a river (RIV, western edge) and a fixed-head eastern edge, steady state.
# K is given in m/s.  k = refinement factor (odd), used only by verify.py.
TOL = {"river_gain_m3_per_d": ("rel", 0.03), "head_obs_m": ("abs", 0.03)}
K_MD = 2.0e-4 * 86400.0                  # 17.28 m/d


def build_run(ws=HERE / "ws", tight=True, k=1, kh=K_MD, icelltype=0, q=1500.0):
    nrow0, ncol0, d0 = 21, 30, 100.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=-20.0)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    # river: 800 m2/d per coarse cell of column 1; when refined, on the centre sub-column (a line at x = 50 m)
    jr = k // 2
    riv = [((0, i, jr), 20.0, 800.0 / k, 17.0) for i in range(nrow)]
    assert abs(sum(r[2] for r in riv) - 21 * 800.0) < 1e-6
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    chd = [((0, i, j), 26.0) for i in range(nrow) for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - eps]
    if k == 1:
        assert len(chd) == 21
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(11, 8), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    qr = gwf.output.budget().get_data(text="RIV")[-1]["q"]
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(11, 8) == (750.0, 1050.0) and cc(11, 4) == (350.0, 1050.0)
    return {"river_gain_m3_per_d": -qr.sum(), "head_obs_m": h[cell(11, 4)], "_hmin": h.min()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 10.0       # confined everywhere
    drop_binary(HERE / "ws")
    finish(ans, t0)
