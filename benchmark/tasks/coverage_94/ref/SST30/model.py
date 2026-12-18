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


# SST30 reference: salt from a perched, leaking canal (RIV, bed bottom above the water table, so it leaks at a
# constant rate) moving south to a river (fixed head).  GWF + GWT; the canal cells are constant-concentration.
# canal = "riv" (reference), "ghb" (trap: head-dependent without the bed-bottom limit) or "chd".
# k = refinement along the flow direction (odd); nstp = equal time steps.
TOL = {"conc_mw_mg_per_L": ("rel", 0.05), "head_canal_cell_m": ("abs", 0.05)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=150, scheme="upstream", canal="riv", t_end=1500.0, icelltype=0,
              rbot=15.0):
    nrow0, ncol, d0 = 80, 6, 10.0
    nrow, d = nrow0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d0, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=12.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=icelltype)
    ic = k // 2                                               # centre line of coarse row 1 (the canal)
    south = [i for i in range(nrow) if (i + 0.5) * d >= nrow0 * d0 - d0 / 2 - 1e-6]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 11.0) for i in south for j in range(ncol)])
    if canal == "riv":
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, ic, j), 16.0, 4.0, rbot) for j in range(ncol)])
    elif canal == "ghb":
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((0, ic, j), 16.0, 4.0) for j in range(ncol)])
    elif canal == "chd":
        flopy.mf6.ModflowGwfchd(gwf, pname="chd_canal", filename="gwf.canal.chd",
                                stress_period_data=[((0, ic, j), 16.0) for j in range(ncol)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    add_ims(sim, gwt, tight, **({} if tight else {"linear_acceleration": "BICGSTAB"}))
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtssm(gwt)
    north = [i for i in range(nrow) if (i + 0.5) * d <= d0 / 2 + 1e-6]
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, i, j), 1500.0) for i in north for j in range(ncol)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run(sim)
    co = gwt.output.concentration()
    assert abs(co.get_times()[-1] - t_end) < 1e-6
    c = co.get_data(totim=co.get_times()[-1])
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c_: (float(mg.xcellcenters[r - 1, c_ - 1]), float(mg.ycellcenters[r - 1, c_ - 1]))
        assert cc(1, 3) == (25.0, 795.0) and cc(31, 3) == (25.0, 495.0) and cc(80, 3) == (25.0, 5.0)
    return {"conc_mw_mg_per_L": c[0, 30 * k + k // 2, 2], "head_canal_cell_m": h[0, ic, 2],
            "_hmin": h.min(), "_hmax": h.max()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 10.0       # confined (top 10 m)
    assert ans.pop("_hmax") < 15.0       # everywhere below the canal bed bottom: the canal is perched
    drop_binary(HERE / "ws")
    finish(ans, t0)
