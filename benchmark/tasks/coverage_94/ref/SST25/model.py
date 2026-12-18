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


# SST25 reference: two-dimensional plume from a landfill (constant-concentration cells) in uniform steady flow,
# with first-order decay.  GWF and GWT in one simulation.
# k = grid refinement factor (odd); nstp = equal time steps; decay = "on" (reference) or "no_keyword" (trap).
TOL = {"conc_mw1_mg_per_L": ("rel", 0.05), "conc_mw2_mg_per_L": ("rel", 0.05)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=150, scheme="upstream", decay="on", t_end=1500.0, xt3d_off=False):
    nrow0, ncol0, d0 = 31, 160, 5.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=24.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0)
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    west = [j for j in range(ncol) if xc[j] <= d0 / 2 + eps]
    east = [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - eps]
    chd = [((0, i, j), 27.95) for i in range(nrow) for j in west] + [((0, i, j), 20.0) for i in range(nrow) for j in east]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    add_ims(sim, gwt, tight, **({} if tight else {"linear_acceleration": "BICGSTAB"}))
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=0.5, **({"xt3d_off": True} if xt3d_off else {}))
    if decay == "on":
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, first_order_decay=True, decay=0.002)
    elif decay == "no_keyword":                                 # trap: rate given, FIRST_ORDER_DECAY keyword missing
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, decay=0.002)
    flopy.mf6.ModflowGwtssm(gwt)
    cnc = [((0, i, j), 500.0) for i in range(10 * k, 21 * k) for j in range(19 * k, 21 * k)]   # rows 11-21, columns 20-21
    assert abs(len(cnc) * d * d - 55.0 * 10.0) < 1e-6
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run(sim)
    co = gwt.output.concentration()
    assert abs(co.get_times()[-1] - t_end) < 1e-6
    c = co.get_data(totim=co.get_times()[-1])
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c_: (float(mg.xcellcenters[r - 1, c_ - 1]), float(mg.ycellcenters[r - 1, c_ - 1]))
        assert cc(16, 50) == (247.5, 77.5) and cc(16, 70) == (347.5, 77.5) and cc(16, 20) == (97.5, 77.5)
        assert abs((27.95 - 20.0) / (xc[-1] - xc[0]) - 0.01) < 1e-12     # gradient 0.01, v = 10*0.01/0.25 = 0.4 m/d

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    return {"conc_mw1_mg_per_L": c[cell(16, 50)], "conc_mw2_mg_per_L": c[cell(16, 70)]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)
