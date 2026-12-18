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


# SST27 reference: chloride from a landfill trench moving toward an estuary.  Steady flow from a fixed inland
# head to the estuary, which is a general-head boundary (bed conductance), not a fixed head.  GWF + GWT.
# sea = "ghb" (reference) or "chd" (trap).  k = refinement along the flow direction (odd); nstp = equal steps.
TOL = {"conc_mw_mg_per_L": ("rel", 0.05)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=200, scheme="upstream", sea="ghb", t_end=2000.0, icelltype=0):
    nrow, ncol0, d0 = 5, 100, 10.0
    ncol, d = ncol0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d0, top=-2.0, botm=-12.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=3.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=15.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    west = [j for j in range(ncol) if xc[j] <= d0 / 2 + eps]
    jsea = (ncol0 - 1) * k + k // 2                              # centre line of coarse column 100
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 4.0) for i in range(nrow) for j in west])
    if sea == "ghb":
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((0, i, jsea), 0.0, 2.5) for i in range(nrow)])
    else:
        flopy.mf6.ModflowGwfchd(gwf, pname="chd_sea", filename="gwf.sea.chd",
                                stress_period_data=[((0, i, jsea), 0.0) for i in range(nrow)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    add_ims(sim, gwt, tight, **({} if tight else {"linear_acceleration": "BICGSTAB"}))
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt)
    jsrc = 19 * k + k // 2                                       # centre line of coarse column 20
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, i, jsrc), 250.0) for i in range(nrow)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run(sim)
    co = gwt.output.concentration()
    assert abs(co.get_times()[-1] - t_end) < 1e-6
    c = co.get_data(totim=co.get_times()[-1])
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid
    if k == 1:
        assert (mg.xcellcenters[2, 49], mg.ycellcenters[2, 49]) == (495.0, 25.0) and mg.xcellcenters[2, 19] == 195.0
    return {"conc_mw_mg_per_L": c[0, 2, 49 * k + k // 2], "_h_sea_cell": h[0, 2, jsea], "_hmin": h.min()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > -2.0       # confined
    ans.pop("_h_sea_cell")
    drop_binary(HERE / "ws")
    finish(ans, t0)
