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


# SST28 reference: solute from a long waste trench (constant-concentration cells) drawn to a supply well in a
# regional flow field; concentration in the well cell after 1050 days (while the front arrives).  GWF + GWT.
# q = well rate (negative = extraction).  k = grid refinement (odd); nstp = equal time steps.
TOL = {"conc_well_mg_per_L": ("rel", 0.06)}


# The request states the upstream advection scheme and the default (XT3D) dispersion formulation; scheme and
# xt3d_off are varied only by verify.py.
def build_run(ws=HERE / "ws", tight=True, k=1, nstp=105, scheme="upstream", q=-60.0, t_end=1050.0, icelltype=0,
              xt3d_off=False):
    nrow0, ncol0, d0 = 31, 61, 10.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=0.0, botm=-10.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=21.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=12.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    west = [j for j in range(ncol) if xc[j] <= d0 / 2 + eps]
    east = [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - eps]
    chd = [((0, i, j), 23.0) for i in range(nrow) for j in west] + [((0, i, j), 20.0) for i in range(nrow) for j in east]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    if q != 0.0:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(16, 41), q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    add_ims(sim, gwt, tight, **({} if tight else {"linear_acceleration": "BICGSTAB"}))
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5, **({"xt3d_off": True} if xt3d_off else {}))
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt)
    cnc = [((0, i, j), 100.0) for i in range(5 * k, 26 * k) for j in range(10 * k, 11 * k)]   # rows 6-26, column 11
    assert abs(len(cnc) * d * d - 210.0 * 10.0) < 1e-6
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc)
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
        assert cc(16, 41) == (405.0, 155.0) and cc(16, 11) == (105.0, 155.0) and cc(6, 11)[1] == 255.0 and cc(26, 11)[1] == 55.0
    return {"conc_well_mg_per_L": c[cell(16, 41)], "_hmin": h.min()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_hmin") > 0.0        # confined
    drop_binary(HERE / "ws")
    finish(ans, t0)
