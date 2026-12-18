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


# SST22 reference: one-dimensional steady flow with transient transport of a sorbing solute from a
# constant-concentration cell (linear sorption, retardation factor 2).  GWF and GWT in one simulation.
# k = grid refinement factor (odd); nstp = number of equal time steps; scheme = advection scheme.
TOL = {"conc_200m_mg_per_L": ("rel", 0.05)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=100, scheme="upstream", sorption=True, t_end=800.0):
    ncol0, d0 = 121, 5.0
    ncol, d = ncol0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=d, delc=5.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0)
    xc = (np.arange(ncol) + 0.5) * d
    west = [j for j in range(ncol) if xc[j] <= d0 / 2 + 1e-6]
    east = [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - 1e-6]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 24.5) for j in west] + [((0, 0, j), 20.0) for j in east])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    # default solver test: MF6 default closure, but BICGSTAB (the default CG cannot solve the advection matrix)
    add_ims(sim, gwt, tight, **({} if tight else {"linear_acceleration": "BICGSTAB"}))
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5)             # ath1 has no effect in one-dimensional flow
    if sorption:
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3, sorption="linear", bulk_density=1500.0, distcoef=2.0e-4)
    else:                                                       # trap: values given, SORPTION keyword missing
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3, bulk_density=1500.0, distcoef=2.0e-4)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, j), 100.0) for j in west])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run(sim)
    co = gwt.output.concentration()
    assert abs(co.get_times()[-1] - t_end) < 1e-6
    c = co.get_data(totim=co.get_times()[-1])
    spdis_q = 20.0 * 4.5 / 600.0
    assert abs(spdis_q - 0.15) < 1e-12                          # Darcy flux 0.15 m/d, seepage velocity 0.5 m/d
    if k == 1:
        assert gwf.modelgrid.xcellcenters[0, 40] == 202.5 and gwf.modelgrid.xcellcenters[0, 0] == 2.5
    return {"conc_200m_mg_per_L": c[0, 0, 40 * k + k // 2]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)
