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


# SST24 reference: wellfield in a confined aquifer with regional flow.  Stress period 1 is steady state without
# pumping (the pre-pumping heads), stress period 2 is transient with pumping for 20 days.
# sto = "ss_tr" (reference), "all_transient" (STO without a STEADY-STATE entry for period 1), "all_steady".
# k = grid refinement factor (odd); nstp = equal time steps of period 2.
TOL = {"drawdown_obs_m": ("rel", 0.03), "head_obs_end_m": ("abs", 0.04)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=40, tsmult=1.0, sto="ss_tr", icelltype=0, iconvert=0):
    nrow0, ncol0, d0 = 30, 60, 50.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0), (20.0, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=-15.0)
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=4.0, icelltype=icelltype)
    if sto == "ss_tr":
        flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=2.0e-4, sy=0.1, steady_state={0: True}, transient={1: True})
    elif sto == "all_transient":     # MF6 6.8.1: with STO present every period is transient unless STEADY-STATE is given
        flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=2.0e-4, sy=0.1, transient={1: True})
    elif sto == "all_steady":
        flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=2.0e-4, sy=0.1, steady_state={0: True})
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    chd = [((0, i, j), 25.0) for i in range(nrow) for j in range(ncol) if xc[j] <= d0 / 2 + eps]
    chd += [((0, i, j), 22.0) for i in range(nrow) for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - eps]
    if k == 1:
        assert len(chd) == 60
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [(cell(15, 30), -500.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    ho = gwf.output.head()
    times = ho.get_times()
    assert abs(times[0] - 1.0) < 1e-9 and abs(times[-1] - 21.0) < 1e-9
    h1, h2 = ho.get_data(totim=times[0]), ho.get_data(totim=times[-1])
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(15, 30) == (1475.0, 775.0) and cc(15, 34) == (1675.0, 775.0)
    o = cell(15, 34)
    return {"drawdown_obs_m": h1[o] - h2[o], "head_obs_end_m": h2[o], "_h_pre": h1[o], "_hmin": h2.min()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert abs(ans.pop("_h_pre") - (25.0 - 3.0 * 1650.0 / 2950.0)) < 1e-6    # linear pre-pumping head
    assert ans.pop("_hmin") > 10.0                                         # confined throughout
    drop_binary(HERE / "ws")
    finish(ans, t0)
