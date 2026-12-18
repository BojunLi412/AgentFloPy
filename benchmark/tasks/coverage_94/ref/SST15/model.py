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


# SST15 reference: head rise in a confined strip aquifer after a sudden rise of the canal level (bank storage),
# 36 hours after the rise.  k = refinement factor in x (odd), used only by verify.py.
TOL = {"head_300m_m": ("abs", 0.03), "head_600m_m": ("abs", 0.03)}
T_END_D = 36.0 / 24.0                    # 36 hours


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=50, tsmult=1.0, t_end=T_END_D, icelltype=0, iconvert=0):
    ncol0, d0 = 200, 25.0
    ncol, d = ncol0 * k, d0 / k
    sim = make_sim(ws, [(t_end, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=d, delc=25.0, top=5.0, botm=-15.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=icelltype)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=5.0e-5, sy=0.1, transient={0: True})
    xc = (np.arange(ncol) + 0.5) * d
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 12.0) for j in range(ncol) if xc[j] <= d0 / 2 + 1e-6])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    ho = gwf.output.head()
    assert abs(ho.get_times()[-1] - t_end) < 1e-9
    h = ho.get_data(totim=ho.get_times()[-1])
    mg = gwf.modelgrid
    if k == 1:
        assert mg.xcellcenters[0, 12] == 312.5 and mg.xcellcenters[0, 24] == 612.5 and mg.xcellcenters[0, 0] == 12.5
    return {"head_300m_m": h[0, 0, 12 * k + k // 2], "head_600m_m": h[0, 0, 24 * k + k // 2]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)
