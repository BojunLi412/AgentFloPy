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


# SST20 reference: valley aquifer with a river (RIV) along the middle row, uniform recharge and one well, steady
# state.  The river conductance follows from the bed properties (bed thickness given in centimetres).
# k = refinement factor (odd), used only by verify.py.
TOL = {"head_north_m": ("abs", 0.03), "head_south_m": ("abs", 0.03)}
BED_THICKNESS_M = 25.0 / 100.0           # 25 cm


def conductance(thick=BED_THICKNESS_M):
    return 0.05 * 100.0 * 6.0 / thick    # Kbed * reach length * width / bed thickness = 120 m2/d


def build_run(ws=HERE / "ws", tight=True, k=1, cond=None, icelltype=0):
    cond = conductance() if cond is None else cond
    nrow0, ncol0, d0 = 25, 30, 100.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=25.0, botm=-5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=31.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=icelltype)
    ir = 12 * k + k // 2                                    # river on the centre line of coarse row 13
    riv = [((0, ir, j), 30.0, cond / k, 28.0) for j in range(ncol)]
    assert abs(sum(r[2] for r in riv) - 30 * cond) < 1e-6
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.0005)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(5, 10), -800.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    qr = gwf.output.budget().get_data(text="RIV")[-1]["q"]
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(5, 10) == (950.0, 2050.0) and cc(3, 20) == (1950.0, 2250.0) and cc(23, 20) == (1950.0, 250.0)
        assert cc(13, 1)[1] == 1250.0
    return {"head_north_m": h[cell(3, 20)], "head_south_m": h[cell(23, 20)], "_hmin": h.min(),
            "_river_gain": -qr.sum()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert abs(conductance() - 120.0) < 1e-9
    assert ans.pop("_hmin") > 28.0       # confined, and above the river bottom everywhere
    ans.pop("_river_gain")
    drop_binary(HERE / "ws")
    finish(ans, t0)
