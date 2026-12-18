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


# SST23 reference: ten days of pumping from the lower aquifer of a leaky system: a water-table aquifer (specific
# yield), a clay aquitard and the pumped confined aquifer; closed (no-flow) sides.
# iconvert = storage cell type per layer: the reference uses [1, 0, 0] (the water-table layer is convertible, so
# its specific yield is used); the trap is [0, 0, 0].  k = grid refinement factor (odd); nstp = equal time steps.
TOL = {"drawdown_150m_m": ("rel", 0.04), "drawdown_300m_m": ("rel", 0.04)}


def build_run(ws=HERE / "ws", tight=True, k=1, nstp=40, tsmult=1.0, iconvert=(1, 0, 0), icelltype=(1, 0, 0),
              newton=False, ss=1.0e-5, sy=0.1):
    n0, d0 = 39, 50.0
    n, d = n0 * k, d0 / k
    sim = make_sim(ws, [(10.0, nstp, tsmult)])
    kw = {"newtonoptions": "NEWTON"} if newton else {}
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, **kw)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=20.0, botm=[5.0, 0.0, -20.0])
    flopy.mf6.ModflowGwfic(gwf, strt=19.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=[5.0, 0.01, 10.0], icelltype=list(icelltype))        # k33 = k (isotropic layers)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=list(iconvert), ss=ss, sy=sy, transient={0: True})

    def cell(lay, row, col):
        return (lay - 1, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(3, 20, 20), -800.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    ho = gwf.output.head()
    assert abs(ho.get_times()[-1] - 10.0) < 1e-9
    h = ho.get_data(totim=ho.get_times()[-1])
    mg = gwf.modelgrid
    if k == 1:
        assert n * n * 3 == 4563
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(20, 20) == (975.0, 975.0) and cc(20, 23) == (1125.0, 975.0) and cc(20, 26) == (1275.0, 975.0)
    return {"drawdown_150m_m": 19.0 - h[cell(3, 20, 23)], "drawdown_300m_m": 19.0 - h[cell(3, 20, 26)],
            "_dd_water_table_max": 19.0 - h[0].min(), "_dd_water_table_mean": 19.0 - h[0].mean(),
            "_dd_water_table_150m": 19.0 - h[cell(1, 20, 23)], "_dd_water_table_300m": 19.0 - h[cell(1, 20, 26)],
            "_dd_mean_layers_2_3": [19.0 - h[1].mean(), 19.0 - h[2].mean()], "_h23_min": h[1:].min()}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert ans.pop("_h23_min") > 5.0                     # layers 2 and 3 stay fully saturated (tops 5 m and 0 m)
    assert 0.0 < ans.pop("_dd_water_table_max") < 1.0    # the water table stays inside layer 1
    for name in [x for x in ans if x.startswith("_")]:
        ans.pop(name)
    drop_binary(HERE / "ws")
    finish(ans, t0)
