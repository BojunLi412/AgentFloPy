"""Minimal evidence for the mf6_behavior trap of MSU01: STO ICONVERT defaults to 0, so SY is not used even when NPF
ICELLTYPE = 1. One unconfined cell row drained by a well for 10 days; drawdown with ICONVERT 0 and 1."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(iconvert):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=5, delr=100.0, delc=100.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    kw = {} if iconvert is None else {"iconvert": iconvert}
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-5, sy=0.2, transient={0: True}, **kw)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 2), -2.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    h = flopy.utils.HeadFile(ws + "/e.hds").get_data()[0, 0]
    shutil.rmtree(ws, ignore_errors=True)
    return float(15.0 - h.mean())


if __name__ == "__main__":
    out = {"mean_drawdown_m_iconvert_not_given": run(None), "mean_drawdown_m_iconvert_0": run(0),
           "mean_drawdown_m_iconvert_1": run(1),
           "expected_with_sy_m": 2.0 * 10.0 / (5 * 100.0 * 100.0 * 0.2),
           "reading": "with ICONVERT 0 (the flopy and MF6 default) only SS x thickness stores water: the same pumping gives a "
                      "drawdown about a thousand times larger than Q t / (A Sy), although SY = 0.2 and ICELLTYPE = 1 are in the input"}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
