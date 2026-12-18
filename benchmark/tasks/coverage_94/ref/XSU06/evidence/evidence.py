"""Minimal evidence models for the two mf6_behavior traps of XSU06. Writes evidence.json.

A. K33OVERK: a 3-layer column between two fixed heads. With K33OVERK the K33 array is a ratio Kv/Kh, so the same
   number gives a different vertical flow than without the option.
B. PERIOD blocks: a list-based stress package (WEL) is replaced as a whole by a new PERIOD block (wells not repeated
   are off), whereas a PERIOD block of the advanced SFR package changes only the listed reach settings.
"""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def column(k33overk: bool, k33_mid: float) -> float:
    ws = tempfile.mkdtemp(prefix="ev_a_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="a", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=1, ncol=1, delr=10.0, delc=10.0, top=30.0, botm=[20.0, 12.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[10.0, 0.05, 10.0], k33=[1.0, k33_mid, 1.0], k33overk=k33overk or None)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 30.0), ((2, 0, 0), 29.0)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="a.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    q = flopy.utils.CellBudgetFile(ws + "/a.cbc").get_data(text="CHD")[0]["q"]
    shutil.rmtree(ws, ignore_errors=True)
    return float(q[0])


def periods() -> dict:
    ws = tempfile.mkdtemp(prefix="ev_b_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="b", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=100.0, top=10.0, botm=-20.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 5.0)])
    # period 1: well A; period 2 block lists only well B
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 4), -100.0)], 1: [((0, 0, 7), -30.0)]})
    pk = [(i, (0, 0, i + 1), 100.0, 5.0, 0.001, 8.0 - 0.1 * i, 0.5, 0.0, 0.03, 1 if i in (0, 2) else 2, 1.0, 0) for i in range(3)]
    conn = [(0, -1), (1, 0, -2), (2, 1)]
    # period 1: inflow to reach 1; period 2 block changes only the Manning coefficient of reach 3
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=3, packagedata=pk, connectiondata=conn, time_conversion=86400.0,
                            perioddata={0: [(0, "INFLOW", 500.0)], 1: [(2, "MANNING", 0.04)]},
                            budget_filerecord="b.sfr.bud")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="b.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    cb = flopy.utils.CellBudgetFile(ws + "/b.cbc")
    w = [float(cb.get_data(text="WEL", kstpkper=(0, i))[0]["q"].sum()) for i in (0, 1)]
    sb = flopy.utils.CellBudgetFile(ws + "/b.sfr.bud")
    inflow = [float(sb.get_data(text="EXT-INFLOW", kstpkper=(0, i))[0]["q"].sum()) for i in (0, 1)]
    shutil.rmtree(ws, ignore_errors=True)
    return {"wel_total_period1_m3d": w[0], "wel_total_period2_m3d": w[1], "sfr_inflow_period1_m3d": inflow[0],
            "sfr_inflow_period2_m3d": inflow[1]}


if __name__ == "__main__":
    out = {"A_k33overk": {"flow_k33_0.005_without_option_m3d": column(False, 0.005),
                          "flow_k33_0.005_with_K33OVERK_m3d": column(True, 0.005),
                          "flow_k33_ratio_0.1_with_K33OVERK_m3d": column(True, 0.1),
                          "reading": "with K33OVERK the entry 0.005 means Kv = 0.005 x Kh = 0.00025 m/d; the intended "
                                     "Kv = 0.005 m/d needs the ratio 0.1"},
           "B_period_blocks": periods()}
    out["B_period_blocks"]["reading"] = ("WEL: the period-2 block with only well B leaves -30, well A (-100) is off. "
                                         "SFR: the period-2 block that touches only reach 3 leaves the inflow of reach 1 unchanged.")
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
