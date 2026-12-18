"""Evidence: BUY / VSC species wiring (audit rule buy-vsc-species).

BUY: coarse Henry section (2 m x 1 m, 40 x 20 cells, K 864 m/d, n 0.35, fresh WEL inflow 5.7024 m3/d on the left,
     sea GHB on the right face at 1.0 m with aux CONCENTRATION 35 in SSM, DRHODC 0.714, 0.5 d from C = 35).
     Reported: toe of the 17.5 isochlor along the base (m from the left), GHB inflow (m3/d).
  ok              BUY modelname = the GWT model, auxspeciesname = CONCENTRATION (the GHB aux)
  aux_mismatch    auxspeciesname = SALINITY (no such aux on the GHB)
  model_mismatch  modelname = salt (no such model; the GWT model is 'trans')
VSC: 1-D column (50 x 1 m, K 10 m/d at 20 C, CHD 1 -> 0 m), 50 C water from the left CHD (aux TEMPERATURE, SSM)
     into a 10 C aquifer, GWE, 365 d. Reported: flow through the column at the end (m3/d).
  novsc           no VSC
  ok              VSC NONLINEAR, TEMPERATURE_SPECIES_NAME TEMPERATURE, packagedata (heat, TEMPERATURE)
  no_tsname       VSC NONLINEAR without TEMPERATURE_SPECIES_NAME (dviscdc 0)
  model_mismatch  packagedata modelname 'warm' (no such model)
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

from _common import DEFAULT_EXE, DEFAULT_WORK, error_text, fresh, last, rnd, run, save


def ims(sim, name):
    return flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity="MODERATE", outer_dvclose=1e-8,
                                outer_maximum=200, inner_dvclose=1e-9, inner_maximum=300, rcloserecord=1e-6,
                                linear_acceleration="BICGSTAB")


def henry(ws, exe, modelname="trans", aux="CONCENTRATION"):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(0.5, 250, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    sim.register_ims_package(ims(sim, "flow"), ["flow"])
    t = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    sim.register_ims_package(ims(sim, "trans"), ["trans"])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    nlay, ncol, dz, dx = 20, 40, 0.05, 0.05
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=1.0, botm=[1.0 - dz * (k + 1) for k in range(nlay)])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=864.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfbuy(gwf, nrhospecies=1, packagedata=[(0, 25.0 / 35.0, 0.0, modelname, aux)])
    cond = 864.0 * dz / (0.5 * dx)
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(k, 0, ncol - 1), 1.0, cond, 35.0] for k in range(nlay)],
                            auxiliary=["CONCENTRATION"], pname="GHB-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, 0, 0), 5.7024 / nlay, 0.0] for k in range(nlay)],
                            auxiliary=["CONCENTRATION"], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="flow.cbc", saverecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwtdis(t, **dis)
    flopy.mf6.ModflowGwtic(t, strt=35.0)
    flopy.mf6.ModflowGwtmst(t, porosity=0.35)
    flopy.mf6.ModflowGwtadv(t, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(t, diffc=1.629257, xt3d_off=True)
    flopy.mf6.ModflowGwtssm(t, sources=[("GHB-1", "AUX", "CONCENTRATION"), ("WEL-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    return sim, dx


def henry_result(ws, dx):
    c = last(ws, "trans", "CONCENTRATION")[-1, 0, :]
    x = dx * (np.arange(len(c)) + 0.5)
    i = int(np.argmax(c >= 17.5))
    toe = float(np.interp(17.5, [c[i - 1], c[i]], [x[i - 1], x[i]])) if i > 0 else float(x[0])
    q = flopy.utils.CellBudgetFile(str(ws / "flow.cbc")).get_data(text="GHB")[-1]["q"]
    return {"toe_m": toe, "ghb_inflow": float(q[q > 0].sum())}


def column(ws, exe, vsc):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(365.0, 365, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    sim.register_ims_package(ims(sim, "flow"), ["flow"])
    e = flopy.mf6.ModflowGwe(sim, modelname="heat", save_flows=True)
    sim.register_ims_package(ims(sim, "heat"), ["heat"])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="flow", exgmnameb="heat")
    dis = dict(nlay=1, nrow=1, ncol=50, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 1.0, 50.0], [(0, 0, 49), 0.0, 10.0]],
                            auxiliary=["TEMPERATURE"], pname="CHD-1")
    if vsc is not None:
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.002e-3, **vsc)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="flow.cbc", saverecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwedis(e, **dis)
    flopy.mf6.ModflowGweic(e, strt=10.0)
    flopy.mf6.ModflowGweadv(e, scheme="TVD")
    flopy.mf6.ModflowGwecnd(e, alh=0.5, ath1=0.05, ktw=0.58 * 86400, kts=2.5 * 86400)
    flopy.mf6.ModflowGweest(e, porosity=0.25, heat_capacity_water=4184.0, density_water=1000.0,
                            heat_capacity_solid=880.0, density_solid=2650.0)
    flopy.mf6.ModflowGwessm(e, sources=[("CHD-1", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGweoc(e, temperature_filerecord="heat.ucn", saverecord=[("TEMPERATURE", "LAST")])
    return sim


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    for name, kw in {"ok": {}, "aux_mismatch": dict(aux="SALINITY"), "model_mismatch": dict(modelname="salt")}.items():
        ws = fresh(a.work / "buy_vsc" / f"buy_{name}")
        sim, dx = henry(ws, a.exe, **kw)
        ok, buff = run(sim, expect_ok=False)
        res[f"buy_{name}"] = rnd(henry_result(ws, dx)) if ok else {"mf6": "ERROR", "message": error_text(ws, buff)}
        print("buy", name, res[f"buy_{name}"])
    nl = dict(thermal_formulation="NONLINEAR", thermal_a2=10.0, thermal_a3=248.37, thermal_a4=133.15)
    vcases = {
        "novsc": None,
        "ok": dict(nl, temperature_species_name="TEMPERATURE", nviscspecies=1,
                   packagedata=[(0, 0.0, 20.0, "heat", "TEMPERATURE")]),
        "no_tsname": dict(nl, nviscspecies=1, packagedata=[(0, 0.0, 20.0, "heat", "TEMPERATURE")]),
        "model_mismatch": dict(nl, temperature_species_name="TEMPERATURE", nviscspecies=1,
                               packagedata=[(0, 0.0, 20.0, "warm", "TEMPERATURE")]),
    }
    for name, vsc in vcases.items():
        ws = fresh(a.work / "buy_vsc" / f"vsc_{name}")
        ok, buff = run(column(ws, a.exe, vsc), expect_ok=False)
        if ok:
            q = flopy.utils.CellBudgetFile(str(ws / "flow.cbc")).get_data(text="CHD")[-1]["q"]
            res[f"vsc_{name}"] = rnd({"flow_m3d": float(q[q > 0].sum())})
        else:
            res[f"vsc_{name}"] = {"mf6": "ERROR", "message": error_text(ws, buff)}
        print("vsc", name, res[f"vsc_{name}"])
    save("buy_vsc", res)
    return res


if __name__ == "__main__":
    main()
