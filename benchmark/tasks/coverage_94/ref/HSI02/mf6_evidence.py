"""Minimal evidence models for the MF6 behaviours behind the `mf6_behavior` traps of the seawater (SI) tasks.

    python mf6_evidence.py          runs six tiny models (a few seconds) and writes mf6_evidence.json next to itself

A copy of this script and of its output is kept in every ref/<id>/ folder (DESIGN: "For mf6_behavior traps also
keep the minimal evidence model").  Each demo is independent of the task models.

A  buy_boundary_density   BUY takes the density of the water outside a GHB / RIV from an aux column named DENSITY or
                          named like the BUY species; any other name -> the stage is a fresh-water head (silently)
B  head_of_local_fluid    MF6 heads under BUY are heads of the local fluid, not equivalent freshwater heads
C  ath2_not_atv           vertical spreading of horizontal flow is governed by ATH2 (default = ATH1); ATV does nothing
D  period_blocks          a PERIOD block of a list package replaces the whole list and persists; MAW settings
                          persist per well
E  vsc_viscref            VISCREF defaults to 1.0 whatever the unit of the viscosities
F  ats_listed_periods     adaptive time stepping applies only to the stress periods listed in the ATS file
"""
import json
import re
import shutil
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
WS = HERE / "_mf6_evidence_tmp"


def base(name, nlay, ncol, dx, dz, k=10.0, k33=None, perioddata=((1.0, 1, 1.0),), top=0.0, c0=0.0, drhodc=None,
         species_aux="CONCENTRATION", vsc=None, ats=None, tight_c=1e-8):
    """GWF + GWT (one species) on a 1-row grid; returns sim, gwf, gwt."""
    ws = WS / name
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=str(ws), exe_name=MF6)
    kw = dict(ats_perioddata=ats) if ats else {}
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=list(perioddata), time_units="days", **kw)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", linear_acceleration="BICGSTAB", outer_dvclose=1e-10, inner_dvclose=1e-11,
                              rcloserecord=[1e-10, "strict"], outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(i1, ["f"])
    botm = [top - dz * (i + 1) for i in range(nlay)]
    dk = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=top, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dk)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k if k33 is None else k33)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    if drhodc is not None:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, drhodc, 0.0, "t", species_aux)])
    if vsc is not None:
        flopy.mf6.ModflowGwfvsc(gwf, nviscspecies=1, packagedata=[(0, vsc["dviscdc"], 0.0, "t", species_aux)],
                                **({"viscref": vsc["viscref"]} if "viscref" in vsc else {}))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", budget_filerecord="f.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t", save_flows=True)
    i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="BICGSTAB", outer_dvclose=tight_c, inner_dvclose=tight_c / 10,
                              rcloserecord=[tight_c / 10, "strict"], outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **dk)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    return sim, gwf, gwt, ws


def go(sim):
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return ok


def budget(ws, text, kstpkper=None):
    b = flopy.utils.CellBudgetFile(str(ws / "f.cbc"))
    kk = b.get_kstpkper()
    return [float(b.get_data(text=text, kstpkper=k)[0]["q"].sum()) for k in (kk if kstpkper is None else [kstpkper])]


def demo_a():
    """Fresh aquifer (heads about 1 m) discharging to a boundary cell 35 m below sea level whose stage is 0 m."""
    out = {}
    for pkg in ("GHB", "RIV"):
        for label, aux, vals in (("DENSITY column 1025", ["DENSITY"], [1025.0]),
                                 ("column named like the BUY species (CONCENTRATION = 35)", ["CONCENTRATION"], [35.0]),
                                 ("column with another name (SALT = 35)", ["SALT"], [35.0]),
                                 ("no aux column", None, [])):
            sim, gwf, gwt, ws = base("a", 4, 10, 10.0, 10.0, drhodc=25.0 / 35.0)
            flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, 0, 0), 1.0) for k in range(4)])
            if pkg == "GHB":
                flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((3, 0, 9), 0.0, 50.0, *vals)], auxiliary=aux, pname="B")
            else:
                flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((3, 0, 9), 0.0, 50.0, -39.0, *vals)], auxiliary=aux, pname="B")
            flopy.mf6.ModflowGwtadv(gwt)
            flopy.mf6.ModflowGwtssm(gwt)
            go(sim)
            out[f"{pkg} flow into the model (m3/d), {label}"] = round(budget(ws, pkg)[0], 4)
    out["reading"] = ("With DENSITY or the species-named column the boundary is a sea-water column: its freshwater-equivalent head "
                      "at -35 m is 0.875 m, so much less water leaves than with a fresh-water stage of 0 m. A column with "
                      "another name gives exactly the no-aux result.")
    return out


def demo_b():
    """Column of sea water, top cell held at head 0: hydrostatic means head 0 in EVERY layer (head of the local fluid)."""
    sim, gwf, gwt, ws = base("b", 5, 1, 1.0, 10.0, c0=35.0, drhodc=25.0 / 35.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 0.0)])
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    go(sim)
    h = flopy.utils.HeadFile(str(ws / "f.hds")).get_data()[:, 0, 0]
    zc = -5.0 - 10.0 * np.arange(5)
    return {"MF6 heads of a hydrostatic sea-water column (m), layers 1-5": [round(float(v), 6) for v in h],
            "equivalent freshwater heads h + 0.025 (h - z) (m)": [round(float(v + 0.025 * (v - z)), 4) for v, z in zip(h, zc)],
            "reading": "A SEAWAT-style boundary would need the second row; MF6 needs the first (all zero)."}


def demo_c():
    """Uniform horizontal flow, fresh above and salt below at the inflow: thickness of the mixing zone at the outflow."""
    out = {}
    for label, kw in (("ATH2 0.05, ATV 1.0", dict(alh=1.0, ath1=1.0, ath2=0.05, atv=1.0)),
                      ("ATH2 1.0, ATV 0.05", dict(alh=1.0, ath1=1.0, ath2=1.0, atv=0.05)),
                      ("ATH1 1.0, ATV 0.05, ATH2 not given", dict(alh=1.0, ath1=1.0, atv=0.05)),
                      ("ATH1 0.05, ATV 1.0, ATH2 not given", dict(alh=1.0, ath1=0.05, atv=1.0))):
        sim, gwf, gwt, ws = base("c", 20, 40, 5.0, 1.0, perioddata=((4000.0, 40, 1.0),), tight_c=1e-9)
        chd = [((k, 0, 0), 1.0, 0.0 if k < 10 else 1.0) for k in range(20)] + [((k, 0, 39), 0.0, 0.0) for k in range(20)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD")
        flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
        flopy.mf6.ModflowGwtdsp(gwt, **kw)
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONCENTRATION")])
        go(sim)
        c = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data()[:, 0, 35]
        z = 0.5 + np.arange(20)
        w = np.interp(0.84, c, z) - np.interp(0.16, c, z)       # depth between the 16 % and 84 % concentrations
        out[f"mixing-zone thickness 175 m downstream (m), {label}"] = round(float(w), 2)
    out["reading"] = "The thickness follows ATH2: 8.4 m = 2 sqrt(2 ATH2 x) for ATH2 = 0.05 m, nearly the whole 20 m of the aquifer for ATH2 = 1 m. ATV has no influence; without ATH2 the thickness follows ATH1."
    return out


def demo_d():
    out = {}
    pd = ((1.0, 1, 1.0),) * 3
    sim, gwf, gwt, ws = base("d", 1, 10, 10.0, 10.0, perioddata=pd)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 0.0), ((0, 0, 9), 0.0)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 3), -10.0), ((0, 0, 6), -5.0)], 1: [((0, 0, 4), -1.0)]}, pname="WEL")
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=2, packagedata=[(0, 0.1, -10.0, 0.0, "THIEM", 1), (1, 0.1, -10.0, 0.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, 0, 2), 0.0, -10.0, -999.0, -999.0), (1, 0, (0, 0, 7), 0.0, -10.0, -999.0, -999.0)],
                            perioddata={0: [(0, "rate", -3.0), (1, "rate", -2.0)], 1: [(0, "rate", -0.5)]}, pname="MAW")
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    go(sim)
    out["WEL: period 1 lists two wells (-10, -5), period 2 lists one other well (-1), period 3 has no block; total WEL flow per period (m3/d)"] = [round(v, 3) for v in budget(ws, "WEL")]
    out["MAW: period 1 sets both wells (-3, -2), period 2 mentions only well 1 (-0.5), period 3 has no block; total MAW flow per period (m3/d)"] = [round(v, 3) for v in budget(ws, "MAW")]
    out["reading"] = "The WEL block of period 2 replaced the whole list (-1, not -16) and stayed in force in period 3; the MAW well that was not mentioned kept its rate (-2.5 = -0.5 - 2)."
    return out


def demo_e():
    """Brine (300 g/L, 2.6e-3 Pa s) flowing through a column under a fixed head difference; K is the fresh-water value."""
    out = {}
    for label, vsc in (("no VSC package", None), ("VSC, viscosities in Pa s, VISCREF 1.0e-3", dict(dviscdc=1.6e-3 / 300.0, viscref=1.0e-3)),
                       ("VSC, viscosities in Pa s, VISCREF not given", dict(dviscdc=1.6e-3 / 300.0)),
                       ("VSC, viscosities in mPa s, VISCREF not given", dict(dviscdc=1.6 / 300.0))):
        sim, gwf, gwt, ws = base("e", 1, 10, 10.0, 10.0, c0=300.0, vsc=vsc)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0, 300.0), ((0, 0, 9), 0.0, 300.0)], auxiliary=["CONCENTRATION"], pname="CHD")
        flopy.mf6.ModflowGwtadv(gwt)
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONCENTRATION")])
        go(sim)
        b = flopy.utils.CellBudgetFile(str(ws / "f.cbc"))
        q = b.get_data(text="CHD")[0]["q"]
        out[f"flow through the column (m3/d), {label}"] = round(float(q[q > 0].sum()), 5)
    out["reading"] = "Only with VISCREF = viscosity of fresh water in the unit used is the flow reduced by 2.6; with Pa s and the default VISCREF 1.0 the ratio is 1.0016."
    return out


def demo_f():
    sim, gwf, gwt, ws = base("f", 1, 10, 10.0, 10.0, perioddata=((100.0, 1, 1.0), (100.0, 1, 1.0)),
                             ats=[(0, 1.0, 1.0e-3, 10.0, 2.0, 5.0)])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0), ((0, 0, 9), 0.0)])
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    go(sim)
    kk = flopy.utils.HeadFile(str(ws / "f.hds")).get_kstpkper()
    return {"time steps in period 1 (listed in the ATS file: first step 1 d, doubling, at most 10 d)": sum(1 for k in kk if k[1] == 0),
            "time steps in period 2 (not listed; TDIS says 1 step)": sum(1 for k in kk if k[1] == 1),
            "reading": "The unlisted period runs with the TDIS step count: one step of 100 days."}


if __name__ == "__main__":
    res = {"A buy_boundary_density": demo_a(), "B head_of_local_fluid": demo_b(), "C ath2_not_atv": demo_c(),
           "D period_blocks": demo_d(), "E vsc_viscref": demo_e(), "F ats_listed_periods": demo_f()}
    shutil.rmtree(WS, ignore_errors=True)
    (HERE / "mf6_evidence.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
