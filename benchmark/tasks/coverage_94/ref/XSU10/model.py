"""XSU10 reference: late-summer temperature, flow and excess heat load of Linton Brook at the gauge, and their
scaled sensitivities to five parameters.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
The delivered flow model (inputs/XSU10/model) is loaded with flopy; a GWE model with SFE (brook), UZE (soil zone)
and MVE (mover) is added and the simulation is run in a temporary folder. Units: metres, days, joules, degrees C.
"""
from __future__ import annotations

import csv
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XSU10"
GAUGE_REACH = 38                    # 1-based
T_REF = 16.0                        # C, trout threshold
W_TO_JD = 86400.0
PARS = ["streambed_k", "streambed_kt", "t_irrigation", "t_inflow"]


def read_thermal():
    with open(INP / "thermal_inputs.csv") as f:
        rows = list(csv.DictReader(f))
    v = [float(r["value"]) for r in rows]
    keys = ["t_init", "t_brook_init", "t_hillslope", "t_inflow", "t_drains", "t_rain", "t_irrigation", "porosity", "rho_s", "cp_s",
            "rho_w", "cp_w", "kt_w", "kt_s", "alpha_l", "alpha_t", "streambed_kt", "streambed_thickness"]
    assert len(v) == len(keys)
    return dict(zip(keys, v))


def simulate(mult: dict | None = None, *, uze_temps: str = "all", runoff_temp: bool = True, w_to_jd: float = W_TO_JD,
             ghb_temp: bool = True, nstp_mult: int = 1, scheme: str = "TVD", flow_dvclose: float | None = None,
             dt_fields: float = 0.0, keep: str | None = None) -> dict:
    mult = mult or {}
    th = read_thermal()
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="xsu10_"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("linton")
    if nstp_mult != 1:
        pd_ = sim.tdis.perioddata.get_data()
        sim.tdis.perioddata = [(float(p[0]), int(p[1]) * (nstp_mult if i > 0 else 1), 1.0) for i, p in enumerate(pd_)]
    if flow_dvclose is not None:
        fims = sim.get_package("linton.ims")
        fims.outer_dvclose = flow_dvclose
        fims.inner_dvclose = flow_dvclose / 10.0
    nrow, ncol = gwf.dis.nrow.get_data(), gwf.dis.ncol.get_data()
    top, botm = gwf.dis.top.array, gwf.dis.botm.array
    d = float(gwf.dis.delr.array[0])
    sfr, uzf = gwf.get_package("BROOK"), gwf.get_package("SOIL")
    # --- flow parameters
    if "streambed_k" in mult:
        pk = sfr.packagedata.get_data()
        pk["rhk"] = pk["rhk"] * mult["streambed_k"]
        sfr.packagedata = pk
    if "soil_vks" in mult:
        pk = uzf.packagedata.get_data()
        pk["vks"] = pk["vks"] * mult["soil_vks"]
        uzf.packagedata = pk
    # hillslope inflow temperature: auxiliary variable of the GHB package for SSM
    ghb = gwf.get_package("HILLSLOPE")
    g0 = ghb.stress_period_data.get_data(0)
    gwf.remove_package("HILLSLOPE")
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["TEMPERATURE"], pname="HILLSLOPE", filename="linton.ghb",
                            stress_period_data=[(tuple(r["cellid"]), float(r["bhead"]), float(r["cond"]), th["t_hillslope"]) for r in g0])
    sfr.obs.initialize(filename="linton.sfr.obs", digits=12,
                       continuous={"gauge_q.csv": [("q", "downstream-flow", (GAUGE_REACH - 1,)), ("frommvr", "from-mvr", (GAUGE_REACH - 1,))]})
    # --- heat transport model
    gwe = flopy.mf6.ModflowGwe(sim, modelname="heat", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-3, "STRICT"],
                               outer_maximum=300, inner_maximum=300, linear_acceleration="BICGSTAB", filename="heat.ims")
    sim.register_ims_package(ims, ["heat"])
    flopy.mf6.ModflowGwedis(gwe, length_units="METERS", nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    ic_gwe = flopy.mf6.ModflowGweic(gwe, strt=th["t_init"])
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGwecnd(gwe, alh=th["alpha_l"], ath1=th["alpha_t"], ktw=th["kt_w"] * w_to_jd, kts=th["kt_s"] * w_to_jd)
    flopy.mf6.ModflowGweest(gwe, porosity=th["porosity"], heat_capacity_water=th["cp_w"], density_water=th["rho_w"],
                            heat_capacity_solid=th["cp_s"], density_solid=th["rho_s"])
    flopy.mf6.ModflowGwessm(gwe, sources=[("HILLSLOPE", "AUX", "TEMPERATURE")] if ghb_temp else None)
    # brook: SFE with inflow and runoff (tile drain) temperatures and conduction through the streambed
    nreach = sfr.nreaches.get_data()
    kt_bed = th["streambed_kt"] * mult.get("streambed_kt", 1.0) * w_to_jd
    sfe_pk = [(r, th["t_brook_init"], kt_bed, th["streambed_thickness"]) for r in range(nreach)]
    sp0 = sfr.perioddata.get_data(0)
    t_in = th["t_inflow"] * mult.get("t_inflow", 1.0)
    sfe_sp = []
    for r in sp0:
        kind = str(r[1]).upper()
        if kind == "INFLOW":
            sfe_sp.append((int(r[0]), "INFLOW", t_in))
        elif kind == "RUNOFF" and runoff_temp:
            sfe_sp.append((int(r[0]), "RUNOFF", th["t_drains"]))
    assert sum(1 for r in sp0 if str(r[1]).upper() == "RUNOFF") == 2
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="BROOK", packagedata=sfe_pk, reachperioddata={0: sfe_sp}, pname="BROOKT",
                            filename="heat.sfe")
    gwe.get_package("BROOKT").obs.initialize(filename="heat.sfe.obs", digits=12,
                                             continuous={"gauge_t.csv": [("t", "temperature", (GAUGE_REACH - 1,)),
                                                                         ("eout", "ext-outflow", (nreach - 1,))]})
    # soil zone: UZE with the temperature of the infiltrating water (rain everywhere in period 1; irrigation on the fields in 2)
    nuzf = uzf.nuzfcells.get_data()
    u0, u1 = uzf.perioddata.get_data(0), uzf.perioddata.get_data(1)
    f0 = np.array([float(v) for v in u0["finf"]]); f1 = np.array([float(v) for v in u1["finf"]])
    rain = float(f0.min())
    irrigated = f1 > rain * 1.5
    assert irrigated.sum() == 8 * 23 and nuzf == 14 * 40
    t_irr = th["t_irrigation"] * mult.get("t_irrigation", 1.0)
    if uze_temps == "all":
        up0 = [(k, "INFILTRATION", th["t_rain"]) for k in range(nuzf)]
        up1 = [(k, "INFILTRATION", t_irr) for k in range(nuzf) if irrigated[k]]
    elif uze_temps == "none":           # trap: no infiltration temperatures at all (0 C)
        up0, up1 = [], []
    uze_strt = [th["t_init"] + (dt_fields if irrigated[k] else 0.0) for k in range(nuzf)]
    if dt_fields:      # verification only: initial temperature of soil and aquifer under the fields shifted
        t0 = np.full((1, nrow, ncol), th["t_init"])
        for k, r in enumerate(uzf.packagedata.get_data()):
            if irrigated[k]:
                t0[tuple(r["cellid"])] += dt_fields
        ic_gwe.strt = t0
    flopy.mf6.ModflowGweuze(gwe, flow_package_name="SOIL", packagedata=[(k, uze_strt[k]) for k in range(nuzf)],
                            uzeperioddata={0: up0, 1: up1} if up0 else None, pname="SOILT", filename="heat.uze")
    flopy.mf6.ModflowGwemve(gwe, filename="heat.mve")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="heat.ucn", budget_filerecord="heat.cbc",
                           saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="linton", exgmnameb="heat", filename="linton.gwfgwe")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    q = np.genfromtxt(ws / "gauge_q.csv", delimiter=",", names=True)
    tt = np.genfromtxt(ws / "gauge_t.csv", delimiter=",", names=True)
    t = q["time"]
    dt = np.diff(np.concatenate([[0.0], t]))
    irr = t > 1.0 + 1e-9                      # the 90 irrigation days (time steps of stress period 2)
    qg = -q["Q"]                              # m3/d, downstream-flow is negative (leaves the reach)
    rho_c = th["rho_w"] * th["cp_w"]
    e_excess = float((qg[irr] * rho_c * (tt["T"][irr] - T_REF) * dt[irr]).sum() / 1e9)
    e_abs = float((qg[irr] * rho_c * tt["T"][irr] * dt[irr]).sum() / 1e9)       # relative to 0 C (trap)
    T = flopy.utils.HeadFile(ws / "heat.ucn", text="TEMPERATURE").get_data()[0]
    out = dict(t_gauge=float(tt["T"][-1]), q_gauge=float(qg[-1] / 86.4), e_excess=e_excess, e_abs=e_abs,
               t_cell_under_gauge=float(T[7, GAUGE_REACH - 1]), t_aq_min=float(T.min()), t_aq_max=float(T.max()),
               from_mvr_last=float(q["FROMMVR"][-1]), q_series=[float(v / 86.4) for v in qg], t_series=[float(v) for v in tt["T"]])
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def sensitivities(frac: float = 0.01, **kw) -> dict:
    base = simulate(**kw)
    res = {"base": base}
    for p in PARS:
        r = simulate({p: 1.0 + frac}, **kw)
        res[p] = {k: (r[k] - base[k]) / frac for k in ("t_gauge", "q_gauge", "e_excess", "e_abs", "t_cell_under_gauge")}
    return res


def answer_from(res: dict, ekey: str = "e_excess", tkey: str = "t_gauge", qsign: float = 1.0, qfac: float = 1.0) -> dict:
    """qsign = -1 reproduces the raw (negative) SFR outflow; qfac a wrong flow unit (both for trap runs only)."""
    b = res["base"]
    if qsign != 1.0 or qfac != 1.0:
        a = answer_from(res, ekey, tkey)
        for k in ("q_gauge_Ls", "css_q_streambedk_Ls"):
            a[k] *= qsign * qfac
        for k in ("excess_heat_GJ", "css_excess_inflowtemp_GJ"):
            a[k] *= qsign
        return a
    return {"t_gauge_C": b[tkey], "q_gauge_Ls": b["q_gauge"], "excess_heat_GJ": b[ekey],
            "css_t_streambedk_K": res["streambed_k"][tkey], "css_t_bedconductivity_K": res["streambed_kt"][tkey],
            "css_t_irrigationtemp_K": res["t_irrigation"][tkey], "css_q_streambedk_Ls": res["streambed_k"]["q_gauge"],
            "css_excess_inflowtemp_GJ": res["t_inflow"][ekey]}


if __name__ == "__main__":
    t0 = time.time()
    res = sensitivities()
    ans = answer_from(res)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1))
    b = res["base"]
    print("base", {k: (round(v, 4) if not isinstance(v, list) else None) for k, v in b.items()})
    print("q series", np.round(b["q_series"][::4], 1)); print("t series", np.round(b["t_series"][::4], 3))
    for p in PARS:
        print(p, {k: round(v, 4) for k, v in res[p].items()})
    print("runtime_s", round(time.time() - t0, 1))
