"""Minimal evidence for the BUY / DSP mf6_behavior traps of XPS02 (and XPS06).
A. Vertical coastal section (80 x 20 cells, aquifer initially fresh, 40 yr, TVD): toe of the 0.5-seawater line
   for different sea-boundary set-ups:
     A1 CHD at sea level (hydraulic head 0) + CNC seawater ............ correct MF6 set-up
     A2 CHD with SEAWAT equivalent-freshwater heads + CNC .............. overpressure -> toe too far inland
     A3 CHD at sea level, seawater only via the SSM auxiliary .......... CHD cells keep their own (fresh) density
     A4 GHB at sea level, aux CONCENTRATION (= BUY species) ............ correct
     A5 GHB at sea level, aux SALINITY (not the BUY species name) ...... BUY treats the sea as fresh water
B. Deep brine GHB 40 m below the model base (point-water head of the brine at z_b):
     B1 point-water head + ELEVATION = z_b .............................. correct
     B2 point-water head, no ELEVATION (cell centre used) .............. different exchange
     B3 equivalent-freshwater head + ELEVATION ......................... overpressure
     B4 point-water head + ELEVATION, aux not named like the BUY species  boundary fluid treated as fresh
C. Vertical spreading of a horizontal plume: ATH1 only / ATH2 = 0.02 / ATV = 0.02.
Run: python evidence_buy_boundaries.py -> evidence_buy_boundaries.txt"""
import os
import shutil

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def _sim(ws):
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    return sim


def section(tag, sea, cnc=True, aux="CONCENTRATION"):
    NL, NC, DZ, DX, CS = 20, 80, 2.5, 12.5, 35.0
    ws = os.path.join(HERE, "evA_" + tag)
    sim = _sim(ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(365.25 * 40, 480, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex",
                                linear_acceleration="bicgstab")
    sim.register_solution_package(imsf, ["gwf"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="gwt.ims", complexity="complex",
                                linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["gwt"])
    botm = [-(k + 1) * DZ for k in range(NL)]
    zc = np.array([-(k + 0.5) * DZ for k in range(NL)])
    for m, cls in ((gwf, flopy.mf6.ModflowGwfdis), (gwt, flopy.mf6.ModflowGwtdis)):
        cls(m, nlay=NL, nrow=1, ncol=NC, delr=DX, delc=1.0, top=0.0, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=20.0, k33=2.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfbuy(gwf, nrhospecies=1, packagedata=[(0, 0.7, 0.0, "gwt", "CONCENTRATION")])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, 0, 0), 1.5 / NL, 0.0] for k in range(NL)],
                            auxiliary=["CONCENTRATION"], pname="WEL")
    rhos = 1000.0 + 0.7 * CS
    srcs = [("WEL", "AUX", "CONCENTRATION")]
    if sea.startswith("chd"):
        hd = (lambda z: 0.0) if sea == "chd_hydraulic" else (lambda z: -z * (rhos - 1000.0) / 1000.0)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, 0, NC - 1), hd(zc[k]), CS] for k in range(NL)],
                                auxiliary=["CONCENTRATION"], pname="SEA")
        srcs.append(("SEA", "AUX", "CONCENTRATION"))
    else:
        cond = 20.0 * DZ / (DX / 2) * 100
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(k, 0, NC - 1), 0.0, cond, CS] for k in range(NL)],
                                auxiliary=[aux], pname="SEA")
        srcs.append(("SEA", "AUX", aux))
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5, diffc=8.64e-5)
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    if cnc and sea.startswith("chd"):
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(k, 0, NC - 1), CS] for k in range(NL)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="c.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = flopy.utils.HeadFile(os.path.join(ws, "c.ucn"), text="CONCENTRATION").get_data()[-1, 0, :]
    xc = (np.arange(NC) + 0.5) * DX
    idx = np.where(c >= CS / 2)[0]
    if len(idx) == 0:
        return 0.0
    j = idx[0]
    x = xc[j] if j == 0 else xc[j - 1] + (CS / 2 - c[j - 1]) / (c[j] - c[j - 1]) * DX
    return NC * DX - x


def brine(tag, head="pointwater", elev=True, aux="CONCENTRATION"):
    NL, NC, DZ, DX, CB = 12, 40, 5.0, 25.0, 100.0
    rhob = 1000.0 + 0.7 * CB
    ws = os.path.join(HERE, "evB_" + tag)
    sim = _sim(ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims", complexity="complex")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=NL, nrow=1, ncol=NC, delr=DX, delc=1.0, top=0.0,
                            botm=[-(k + 1) * DZ for k in range(NL)])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, k33=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=2.0)
    flopy.mf6.ModflowGwfbuy(gwf, nrhospecies=1, packagedata=[(0, 0.7, 0.0, "gwt", "CONCENTRATION")])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, 0, 0), 2.0] for k in range(NL)] +
                            [[(k, 0, NC - 1), 2.0] for k in range(NL)])
    zb, hf = -100.0, 2.5
    hp = zb + (hf - zb) * 1000.0 / rhob
    hb = hp if head == "pointwater" else hf
    cond = 0.001 * DX / 40.0
    recs = [[(NL - 1, 0, j), hb, cond, CB] + ([zb] if elev else []) for j in range(1, NC - 1)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=recs, auxiliary=[aux] + (["ELEVATION"] if elev else []),
                            pname="BRINE")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="g.cbc", saverecord=[("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")       # fresh aquifer, 1-day run: only supplies densities
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="gwt.ims", linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=NL, nrow=1, ncol=NC, delr=DX, delc=1.0, top=0.0,
                            botm=[-(k + 1) * DZ for k in range(NL)])
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("BRINE", "AUX", aux)])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    if not ok:
        return None
    q = flopy.utils.CellBudgetFile(os.path.join(ws, "g.cbc")).get_data(text="GHB")[0]["q"]
    return float(q.sum())


def dsp(tag, **kw):
    ws = os.path.join(HERE, "evC_" + tag)
    sim = _sim(ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(200.0, 100, 1.0)])
    g = flopy.mf6.ModflowGwf(sim, modelname="g")
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="g.ims")
    sim.register_solution_package(imsf, ["g"])
    bot = [20.0 - (k + 1) for k in range(20)]
    flopy.mf6.ModflowGwfdis(g, nlay=20, nrow=1, ncol=60, delr=2.0, delc=1.0, top=20.0, botm=bot)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(k, 0, 0), 10.6, 0.0] for k in range(20)] +
                            [[(k, 0, 59), 10.0, 0.0] for k in range(20)], auxiliary=["CONCENTRATION"], pname="CHD")
    t = flopy.mf6.ModflowGwt(sim, modelname="t")
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="t.ims", linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["t"])
    flopy.mf6.ModflowGwtdis(t, nlay=20, nrow=1, ncol=60, delr=2.0, delc=1.0, top=20.0, botm=bot)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3)
    flopy.mf6.ModflowGwtadv(t, scheme="tvd")
    flopy.mf6.ModflowGwtdsp(t, alh=2.0, ath1=0.2, **kw)
    flopy.mf6.ModflowGwtcnc(t, stress_period_data=[[(k, 0, 3), 100.0] for k in (2, 3)])
    flopy.mf6.ModflowGwtssm(t, sources=[("CHD", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="g", exgmnameb="t")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    return float(flopy.utils.HeadFile(os.path.join(ws, "t.ucn"), text="CONCENTRATION").get_data()[12, 0, 33])


if __name__ == "__main__":
    L = ["A. toe of the 0.5-seawater line after 40 yr (m from the coast):"]
    for tag, kw in [("A1_chd_hydraulic_cnc", dict(sea="chd_hydraulic")),
                    ("A2_chd_freshwater_cnc", dict(sea="chd_freshwater")),
                    ("A3_chd_hydraulic_ssm_only", dict(sea="chd_hydraulic", cnc=False)),
                    ("A4_ghb_aux_CONCENTRATION", dict(sea="ghb")),
                    ("A5_ghb_aux_SALINITY", dict(sea="ghb", aux="SALINITY"))]:
        L.append(f"   {tag:28s} {section(tag, **kw):8.1f}")
    L.append("B. net GHB flow of a deep brine boundary (m3/d per m; + = into the aquifer):")
    for tag, kw in [("B1_pointwater_elev", dict()), ("B2_pointwater_noelev", dict(elev=False)),
                    ("B3_freshwater_elev", dict(head="freshwater")), ("B4_aux_TDS", dict(aux="TDS"))]:
        L.append(f"   {tag:28s} {brine(tag, **kw)}")
    L.append("C. concentration 9 m below the source level, 60 m downstream:")
    for tag, kw in [("C1_ath1_only", dict()), ("C2_ath2_0.02", dict(ath2=0.02)), ("C3_atv_0.02", dict(atv=0.02))]:
        L.append(f"   {tag:28s} {dsp(tag, **kw):.3e}")
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(HERE, "evidence_buy_boundaries.txt"), "w") as f:
        f.write(txt + "\n")
