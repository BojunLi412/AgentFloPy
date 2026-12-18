"""HSP01 reference: coastal infiltration gallery salinisation (GWF + GWT + BUY, vertical cross-section per metre of coast).
Period 1: 30-yr pre-development spin-up from a seawater-filled aquifer (steady wedge). Period 2: 20 yr of gallery pumping.
Answers in chloride: Cl = TDS * 19.4/35."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, ZTOP, ZBOT = 600.0, -2.0, -42.0
K_H, K_V = 30.0, 6.0
POR, AL, AT, DM = 0.30, 2.5, 0.25, 1.0e-9 * 86400.0
Q_IN = 27.8e-3 * 86400.0 / 1000.0          # 27.8 L/s per km of coast -> m3/d per m
CS, RHO_S, CL_S = 35.0, 1025.0, 19.4        # seawater TDS g/L, density, chloride g/L
DRHODC = (RHO_S - 1000.0) / CS
X_GAL, Z_GAL = 420.0, (-14.0, -20.0)
Q_GAL = 1.2                                 # m3/d per m of gallery
SPIN_YR, PUMP_YR = 30.0, 20.0
CL_LIMIT = 250.0                            # mg/L chloride


def run(ws, dx=5.0, dz=1.0, dt=15.0, sea_head="hydraulic", ssm_sea=True, spinup=True, ic=CS, scheme="tvd"):
    ncol, nlay = int(round(LX / dx)), int(round((ZTOP - ZBOT) / dz))
    botm = ZTOP - dz * np.arange(1, nlay + 1)
    zc = ZTOP - dz * (np.arange(nlay) + 0.5)
    yr = 365.25
    per = []
    if spinup:
        per.append((SPIN_YR * yr, int(round(SPIN_YR * yr / dt)), 1.0))
    per.append((PUMP_YR * yr, int(round(PUMP_YR * yr / dt)), 1.0))
    ip = len(per) - 1
    sim = flopy.mf6.MFSimulation(sim_name="hsp01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(per), perioddata=per)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwf.ims")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_H, k33=K_V, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, transient=True)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, DRHODC, 0.0, "gwt", "TDS")])
    chd = []
    for k in range(nlay):
        h = 0.0 if sea_head == "hydraulic" else -(RHO_S - 1000.0) / 1000.0 * zc[k]
        chd.append([(k, 0, ncol - 1), h, CS])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TDS"], pname="sea")
    inflow = [[(k, 0, 0), Q_IN * dz / (ZTOP - ZBOT), 0.0] for k in range(nlay)]
    jg = int(X_GAL // dx)
    kg = [k for k in range(nlay) if Z_GAL[1] < zc[k] < Z_GAL[0]]
    gal = [[(k, 0, jg), -Q_GAL / len(kg), 0.0] for k in kg]
    wel = {ip: inflow + gal}
    if spinup:
        wel[0] = inflow
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["TDS"], pname="wells")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwt.ims")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=ic)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, atv=AT, diffc=DM)
    src = [("wells", "AUX", "TDS")] + ([("sea", "AUX", "TDS")] if ssm_sea else [])
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    obs = [(f"g{k}", "concentration", (k, 0, jg)) for k in kg]
    flopy.mf6.ModflowUtlobs(gwt, continuous={"gal.csv": obs})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    o = np.genfromtxt(os.path.join(ws, "gal.csv"), delimiter=",", names=True)
    t0 = SPIN_YR * yr if spinup else 0.0
    m = o["time"] > t0 + 1e-6
    t = (o["time"][m] - t0) / yr
    cols = [n for n in o.dtype.names if n != "time"]
    c_tds = np.mean([o[c][m] for c in cols], axis=0)            # equal draw from each screened layer
    cl = c_tds * CL_S / CS * 1000.0                              # mg/L chloride
    tt = np.concatenate([[0.0], t])
    cc = np.concatenate([[cl[0]], cl])
    out = {"chloride_pumped_year10_mg_per_L": float(np.interp(10.0, tt, cc))}
    if cc.max() >= CL_LIMIT:
        i = int(np.argmax(cc >= CL_LIMIT))
        out["time_chloride_exceeds_250_yr"] = float(np.interp(CL_LIMIT, cc[i - 1:i + 1], tt[i - 1:i + 1])) if i > 0 else 0.0
    else:
        out["time_chloride_exceeds_250_yr"] = float("inf")
    # extra diagnostics for the trap runs
    tds_mg = c_tds * 1000.0
    i = int(np.argmax(tds_mg >= CL_LIMIT)) if tds_mg.max() >= CL_LIMIT else None
    out["_time_tds_exceeds_250_yr"] = float(np.interp(CL_LIMIT, tds_mg[i - 1:i + 1], t[i - 1:i + 1])) if i else None
    out["_tds_year10_mg_per_L"] = float(np.interp(10.0, t, tds_mg))
    cb = np.array([o[c][m] for c in cols])[-1] * CL_S / CS * 1000.0
    out["_bottom_cell_cl_year10"] = float(np.interp(10.0, t, o[cols[-1]][m] * CL_S / CS * 1000.0))
    i2 = np.argmax(o[cols[-1]][m] * CL_S / CS * 1000.0 >= CL_LIMIT)
    out["_bottom_cell_time250"] = float(t[i2])
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
