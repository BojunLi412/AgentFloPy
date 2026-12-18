"""MPK09 reference: nitrate leaching through a layered vadose zone (UZF + UZT, GWF-GWT in one simulation)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LAND = 20.0
NUZ = 30                     # 30 layers of 0.5 m from 20.0 to 5.0 m
DZ = 0.5
WT = 6.2                     # water table held by GHB in the bottom layer
YR = 365.25
Q1 = 1.6e-3                  # infiltration 1.6 mm/d
PET = 0.6e-3                 # 0.6 mm/d
EXTDP = 1.5
C0 = 3.0                     # mg/L initial soil water & groundwater nitrate-N
C_LOAD, C_AFTER = 35.0, 8.0  # mg/L in infiltration
T_LOAD, T_END = 3.0, 20.0    # years
SANDY = dict(vks=0.6, thtr=0.06, thts=0.40, eps=4.0, extwc=0.08)
SILT = dict(vks=0.15, thtr=0.10, thts=0.43, eps=5.5, extwc=0.12)
THTI = {"sandy": 0.14, "silt": 0.24}


def soil(k):
    return "sandy" if k < 8 else "silt"      # upper 4 m sandy loam


def run(ws, trap=None, dt=2.0, nwavesets=40, ntrail=7):
    os.makedirs(ws, exist_ok=True)
    nlay = NUZ + 1
    botm = [LAND - DZ * (k + 1) for k in range(NUZ)] + [0.0]
    per = [(T_LOAD * YR, int(round(T_LOAD * YR / dt)), 1.0),
           ((T_END - T_LOAD) * YR, int(round((T_END - T_LOAD) * YR / dt)), 1.0)]
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=per)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON")
    ims_f = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="complex",
                                 outer_dvclose=1e-7, inner_dvclose=1e-9, linear_acceleration="bicgstab")
    sim.register_ims_package(ims_f, ["gwf"])
    flopy.mf6.ModflowGwfdis(g, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=LAND, botm=botm)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=[(SANDY if soil(k) == "sandy" else SILT)["vks"] for k in range(NUZ)] + [5.0])
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.3, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=WT)
    flopy.mf6.ModflowGwfghb(g, stress_period_data=[((nlay - 1, 0, 0), WT, 100.0)])
    pk = []
    nuz = NUZ if trap != "uzf_top_layer_only" else 1
    for k in range(nuz):
        s = SANDY if soil(k) == "sandy" else SILT
        ivc = k + 1 if (k < nuz - 1) else -1
        pk.append((k, (k, 0, 0), 1 if k == 0 else 0, ivc, 0.05, s["vks"], s["thtr"], s["thts"], THTI[soil(k)], s["eps"]))
    pd = []
    for k in range(nuz):
        s = SANDY if soil(k) == "sandy" else SILT
        pd.append((k, Q1 if k == 0 else 0.0, PET if k == 0 else 0.0, EXTDP, s["extwc"], 0.0, 0.0, 0.0))
    flopy.mf6.ModflowGwfuzf(g, pname="uzf", nuzfcells=nuz, ntrailwaves=ntrail, nwavesets=nwavesets, packagedata=pk,
                            perioddata={0: pd}, simulate_et=True, unsat_etwc=True,
                            save_flows=True, budget_filerecord="gwf.uzf.cbc")
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---- transport ----
    t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims_t = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="complex",
                                 outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="bicgstab")
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(t, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=LAND, botm=botm)
    flopy.mf6.ModflowGwtic(t, strt=C0)
    flopy.mf6.ModflowGwtadv(t, scheme="upstream")
    flopy.mf6.ModflowGwtmst(t, porosity=0.35)
    flopy.mf6.ModflowGwtssm(t)
    c_in = [C_LOAD, C_AFTER]
    if trap == "no_infiltration_conc":
        c_in = None
    uzet_c = 1.0e6                       # passive uptake: ET removes nitrate at the soil-water concentration
    if trap == "uzet_default":
        uzet_c = None
    per_t = {}
    for p in range(2):
        recs = []
        if c_in is not None:
            recs.append((0, "INFILTRATION", c_in[p]))
        if uzet_c is not None:
            for k in range(nuz):                  # all UZT cells (ET only occurs within the top 1.5 m)
                recs.append((k, "UZET", uzet_c))
        if recs:
            per_t[p] = recs
    flopy.mf6.ModflowGwtuzt(t, pname="uzf", flow_package_name="uzf", packagedata=[(k, C0) for k in range(nuz)],
                            uztperioddata=per_t if per_t else None, save_flows=True,
                            budget_filerecord="gwt.uzt.cbc", concentration_filerecord="gwt.uzt.ucn")
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "mf6 failed"
    gcb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    tcb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwt.uzt.cbc"))
    times = np.array(gcb.get_times())
    q = np.array([float(np.sum(x["q"])) for x in gcb.get_data(text="UZF-GWRCH")])
    m = np.array([-float(np.sum(x["q"])) for x in tcb.get_data(text="GWF")])
    assert len(q) == len(times) == len(m)
    c = np.where(q > 1e-12, m / np.maximum(q, 1e-30), np.nan)
    ty = (times - 0.5 * dt) / YR          # step midpoints, years
    thr = 10.0
    idx = np.where(c >= thr)[0]
    if len(idx):
        i = idx[0]
        t10 = float(ty[i - 1] + (thr - c[i - 1]) / (c[i] - c[i - 1]) * (ty[i] - ty[i - 1])) if i > 0 else float(ty[0])
    else:
        t10 = float("nan")
    load = float(np.nansum(np.where(np.isfinite(c), m, 0.0)) * dt)      # g over 1 m2 (mg/L*m3 = g)
    return {"time_recharge_exceeds_10mgL_yr": t10, "nitrate_load_to_water_table_kg_per_ha": load * 10.0,
            "_peak": float(np.nanmax(c))}, (ty, c, q)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans, (ty, c, q) = run(os.path.join(here, "run"))
    print(ans, "q_end", q[-1], "c_end", c[-1])
    ans = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
