"""HPK09 reference: branched SFR network (bifurcation, diversion, effluent) with SFT nitrate transport
fed by groundwater discharge (GWF + GWT with SSM), long-term (steady) concentrations."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
DX, NROW, NCOL = 50.0, 60, 50
K, TOP, BOT = 12.0, 40.0, 0.0
RCH_MYR = 0.5                 # m/yr irrigation-return + rain recharge
C_RCH_NO3 = 45.0              # mg/L as NO3
C_GHB_N = 2.0                 # mg/L as N, regional inflow from the west
GHB_H, GHB_C = 27.0, 50.0     # m, m2/d per boundary cell
CHD_S = 17.0                  # m along south edge
Q_UP, C_UP = 0.6, 1.2         # m3/s, mg/L N
Q_WW, C_WW = 0.12, 18.0       # WWTP effluent, m3/s, mg/L N
FR_E = 0.35                   # share of flow into east branch at bifurcation
FR_DITCH = 0.25               # fraction of west-branch flow diverted to the ditch
N_TO_NO3 = 62.004 / 14.007
W, MAN, RBTH, RHK, SL = 8.0, 0.035, 0.5, 0.8, 0.001


def network():
    """List of reaches: (name, row, col, upstream list, rtp). 0-based rows/cols."""
    R = []
    z0 = 24.0
    dz = DX * SL
    for i in range(15):                                   # main stem M1..M15
        R.append((f"M{i+1}", i, 24, z0 - i * dz))
    for i in range(12):                                   # west branch W1..W12, east branch E1..E12
        R.append((f"W{i+1}", 15 + i, 21, z0 - (15 + i) * dz))
    for i in range(12):
        R.append((f"E{i+1}", 15 + i, 28, z0 - (15 + i) * dz))
    for i in range(20):                                   # below confluence C1..C20
        R.append((f"C{i+1}", 27 + i, 24, z0 - (27 + i) * dz))
    R.append(("D1", 21, 19, z0 - 21 * dz))                # irrigation ditch (lined)
    return R


def run(ws, trap=None, nyears=200, steps_per_year=2, scheme="UPSTREAM"):
    R = network()
    idx = {r[0]: n for n, r in enumerate(R)}
    up = {n: [] for n in range(len(R))}
    def link(a, b):
        up[idx[b]].append(idx[a])
    for i in range(14): link(f"M{i+1}", f"M{i+2}")
    link("M15", "W1"); link("M15", "E1")
    for i in range(11): link(f"W{i+1}", f"W{i+2}"); link(f"E{i+1}", f"E{i+2}")
    link("W12", "C1"); link("E12", "C1")
    for i in range(19): link(f"C{i+1}", f"C{i+2}")
    link("W6", "D1")
    down = {n: [] for n in range(len(R))}
    for b, us in up.items():
        for a in us:
            down[a].append(b)
    ustrf = {n: 1.0 for n in range(len(R))}
    ustrf[idx["W1"]] = 1.0 - FR_E; ustrf[idx["E1"]] = FR_E; ustrf[idx["D1"]] = 0.0
    pd, cd = [], []
    for n, (nm, r, c, z) in enumerate(R):
        con = [n] + up[n] + [-d for d in down[n]]
        rhk = 0.0 if nm == "D1" else RHK
        pd.append((n, (0, r, c), DX, W if nm != "D1" else 2.0, SL, z, RBTH, rhk, MAN,
                   len(con) - 1, ustrf[n], 1 if nm == "W6" else 0))
        cd.append(con)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1,
                          perioddata=[(nyears * 365.25, int(nyears * steps_per_year), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                outer_maximum=300, inner_maximum=300, filename="gwf.ims")
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX,
                            top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    crch = C_RCH_NO3 if trap == "no3_not_converted" else C_RCH_NO3 / N_TO_NO3
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH_MYR / 365.25, auxiliary=["CONCENTRATION"],
                             aux={0: [crch]}, pname="RCH-1")
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["CONCENTRATION"], pname="GHB-1",
                            stress_period_data=[((0, i, 0), GHB_H, GHB_C, C_GHB_N) for i in range(NROW)])
    flopy.mf6.ModflowGwfchd(gwf, pname="CHD-1", stress_period_data=[((0, NROW - 1, j), CHD_S) for j in range(NCOL)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    kw = {} if trap == "no_time_conversion" else {"time_conversion": 86400.0}
    sfr_pd = [(idx["M1"], "INFLOW", Q_UP * 86400.0), (idx["E4"], "INFLOW", Q_WW * 86400.0),
              (idx["W6"], "DIVERSION", 0, FR_DITCH)]
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=len(R), packagedata=pd, connectiondata=cd,
                            diversions=[(idx["W6"], 0, idx["D1"], "FRACTION")], perioddata=sfr_pd,
                            stage_filerecord="gwf.stg", budget_filerecord="gwf.sfr.cbc", **kw)
    # ---- transport
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", outer_dvclose=1e-8, inner_dvclose=1e-10,
                                outer_maximum=50, inner_maximum=300, filename="gwt.ims")
    sim.register_solution_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, length_units="meters", nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX,
                            top=TOP, botm=BOT)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    src = [("GHB-1", "AUX", "CONCENTRATION")]
    if trap != "rch_missing_ssm":
        src.append(("RCH-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    sft_pd = [(idx["E4"], "INFLOW", C_WW)]
    if trap != "sft_upstream_conc_missing":
        sft_pd.append((idx["M1"], "INFLOW", C_UP))
    flopy.mf6.ModflowGwtsft(gwt, flow_package_name="SFR-1", boundnames=False,
                            packagedata=[(n, 0.0) for n in range(len(R))], reachperioddata=sft_pd,
                            concentration_filerecord="gwt.sft.ucn", budget_filerecord="gwt.sft.cbc", pname="SFT-1")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.sfr.cbc"))
    fja = cb.get_data(text="FLOW-JA-FACE")[-1]
    g = idx["C10"]
    m = (fja["node"] == g + 1) & (fja["node2"] == g + 2)
    qg = -float(fja["q"][m][0]) / 86400.0
    m = (fja["node"] == idx["D1"] + 1) & (fja["node2"] == idx["W6"] + 1)
    qd = float(fja["q"][m][0]) / 86400.0
    c = flopy.utils.HeadFile(os.path.join(ws, "gwt.sft.ucn"), text="CONCENTRATION").get_data().ravel()
    gw = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION").get_data()[0]
    return {"gauge_flow_m3_per_s": qg, "gauge_nitrate_mgN_per_L": float(c[g]),
            "ditch_load_kgN_per_d": qd * 86400.0 * float(c[idx["W6"]]) / 1000.0,
            "_ditch_q": qd, "_c_W6": float(c[idx["W6"]]), "_gw_mean": float(gw.mean())}


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(clean(ans), open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
