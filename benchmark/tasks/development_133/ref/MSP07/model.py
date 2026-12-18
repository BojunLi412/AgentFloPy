"""MSP07 reference: plume crossing from a fine site model (A, 10 m) into a coarser downgradient model (B, 20 m).
GWF-GWF + GWT-GWT exchanges, linear sorption, first-order decay in the dissolved phase only."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TOP, BOT = 10.0, -5.0
K, POR = 60.0, 0.30
H_W, H_E = 14.0, 9.0                 # CHD at the west edge of A and the east edge of B (both above top -> confined)
RHOB, KD = 1.70, 0.2                 # g/cm3, mL/g  -> product dimensionless, use 1700 kg/m3 with 0.5e-3 m3/kg
HALF = 2.0 * 365.25                  # d, dissolved phase only
RCH_SPILL, C_SPILL = 0.30 / 365.25, 100.0   # 300 mm/yr leachate at 100 mg/L over the spill footprint
SPILL = (100.0, 130.0, 170.0, 200.0)       # x0, x1, y0, y1 in m (model A coordinates = global)
WELL = (1110.0, 210.0, 8.0)          # x, y (global), L/s, in model B
YEARS = 10.0


def run(ws, gwtgwt=True, rhob=RHOB * 1000.0, kd=KD * 1.0e-3, decay_sorbed=0.0, dt=5.0, xt3d_off=False):
    lam = np.log(2.0) / HALF
    tend = YEARS * 365.25
    sim = flopy.mf6.MFSimulation(sim_name="msp07", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)])
    imsf = flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10,
                                linear_acceleration="bicgstab", filename="flow.ims")
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-10,
                                linear_acceleration="bicgstab", filename="tran.ims")
    grids = {"a": dict(nrow=40, ncol=50, d=10.0, x0=0.0), "b": dict(nrow=20, ncol=50, d=20.0, x0=500.0)}
    gw = {}
    for name, g in grids.items():
        f = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{name}", save_flows=True)
        dis = dict(nlay=1, nrow=g["nrow"], ncol=g["ncol"], delr=g["d"], delc=g["d"], top=TOP, botm=BOT,
                   xorigin=g["x0"], yorigin=0.0)
        flopy.mf6.ModflowGwfdis(f, **dis)
        flopy.mf6.ModflowGwfnpf(f, k=K, icelltype=0)
        flopy.mf6.ModflowGwfic(f, strt=10.5)
        flopy.mf6.ModflowGwfoc(f, head_filerecord=f"gwf_{name}.hds", budget_filerecord=f"gwf_{name}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        t = flopy.mf6.ModflowGwt(sim, modelname=f"gwt_{name}", save_flows=True)
        flopy.mf6.ModflowGwtdis(t, **dis)
        flopy.mf6.ModflowGwtic(t, strt=0.0)
        flopy.mf6.ModflowGwtmst(t, porosity=POR, sorption="linear", bulk_density=rhob, distcoef=kd,
                                first_order_decay=True, decay=lam, decay_sorbed=decay_sorbed)
        flopy.mf6.ModflowGwtadv(t, scheme="tvd")
        flopy.mf6.ModflowGwtdsp(t, alh=5.0, ath1=0.5, xt3d_off=xt3d_off)
        flopy.mf6.ModflowGwtoc(t, concentration_filerecord=f"gwt_{name}.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=f"gwf_{name}", exgmnameb=f"gwt_{name}",
                                filename=f"{name}.gwfgwt")
        gw[name] = (f, t, g)
    fa, ta, ga = gw["a"]
    fb, tb, gb = gw["b"]
    flopy.mf6.ModflowGwfchd(fa, stress_period_data=[[(0, i, 0), H_W] for i in range(40)])
    flopy.mf6.ModflowGwfchd(fb, stress_period_data=[[(0, i, 49), H_E] for i in range(20)])
    rch = []
    for i in range(40):
        for j in range(50):
            x, y = (j + 0.5) * 10.0, 400.0 - (i + 0.5) * 10.0
            if SPILL[0] < x < SPILL[1] and SPILL[2] < y < SPILL[3]:
                rch.append([(0, i, j), RCH_SPILL, C_SPILL])
    flopy.mf6.ModflowGwfrch(fa, stress_period_data=rch, auxiliary=["CONC"], pname="spill")
    wx, wy, wq = WELL
    wi, wj = int((400.0 - wy) // 20.0), int((wx - 500.0) // 20.0)
    flopy.mf6.ModflowGwfwel(fb, stress_period_data=[[(0, wi, wj), -wq * 86.4]], pname="well")
    flopy.mf6.ModflowGwtssm(ta, sources=[("spill", "AUX", "CONC")])
    flopy.mf6.ModflowGwtssm(tb)
    # A cell (i, 49) [10 m] -> B cell (i//2, 0) [20 m]; ANGLDEGX = 0 (A->B is +x), CDIST = 5 + 10 m
    exd = [[(0, i, 49), (0, i // 2, 0), 1, 5.0, 10.0, 10.0, 0.0, 15.0] for i in range(40)]
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="gwf_a", exgmnameb="gwf_b", nexg=len(exd), exchangedata=exd,
                            auxiliary=["ANGLDEGX", "CDIST"], filename="flow.gwfgwf")
    if gwtgwt:
        flopy.mf6.ModflowGwtgwt(sim, exgmnamea="gwt_a", exgmnameb="gwt_b", gwfmodelname1="gwf_a",
                                gwfmodelname2="gwf_b", nexg=len(exd), exchangedata=exd, adv_scheme="tvd",
                                auxiliary=["ANGLDEGX", "CDIST"],
                                filename="tran.gwtgwt")
    sim.register_ims_package(imsf, ["gwf_a", "gwf_b"])
    sim.register_ims_package(imst, ["gwt_a", "gwt_b"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    ucn = flopy.utils.HeadFile(os.path.join(ws, "gwt_b.ucn"), text="CONCENTRATION")
    times = np.array(ucn.get_times())
    cw = np.array([ucn.get_data(totim=t)[0, wi, wj] for t in times])
    cw_ug = cw * 1000.0
    out = {"conc_well_year10_ug_per_L": float(np.interp(YEARS * 365.25, times, cw_ug))}
    i = int(np.argmax(cw_ug >= 5.0))
    out["time_well_exceeds_5ug_per_L_yr"] = (float(np.interp(5.0, cw_ug[i - 1:i + 1], times[i - 1:i + 1])) / 365.25
                                            if cw_ug.max() >= 5.0 else float("nan"))
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
