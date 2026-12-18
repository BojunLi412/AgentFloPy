"""MRT03 reference: TCE plume in a layered confined aquifer; vertical spreading controlled by the
vertical transverse dispersivity (MF6 ATH2 for horizontal flow); sorption from foc*Koc; first-order decay.
Units: m, d, ug/L (= mg/m3)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "MRT03")
YR = 365.25
FT = 0.3048
P = dict(nlay=20, nrow=31, ncol=80, dx=10.0, dz=1.0, top=40.0,
         k_ft=(50,) * 8 + (12,) * 4 + (80,) * 8, kv_ratio=0.1, ft_to_m=FT,
         h_w=45.0, h_e=43.4, por=0.30, rhob=1850.0, foc=0.0012, koc=94e-3,   # Koc m3/kg
         thalf_yr=4.0, al=5.0, ath1=0.5, ath2=0.05, use_atv=False,
         src_rows=(13, 18), src_cols=(10, 13), src_lays=(0, 4), c_src=1000.0,
         obs={"tce_shallow_1to2m_12yr_ug_per_L": (1, 15, 40), "tce_deep_7to8m_12yr_ug_per_L": (7, 15, 40)},
         tend=12 * YR, dt=15.0, xt3d=True)


def run(ws, **over):
    p = dict(P, **over)
    nl, nr, nc = p["nlay"], p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="mrt03", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=1000,
                                inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(imsf, ["gwf"])
    botm = [p["top"] - p["dz"] * (k + 1) for k in range(nl)]
    dis = dict(nlay=nl, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=44.0)
    kh = np.array(p["k_ft"], dtype=float) * p["ft_to_m"]
    k = np.broadcast_to(kh[:, None, None], (nl, nr, nc)).copy()
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k * p["kv_ratio"])
    chd = [((l, i, 0), p["h_w"], 0.0) for l in range(nl) for i in range(nr)] + \
          [((l, i, nc - 1), p["h_e"], 0.0) for l in range(nl) for i in range(nr)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    if p["use_atv"]:   # trap: vertical transverse dispersivity put in ATV; ATH2 then defaults to ATH1
        flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["ath1"], atv=p["ath2"], diffc=0.0, xt3d_off=not p["xt3d"])
    else:
        flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["ath1"], ath2=p["ath2"], diffc=0.0, xt3d_off=not p["xt3d"])
    lam = np.log(2) / (p["thalf_yr"] * YR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                            distcoef=p["foc"] * p["koc"], first_order_decay=True, decay=lam, decay_sorbed=lam)
    r0, r1 = p["src_rows"]; c0, c1 = p["src_cols"]; l0, l1 = p["src_lays"]
    cnc = [((l, i, j), p["c_src"]) for l in range(l0, l1) for i in range(r0, r1) for j in range(c0, c1)]
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()
    return {k: float(c[idx]) for k, idx in p["obs"].items()}


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
