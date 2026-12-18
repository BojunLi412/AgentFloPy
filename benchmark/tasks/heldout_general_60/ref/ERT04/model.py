"""ERT04 reference: steady 2-D plume from a continuous dissolved-mass source (no water added) in uniform
flow with first-order decay (MTBE). Units: m, d, concentration g/m3 (= mg/L); answers in ug/L."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "ERT04")
YR = 365.25
P = dict(nrow=121, ncol=241, dx=2.5, b=12.0, K=25.0, hw=101.2, he=100.0, por=0.25,
         al=10.0, at=1.0, thalf_yr=2.0, mdot_kg_yr=0.8, tend=20 * YR, dt=10.0,
         src=(60, 40), obs={"conc_centerline_150m_ug_per_L": (60, 100), "conc_offaxis_150m_15m_ug_per_L": (54, 100)},
         mass_factor=1000.0, xt3d=True)   # kg -> g (concentration unit g/m3)


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="plume", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=2000, inner_dvclose=1e-8, outer_dvclose=1e-7)
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["b"], botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=100.5)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["K"])
    chd = [((0, i, 0), p["hw"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["he"], 0.0) for i in range(nr)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0, xt3d_off=not p["xt3d"])
    lam = np.log(2) / (p["thalf_yr"] * YR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], first_order_decay=True, decay=lam)
    rate = p["mdot_kg_yr"] * p["mass_factor"] / YR      # g/d
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[((0,) + tuple(p["src"]), rate)])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])   # inflow is clean
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0]
    return {k: float(c[ij] * 1000.0) for k, ij in p["obs"].items()}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(RUNROOT, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
