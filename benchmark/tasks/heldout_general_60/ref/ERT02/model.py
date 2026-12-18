"""ERT02 reference: 1-D uniform flow, continuous inflow source, linear sorption, first-order decay
with different rates in the dissolved and sorbed phases. Units: m, d, ug/L (=mg/m3)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "ERT02")
YR = 365.25
P = dict(L=600.0, dx=0.5, q=0.06, por=0.30, alpha=4.0, rhob=1750.0, kd=0.6e-3,   # kg/m3, m3/kg
         thalf_w=200.0, thalf_s=1000.0, c0=250.0, tend=20 * YR, dt=5.0,
         xobs=100.0, thresh=10.0)


def run(ws, **over):
    p = dict(P, **over)
    ncol = int(round(p["L"] / p["dx"]))
    sim = flopy.mf6.MFSimulation(sim_name="strip", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=p["dx"], delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    # inflow of q*b*width through the upstream boundary cell (column 1), fixed head downstream
    flopy.mf6.ModflowGwfwel(gwf, auxiliary=["CONC"], pname="WEL",
                            stress_period_data=[((0, 0, 0), p["q"] * 10.0 * 1.0, p["c0"])])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, ncol - 1), 5.0)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["alpha"], ath1=p["alpha"] / 10, diffc=0.0)
    lw, ls = np.log(2) / p["thalf_w"], np.log(2) / p["thalf_s"]
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                            distcoef=p["kd"], first_order_decay=True, decay=lw, decay_sorbed=ls)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    times = np.array(ucn.get_times())
    # well is xobs downstream of the centre of the inflow (boundary) cell
    xc = (np.arange(ncol) + 0.5) * p["dx"]
    xw = p["xobs"]  # measured from the inflow face (upstream face of column 1)
    allc = ucn.get_alldata()[:, 0, 0, :]
    series = np.array([np.interp(xw, xc, row) for row in allc])
    t = np.concatenate([[0.0], times]); c = np.concatenate([[0.0], series])
    c20 = float(np.interp(20 * YR, t, c))
    i = int(np.argmax(c >= p["thresh"]))
    tt = t[i - 1] + (p["thresh"] - c[i - 1]) * (t[i] - t[i - 1]) / (c[i] - c[i - 1]) if i > 0 else np.nan
    return {"conc_well_20yr_ug_per_L": c20, "time_well_10ug_per_L_yr": float(tt / YR)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(RUNROOT, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
