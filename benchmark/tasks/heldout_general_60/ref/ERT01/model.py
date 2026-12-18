"""ERT01 reference: bromide breakthrough in a lab column with a flux-type (third-type) inlet.
Units inside the model: cm and minutes; concentrations in mg/L."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "ERT01")
P = dict(L=50.0, dx=0.5, diam=5.0, Q=2.0, por=0.38, alpha=1.5, c0=150.0,
         tend=60.0, dt=0.25, xport=8.25, t_obs=30.0, thresh=75.0,
         inlet="flux", scheme="TVD")


def run(ws, **over):
    p = dict(P, **over)
    ncol = int(round(p["L"] / p["dx"]))
    area = np.pi * (p["diam"] / 2) ** 2           # cm2
    sim = flopy.mf6.MFSimulation(sim_name="col", sim_ws=ws, exe_name=MF6)
    nstp = int(round(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="minutes", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims_f = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple")
    sim.register_ims_package(ims_f, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=p["dx"], delc=area, top=1.0, botm=0.0, length_units="centimeters")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, ncol - 1), 0.0)])
    flopy.mf6.ModflowGwfwel(gwf, auxiliary=["CONC"], pname="WEL",
                            stress_period_data=[((0, 0, 0), p["Q"], p["c0"])])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims_t = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB",
                                 inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=p["scheme"])
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["alpha"], ath1=p["alpha"], diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"])
    if p["inlet"] == "flux":
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL", "AUX", "CONC")])
    else:  # trap: Dirichlet (constant-concentration) inlet cell
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL", "AUX", "CONC")])
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, 0), p["c0"])])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    ucn = gwt.output.concentration()
    times = np.array(ucn.get_times())
    xc = (np.arange(ncol) + 0.5) * p["dx"]
    series = np.array([np.interp(p["xport"], xc, ucn.get_data(totim=t)[0, 0, :]) for t in times])
    t = np.concatenate([[0.0], times]); c = np.concatenate([[0.0], series])
    c_obs = float(np.interp(p["t_obs"], t, c))
    i = int(np.argmax(c >= p["thresh"]))
    t50 = float(t[i - 1] + (p["thresh"] - c[i - 1]) * (t[i] - t[i - 1]) / (c[i] - c[i - 1]))
    return {"conc_port_30min_mg_per_L": c_obs, "time_port_75mg_per_L_min": t50}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(RUNROOT, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
