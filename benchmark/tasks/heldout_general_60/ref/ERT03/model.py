"""ERT03 reference: Langmuir-sorbing solute front in a lab column (step input, flux inlet).
Model units: cm and hours; concentration mg/L; bulk density g/L (= kg/m3) so that rho_b*S [mg/L]."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "ERT03")
P = dict(L=30.0, dx=0.25, diam=5.0, Q=72.0, por=0.36, alpha=0.3, rhob=1700.0,
         KL=0.08, Smax=0.25, c0=50.0, tload=100.0, tflush=200.0, dt=0.05, swap=False, cflush=5.0)


def run(ws, **over):
    p = dict(P, **over)
    ncol = int(round(p["L"] / p["dx"]))
    area = np.pi * (p["diam"] / 2) ** 2
    sim = flopy.mf6.MFSimulation(sim_name="lang", sim_ws=ws, exe_name=MF6)
    pd = [(p["tload"], int(round(p["tload"] / p["dt"])), 1.0), (p["tflush"], int(round(p["tflush"] / p["dt"])), 1.0)]
    flopy.mf6.ModflowTdis(sim, time_units="hours", nper=2, perioddata=pd)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=p["dx"], delc=area, top=1.0, botm=0.0, length_units="centimeters")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfwel(gwf, auxiliary=["CONC"], pname="WEL", stress_period_data={0: [((0, 0, 0), p["Q"], p["c0"])], 1: [((0, 0, 0), p["Q"], 0.0)]})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, ncol - 1), 0.0)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="moderate", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300, print_option="SUMMARY",
                                inner_dvclose=1e-9, outer_dvclose=1e-6, rcloserecord=[1e-8, "STRICT"])
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["alpha"], ath1=p["alpha"], diffc=0.0)
    kl, sm = (p["Smax"], p["KL"]) if p["swap"] else (p["KL"], p["Smax"])
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="langmuir", bulk_density=p["rhob"],
                            distcoef=kl, sp2=sm)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    t = np.concatenate([[0.0], ucn.get_times()])
    c = np.concatenate([[0.0], ucn.get_alldata()[:, 0, 0, -1]])   # effluent = outlet cell
    out = {}
    th = 0.5 * p["c0"]
    i = int(np.argmax(c >= th))
    out["time_breakthrough_25mg_per_L_h"] = float(t[i - 1] + (th - c[i - 1]) * (t[i] - t[i - 1]) / (c[i] - c[i - 1])) if i > 0 else float("nan")
    m = t > p["tload"]
    tf, cf = t[m] - p["tload"], c[m]
    j = int(np.argmax(cf <= p["cflush"]))
    out["time_after_switch_5mg_per_L_h"] = float(tf[j - 1] + (p["cflush"] - cf[j - 1]) * (tf[j] - tf[j - 1]) / (cf[j] - cf[j - 1])) if j > 0 else float("nan")
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(RUNROOT, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
