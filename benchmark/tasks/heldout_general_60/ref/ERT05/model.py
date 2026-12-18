"""ERT05 reference: TCE diffusion from an aquifer into an underlying clay aquitard (no advection),
linear sorption, first-order decay in both phases. GWT model only (no flow).
Units: m, d, g/m3 (= mg/L)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "ERT05")
YR = 365.25
P = dict(H=3.0, dz=0.005, por=0.45, rhob=1450.0, kd=0.5e-3, De_m2s=3.0e-10, thalf_yr=15.0,
         c0=50.0, tend=25 * YR, dt=5.0, zobs=0.30, divide_by_porosity=True)


def run(ws, **over):
    p = dict(P, **over)
    nlay = int(round(p["H"] / p["dz"]))
    sim = flopy.mf6.MFSimulation(sim_name="clay", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", inner_dvclose=1e-10, outer_dvclose=1e-9)
    botm = -p["dz"] * np.arange(1, nlay + 1)
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0, botm=botm)
    strt = np.zeros(nlay); strt[0] = p["c0"]
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    De = p["De_m2s"] * 86400.0
    diffc = De / p["por"] if p["divide_by_porosity"] else De
    flopy.mf6.ModflowGwtdsp(gwt, diffc=diffc)
    lam = np.log(2) / (p["thalf_yr"] * YR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                            distcoef=p["kd"], first_order_decay=True, decay=lam, decay_sorbed=lam)
    # aquifer/clay contact: uppermost clay cell held at the aquifer concentration
    flopy.mf6.ModflowGwtcnc(gwt, pname="CNC", stress_period_data=[((0, 0, 0), p["c0"])])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[:, 0, 0]
    zc = (np.arange(nlay) + 0.5) * p["dz"]
    cobs = float(np.interp(p["zobs"], zc, c))
    cbc = gwt.output.budget()
    # cumulative mass supplied by the constant-concentration boundary (CNC budget term)
    mass, tprev = 0.0, 0.0
    for t, kk in zip(cbc.get_times(), cbc.get_kstpkper()):
        rec = cbc.get_data(kstpkper=kk, text="CNC")[0]
        mass += float(np.sum(rec["q"])) * (t - tprev)
        tprev = t
    return {"conc_0p30m_25yr_mg_per_L": cobs, "mass_into_clay_25yr_g_per_m2": float(mass)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(RUNROOT, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
