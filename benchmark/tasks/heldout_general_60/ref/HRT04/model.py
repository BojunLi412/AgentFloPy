"""HRT04 reference: TCE pump-and-treat in a sand/clay-lens aquifer represented as a dual domain (IST),
linear sorption in both domains with domain-specific bulk densities, two extraction wells feeding one
treatment plant (flow-weighted influent), back-diffusion tailing; mass left in the clay lenses.
Units: m, d, ug/L (= mg/m3); bulk density kg/m3; Kd m3/kg."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "HRT04")
YR = 365.25
P = dict(nrow=60, ncol=100, dx=5.0, top=12.0, bot=0.0, K=20.0, h_w=15.5, h_e=15.0,
         f_im=0.55, theta_m_bulk=0.135, theta_im_bulk=0.22,
         rhob_m=1850.0, rhob_im=1550.0, kd_m=0.10e-3, kd_im=0.5e-3, alpha=1.0e-3, al=5.0, at=0.5,
         plume=(20, 40, 20, 50), c_m0=1500.0, c_im0=2400.0,
         wells=(((28, 52), 200.0), ((44, 40), 60.0)), tend=15 * YR, dt=10.0, thresh=100.0,
         por_mode="correct", rhob_mode="correct", cim_init=True, extraction="flow_weighted", mass_mode="total")


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="hrt04", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=500,
                                inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=15.2)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=p["K"])
    chd = [((0, i, 0), p["h_w"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["h_e"], 0.0) for i in range(nr)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL", stress_period_data=[((0,) + tuple(c), -q) for c, q in p["wells"]])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    r0, r1, c0, c1 = p["plume"]
    cm = np.zeros((nr, nc)); cm[r0:r1, c0:c1] = p["c_m0"]
    ci = np.zeros((nr, nc)); ci[r0:r1, c0:c1] = p["c_im0"]
    flopy.mf6.ModflowGwtic(gwt, strt=cm)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0)
    fim = p["f_im"]; fm = 1 - fim
    if p["por_mode"] == "correct":
        phi_m, phi_im = p["theta_m_bulk"] / fm, p["theta_im_bulk"] / fim
    else:   # trap: aquifer-volume porosities entered as per-domain porosities
        phi_m, phi_im = p["theta_m_bulk"], p["theta_im_bulk"]
    if p["rhob_mode"] == "correct":
        rb_m, rb_im = p["rhob_m"], p["rhob_im"]
    else:   # trap: per-domain bulk densities scaled by the volume fractions
        rb_m, rb_im = p["rhob_m"] * fm, p["rhob_im"] * fim
    flopy.mf6.ModflowGwtmst(gwt, porosity=phi_m, sorption="linear", bulk_density=rb_m, distcoef=p["kd_m"])
    flopy.mf6.ModflowGwtist(gwt, sorption="linear", porosity=phi_im, volfrac=fim, zetaim=p["alpha"],
                            bulk_density=rb_im, distcoef=p["kd_im"], cim=ci if p["cim_init"] else 0.0,
                            cim_filerecord="gwt.cim")
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    t = np.concatenate([[0.0], ucn.get_times()])
    allc = ucn.get_alldata()[:, 0]
    cws = []
    for (i, j), q in p["wells"]:
        cws.append(np.concatenate([[cm[i, j]], allc[:, i, j]]))
    qs = np.array([q for _, q in p["wells"]])
    if p["extraction"] == "flow_weighted":
        cinf = sum(q * c for q, c in zip(qs, cws)) / qs.sum()
    else:
        cinf = sum(cws) / len(cws)
    out = {"influent_tce_3yr_ug_per_L": float(np.interp(3 * YR, t, cinf))}
    th = p["thresh"]
    # last downward crossing of the threshold ("falls below for good")
    above = np.nonzero(cinf > th)[0]
    if len(above) and above[-1] < len(cinf) - 1:
        m = above[-1] + 1
        out["time_influent_below_100_ug_per_L_yr"] = float((t[m - 1] + (cinf[m - 1] - th) * (t[m] - t[m - 1]) / (cinf[m - 1] - cinf[m])) / YR)
    else:
        out["time_influent_below_100_ug_per_L_yr"] = float("nan")
    # mass left in the clay (immobile domain) at 10 yr: dissolved + sorbed, per cell volume
    cimf = flopy.utils.HeadFile(os.path.join(ws, "gwt.cim"), text="CIM")
    k10 = int(np.argmin(np.abs(np.array(cimf.get_times()) - 10 * YR)))
    cim10 = cimf.get_data(idx=k10)[0]
    vcell = p["dx"] * p["dx"] * (p["top"] - p["bot"])
    th_im = fim * phi_im
    sorb = fim * rb_im * p["kd_im"] if p["mass_mode"] == "total" else 0.0
    out["tce_mass_in_clay_10yr_kg"] = float(np.sum(cim10 * vcell * (th_im + sorb)) * 1e-6)   # mg -> kg
    out["_series"] = {str(y): float(np.interp(y * YR, t, cinf)) for y in range(0, 16)}
    return out


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(json.dumps(ans, indent=1))
