"""MRT02 reference: perchlorate pump-and-treat in a dual-domain (mobile sand / immobile silt) aquifer,
IST package with the volume-fraction parameterisation of MF6 >= 6.4.2. Units: m, d, ug/L (= mg/m3)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "MRT02")
YR = 365.25
P = dict(nrow=80, ncol=120, dx=5.0, top=10.0, bot=0.0, k_w=15.0, k_e=30.0, h_w=20.6, h_e=20.0,
         f_im=0.65, phi_m=0.32, phi_im=0.45, k_exch=0.004, al=5.0, at=0.5,
         q_well=250.0, well=(40, 70), c_plume=2000.0, plume=(30, 50, 30, 60),
         tend=8 * YR, dt=10.0,
         mst_por=None, ist_por=None, zeta=None, cim_equilibrium=True)


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="mrt02", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_dvclose=1e-8, outer_dvclose=1e-7)
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=20.3)
    k = np.full((nr, nc), p["k_w"]); k[:, nc // 2:] = p["k_e"]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    chd = [((0, i, 0), p["h_w"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["h_e"], 0.0) for i in range(nr)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL", stress_period_data=[((0,) + tuple(p["well"]), -p["q_well"])])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    c0 = np.zeros((nr, nc))
    r0, r1, c0_, c1 = p["plume"]
    c0[r0:r1, c0_:c1] = p["c_plume"]
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0)
    mst_por = p["phi_m"] if p["mst_por"] is None else p["mst_por"]
    ist_por = p["phi_im"] if p["ist_por"] is None else p["ist_por"]
    zeta = p["k_exch"] * p["f_im"] * p["phi_im"] if p["zeta"] is None else p["zeta"]
    flopy.mf6.ModflowGwtmst(gwt, porosity=mst_por)
    flopy.mf6.ModflowGwtist(gwt, porosity=ist_por, volfrac=p["f_im"], zetaim=zeta,
                            cim=c0 if p["cim_equilibrium"] else 0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    t = np.array(ucn.get_times())
    i, j = p["well"]
    cw = ucn.get_alldata()[:, 0, i, j]
    t0 = np.concatenate([[0.0], t]); cw0 = np.concatenate([[c0[i, j]], cw])
    # cumulative mass removed by the well (concentration ug/L = mg/m3, so rate is mg/d)
    cbc = gwt.output.budget()
    mass, tprev = 0.0, 0.0
    for tt, kk in zip(cbc.get_times(), cbc.get_kstpkper()):
        rec = cbc.get_data(kstpkper=kk, text="SOURCE-SINK MIX")[0]
        node = (i * nc + j) + 1
        mass += -float(np.sum(rec["q"][rec["node"] == node])) * (tt - tprev)
        tprev = tt
    return {"perchlorate_extracted_1yr_ug_per_L": float(np.interp(1 * YR, t0, cw0)),
            "perchlorate_extracted_8yr_ug_per_L": float(np.interp(8 * YR, t0, cw0)),
            "mass_removed_8yr_kg": mass / 1e6}   # mg -> kg


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
