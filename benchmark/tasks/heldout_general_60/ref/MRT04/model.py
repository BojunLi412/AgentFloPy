"""MRT04 reference: atrazine leaching from cropland (10 years of application, then clean recharge) to a
supply well; Freundlich sorption (constants in mg units, model in ug/L), first-order degradation in the
dissolved phase only. Units: m, d, ug/L (= mg/m3); bulk density kg/m3 -> sorbed conc in mg/kg."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "MRT04")
YR = 365.25
P = dict(nrow=60, ncol=100, dx=15.0, top=18.0, bot=10.0, K=20.0, h_river=20.0, rch_mmyr=250.0,
         field=(20, 40, 13, 40), c_field=5.0, t_apply_yr=10.0, tend_yr=30.0, dt=15.0,
         q_well=600.0, well=(30, 60), por=0.32, rho_s=2650.0, al=10.0, at=1.0,
         kf_mg=0.05, n=0.8, thalf_yr=6.0,
         kf_model=None, rhob=None, thresh_scale=1.0, xt3d=True)


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="mrt04", sim_ws=ws, exe_name=MF6)
    n1 = int(round(p["t_apply_yr"] * YR / p["dt"])); n2 = int(round((p["tend_yr"] - p["t_apply_yr"]) * YR / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(p["t_apply_yr"] * YR, n1, 1.0), ((p["tend_yr"] - p["t_apply_yr"]) * YR, n2, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=500,
                                inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=p["K"])
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD",
                            stress_period_data=[((0, i, nc - 1), p["h_river"], 0.0) for i in range(nr)])
    r = p["rch_mmyr"] / 1000 / YR
    r0, r1, c0, c1 = p["field"]
    def rch(cf):
        return [((0, i, j), r, cf if (r0 <= i < r1 and c0 <= j < c1) else 0.0) for i in range(nr) for j in range(nc)]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONC"], pname="RCH", stress_period_data={0: rch(p["c_field"]), 1: rch(0.0)})
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL", stress_period_data=[((0,) + tuple(p["well"]), -p["q_well"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="moderate", linear_acceleration="BICGSTAB",
                                outer_maximum=200, inner_maximum=300, inner_dvclose=1e-10, outer_dvclose=1e-7)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0, xt3d_off=not p["xt3d"])
    rhob = (1 - p["por"]) * p["rho_s"] if p["rhob"] is None else p["rhob"]      # kg/m3
    # S[mg/kg] = Kf_mg * C[mg/L]^n ; model C in ug/L: C[mg/L] = C_model/1000
    # -> S[mg/kg] = Kf_mg * 1000^-n * C_model^n ; rhob[kg/m3]*S[mg/kg] = mg/m3 = ug/L  (consistent)
    kf = p["kf_mg"] * 1000.0 ** (-p["n"]) if p["kf_model"] is None else p["kf_model"]
    lam = np.log(2) / (p["thalf_yr"] * YR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="freundlich", bulk_density=rhob, distcoef=kf,
                            sp2=p["n"], first_order_decay=True, decay=lam, decay_sorbed=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH", "AUX", "CONC"), ("CHD", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    t = np.concatenate([[0.0], ucn.get_times()])
    i, j = p["well"]
    cw = np.concatenate([[0.0], ucn.get_alldata()[:, 0, i, j]])
    k = int(np.argmax(cw))
    # parabolic refinement of the peak
    if 0 < k < len(cw) - 1:
        y0, y1, y2 = cw[k - 1], cw[k], cw[k + 1]
        d = (y0 - y2) / (2 * (y0 - 2 * y1 + y2)); peak = y1 - 0.25 * (y0 - y2) * d; tpk = t[k] + d * (t[k + 1] - t[k])
    else:
        peak, tpk = cw[k], t[k]
    th = 0.1 * p["thresh_scale"]
    m = int(np.argmax(cw >= th))
    tth = t[m - 1] + (th - cw[m - 1]) * (t[m] - t[m - 1]) / (cw[m] - cw[m - 1]) if m > 0 else float("nan")
    return {"peak_atrazine_well_ug_per_L": float(peak), "time_well_exceeds_0p1_ug_per_L_yr": float(tth / YR),
            "_time_of_peak_yr": float(tpk / YR)}


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
