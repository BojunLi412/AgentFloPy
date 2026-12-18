"""HRT03 reference: minimum pumping rate of an interception well that keeps benzene at a downgradient
municipal well at or below 5 ug/L at all times during a 30-year horizon. Unconfined aquifer (steady flow),
LNAPL source zone held at a fixed dissolved concentration for 8 years then excavated, linear sorption
(Kd = foc*Koc), first-order biodegradation in the dissolved phase only. Iterative (bisection on the rate).
Units: m, d, ug/L (= mg/m3)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "HRT03")
YR = 365.25
MGD = 3785.411784          # m3/d per million US gallons per day
P = dict(nrow=80, ncol=150, dx=10.0, top=30.0, bot=0.0, K=25.0, icelltype=1, h_w=21.0, h_e=18.0,
         rch_mmyr=150.0, por=0.30, rhob=1750.0, foc=1000e-6, koc=83e-3, thalf_yr=3.0, decay_sorbed=False,
         al=10.0, at=1.0, src_rows=(38, 42), src_cols=(20, 24), c_src=6000.0, t_src_yr=8.0,
         iwell=(39, 45), mwell=(39, 100), q_muni_mgd=0.75, mgd=MGD, tend_yr=30.0, dt=15.0,
         limit=5.0, criterion="max")


def simulate(ws, q_int, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="hrt03", sim_ws=ws, exe_name=MF6)
    t1 = p["t_src_yr"] * YR; t2 = (p["tend_yr"] - p["t_src_yr"]) * YR
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(t1, int(round(t1 / p["dt"])), 1.0), (t2, int(round(t2 / p["dt"])), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_maximum=500, outer_maximum=300,
                                inner_dvclose=1e-9, outer_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=19.5)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=p["icelltype"], k=p["K"])
    chd = [((0, i, 0), p["h_w"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["h_e"], 0.0) for i in range(nr)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfrch(gwf, pname="RCH", stress_period_data=[((0, i, j), p["rch_mmyr"] / 1000 / YR)
                                                                 for i in range(nr) for j in range(nc)])
    wells = [((0,) + tuple(p["mwell"]), -p["q_muni_mgd"] * p["mgd"])]
    if q_int > 0:
        wells.append(((0,) + tuple(p["iwell"]), -q_int))
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL", stress_period_data=wells)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                inner_maximum=300, inner_dvclose=1e-9, outer_dvclose=1e-7)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0)
    lam = np.log(2) / (p["thalf_yr"] * YR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                            distcoef=p["foc"] * p["koc"], first_order_decay=True, decay=lam,
                            decay_sorbed=lam if p["decay_sorbed"] else 0.0)
    r0, r1 = p["src_rows"]; c0, c1 = p["src_cols"]
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={0: [((0, i, j), p["c_src"]) for i in range(r0, r1) for j in range(c0, c1)], 1: []})
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    ucn = gwt.output.concentration()
    i, j = p["mwell"]
    cw = ucn.get_alldata()[:, 0, i, j]
    h = gwf.output.head().get_data()[0]
    return {"max": float(cw.max()), "end": float(cw[-1]), "t_max_yr": float(ucn.get_times()[int(cw.argmax())] / YR),
            "h_min": float(h.min())}


def solve(tag, **over):
    p = dict(P, **over)
    crit = p["criterion"]
    f = lambda q: simulate(os.path.join(RUNROOT, f"{tag}_q{q:.1f}"), q, **over)[crit] - p["limit"]
    lo, hi = 0.0, 500.0
    flo = f(lo)
    if flo <= 0:
        return {"min_interception_rate_m3_per_d": 0.0, "history": [(lo, flo + p["limit"])]}
    hist = [(lo, flo + p["limit"])]
    fhi = f(hi); hist.append((hi, fhi + p["limit"]))
    while fhi > 0:
        lo, flo = hi, fhi
        hi *= 2.0
        fhi = f(hi); hist.append((hi, fhi + p["limit"]))
    while hi - lo > 2.0:
        mid = 0.5 * (lo + hi)
        fm = f(mid); hist.append((mid, fm + p["limit"]))
        if fm > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    # linear interpolation inside the final bracket
    q = lo + (hi - lo) * flo / (flo - fhi)
    return {"min_interception_rate_m3_per_d": float(q), "history": hist}


if __name__ == "__main__":
    r = solve("ref")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump({"min_interception_rate_m3_per_d": r["min_interception_rate_m3_per_d"]}, open(os.path.join(here, "answer.json"), "w"), indent=1)
    json.dump(r, open(os.path.join(here, "bisection_history.json"), "w"), indent=1)
    print(r)
