"""HRT01 verification.
(1) Analytic limit: a single well-mixed cell (no flow) starting with PCE only, run through the same API coupling;
    with equal decay in both phases the total masses follow the Bateman equations
    dM1/dt=-l1 M1, dM2/dt=-l2 M2+y12 l1 M1, dM3/dt=-l3 M3+y23 l2 M2  (C_i = M_i/(theta R_i)).
(2) Time-step refinement of the full model (dt 5 d).
(3) Alternative formulation: sequential (one-way) coupling without the API -- PCE model run alone, its
    concentrations saved every step, then TCE and DCE models run with SRC rates given per stress period
    (one stress period per 10-d step) computed from the saved parent concentrations."""
import json, os, sys
import numpy as np
import flopy
import model as M
from model import P, YR, RUNROOT, MW

here = os.path.dirname(os.path.abspath(__file__))
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
for bdt in ([10.0, 1.0] if which in ("all", "batch") else []):
    p = dict(P, nrow=1, ncol=1, batch=True, tend=10 * YR, dt=bdt)
    ws = os.path.join(RUNROOT, f"run_batch_dt{bdt}")
    M.build(ws, p); M.run_coupled(ws, p)
    num = {s: flopy.utils.HeadFile(os.path.join(ws, f"{s}.ucn"), text="CONCENTRATION").get_alldata()[:, 0, 0, 0] for s in M.SPECIES}
    t = np.array(flopy.utils.HeadFile(os.path.join(ws, "pce.ucn"), text="CONCENTRATION").get_times())
    lam = [np.log(2) / (P["thalf_yr"][s] * YR) for s in M.SPECIES]
    R = [1 + P["rhob"] * P["foc"] * P["koc"][s] / P["por"] for s in M.SPECIES]
    y12, y23 = MW["tce"] / MW["pce"], MW["dce"] / MW["tce"]
    l1, l2, l3 = lam
    M10 = P["por"] * R[0] * P["c_src"]
    M1 = M10 * np.exp(-l1 * t)
    M2 = y12 * l1 * M10 * (np.exp(-l1 * t) - np.exp(-l2 * t)) / (l2 - l1)
    M3 = y23 * y12 * l1 * l2 * M10 * (np.exp(-l1 * t) / ((l2 - l1) * (l3 - l1)) + np.exp(-l2 * t) / ((l1 - l2) * (l3 - l2))
                                      + np.exp(-l3 * t) / ((l1 - l3) * (l2 - l3)))
    ana = [M1 / (P["por"] * R[0]), M2 / (P["por"] * R[1]), M3 / (P["por"] * R[2])]
    rec = {}
    for s, a in zip(M.SPECIES, ana):
        k = np.argmin(abs(t - 10 * YR))
        rec[s + "_10yr"] = {"api_coupled": float(num[s][k]), "bateman": float(a[k]), "rel_diff": float(num[s][k] / a[k] - 1)}
    out[f"batch_bateman_dt{bdt}"] = rec
if which in ("all", "dt"):
    base = json.load(open(os.path.join(here, "answer.json")))
    out["dt5"] = M.run(os.path.join(RUNROOT, "run_dt5"), dt=5.0)
    out["rel_diff_dt5"] = {k: out["dt5"][k] / base[k] - 1 for k in base}
if which in ("all", "seq"):
    base = json.load(open(os.path.join(here, "answer.json")))
    p = dict(P)
    ws = os.path.join(RUNROOT, "run_seq")
    nr, nc = p["nrow"], p["ncol"]
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    conc = {}
    for s in M.SPECIES:
        sim = flopy.mf6.MFSimulation(sim_name=s, sim_ws=os.path.join(ws, s), exe_name=M.MF6)
        flopy.mf6.ModflowTdis(sim, time_units="days", nper=nstp, perioddata=[(p["tend"] / nstp, 1, 1.0)] * nstp)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
        ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=500, inner_dvclose=1e-9, outer_dvclose=1e-8)
        sim.register_ims_package(ims, ["gwf"])
        dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
        flopy.mf6.ModflowGwfdis(gwf, **dis); flopy.mf6.ModflowGwfic(gwf, strt=30.0)
        k = np.full((nr, nc), p["K"]); r0, r1, c0, c1 = p["low"]; k[r0:r1, c0:c1] = p["K_low"]
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
        chd = [((0, i, 0), p["h_w"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["h_e"], 0.0) for i in range(nr)]
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
        gwt = flopy.mf6.ModflowGwt(sim, modelname=s)
        imst = flopy.mf6.ModflowIms(sim, filename=f"{s}.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                    inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
        sim.register_ims_package(imst, [s])
        flopy.mf6.ModflowGwtdis(gwt, **dis); flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme="TVD"); flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0)
        lam = np.log(2) / (p["thalf_yr"][s] * YR)
        flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                                distcoef=p["foc"] * p["koc"][s], first_order_decay=True, decay=lam, decay_sorbed=lam)
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
        if s == "pce":
            sr0, sr1 = p["src_rows"]; sc0, sc1 = p["src_cols"]
            flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, i, j), p["c_src"]) for i in range(sr0, sr1) for j in range(sc0, sc1)])
        else:
            par = "pce" if s == "tce" else "tce"
            F = M.production_coeff(p, par, s)
            spd = {}
            for kper in range(nstp):
                cp = conc[par][kper].ravel()
                idx = np.nonzero(cp > 1e-9)[0]
                spd[kper] = [((0, n // nc, n % nc), F * cp[n]) for n in idx] if len(idx) else [((0, 0, 0), 0.0)]
            flopy.mf6.ModflowGwtsrc(gwt, maxbound=nr * nc, stress_period_data=spd)
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{s}.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=s)
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok, s
        conc[s] = flopy.utils.HeadFile(os.path.join(ws, s, f"{s}.ucn"), text="CONCENTRATION").get_alldata()[:, 0]
    # extract keys with the same rules
    i, j = p["well"]
    tt = np.concatenate([[0.0], np.arange(1, nstp + 1) * p["tend"] / nstp])
    ser = {s: np.concatenate([[0.0], conc[s][:, i, j]]) for s in M.SPECIES}
    c = ser["tce"]; m = int(np.argmax(c >= 5.0))
    seq = {"dce_well_25yr_ug_per_L": float(np.interp(25 * YR, tt, ser["dce"])),
           "time_tce_well_exceeds_5_ug_per_L_yr": float((tt[m - 1] + (5.0 - c[m - 1]) * (tt[m] - tt[m - 1]) / (c[m] - c[m - 1])) / YR),
           "pce_well_25yr_ug_per_L": float(np.interp(25 * YR, tt, ser["pce"]))}
    out["sequential_src"] = seq
    out["rel_diff_sequential_src"] = {k: seq[k] / base[k] - 1 for k in base}
json.dump(out, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
