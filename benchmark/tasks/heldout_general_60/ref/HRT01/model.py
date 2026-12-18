"""HRT01 reference: PCE -> TCE -> cis-DCE sequential reductive dechlorination in a heterogeneous aquifer.
One GWF model and three GWT models (one per species) in one simulation; the species are coupled at run time
through the MF6 API: after the parent solution converges in a time step, the daughter's SRC mass-loading rate
in every cell is set to   yield * V * (lambda_w*theta*C_parent + lambda_s*rho_b*Kd_parent*C_parent)
(backward-Euler consistent: end-of-step parent concentration), then the daughter solution is solved.
Units: m, d, ug/L (= mg/m3); SRC rates in mg/d."""
import json, os
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "HRT01")
YR = 365.25
SPECIES = ["pce", "tce", "dce"]
MW = {"pce": 165.83, "tce": 131.39, "dce": 96.94}
P = dict(nrow=60, ncol=150, dx=6.0, top=10.0, bot=0.0, K=15.0, K_low=4.0, low=(34, 60, 69, 100),
         h_w=31.0, h_e=29.2, por=0.30, rhob=1800.0, foc=0.0010,
         koc={"pce": 265e-3, "tce": 94e-3, "dce": 49e-3},           # m3/kg
         thalf_yr={"pce": 2.0, "tce": 2.5, "dce": 3.0},
         src_rows=(27, 31), src_cols=(20, 25), c_src=40000.0,         # ug/L PCE
         al=8.0, at=0.8, tend=25 * YR, dt=10.0, well=(29, 75),
         yield_mode="molar", prod_sorbed=True, prod_in_cnc=True, lagged=False, batch=False)


def build(ws, p):
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="chain", sim_ws=ws, exe_name=MF6, memory_print_option="summary")
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_maximum=500,
                               inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    k = np.full((nr, nc), p["K"]); r0, r1, c0, c1 = p["low"]; k[r0:r1, c0:c1] = p["K_low"]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    if not p["batch"]:
        chd = [((0, i, 0), p["h_w"], 0.0) for i in range(nr)] + [((0, i, nc - 1), p["h_e"], 0.0) for i in range(nr)]
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    allcells = [((0, i, j), 0.0) for i in range(nr) for j in range(nc)]
    for s in SPECIES:
        gwt = flopy.mf6.ModflowGwt(sim, modelname=s, save_flows=True)
        imst = flopy.mf6.ModflowIms(sim, filename=f"{s}.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                    inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
        sim.register_ims_package(imst, [s])
        flopy.mf6.ModflowGwtdis(gwt, **dis)
        flopy.mf6.ModflowGwtic(gwt, strt=p["c_src"] if (p["batch"] and s == "pce") else 0.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
        flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0)
        lam = np.log(2) / (p["thalf_yr"][s] * YR)
        flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"], sorption="linear", bulk_density=p["rhob"],
                                distcoef=p["foc"] * p["koc"][s], first_order_decay=True, decay=lam, decay_sorbed=lam)
        if not p["batch"]:
            flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONC")])
        if s == "pce" and not p["batch"]:
            sr0, sr1 = p["src_rows"]; sc0, sc1 = p["src_cols"]
            flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, i, j), p["c_src"]) for i in range(sr0, sr1) for j in range(sc0, sc1)])
        elif s != "pce":
            flopy.mf6.ModflowGwtsrc(gwt, pname="PROD", maxbound=len(allcells), stress_period_data=allcells)
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{s}.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=s, filename=f"gwf_{s}.gwfgwt")
    sim.write_simulation(silent=True)
    return sim


def production_coeff(p, parent, daughter):
    """per-cell factor F so that SRC rate [mg/d] = F * C_parent [ug/L = mg/m3]"""
    v = p["dx"] * p["dx"] * (p["top"] - p["bot"])
    lam = np.log(2) / (p["thalf_yr"][parent] * YR)
    kd = p["foc"] * p["koc"][parent]
    y = MW[daughter] / MW[parent] if p["yield_mode"] == "molar" else 1.0
    store = p["por"] + (p["rhob"] * kd if p["prod_sorbed"] else 0.0)
    return y * v * lam * store


def run_coupled(ws, p):
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    nsol = mf6.get_subcomponent_count()
    assert nsol == 4, nsol
    x = {s: mf6.get_value_ptr(mf6.get_var_address("X", s.upper())) for s in SPECIES}
    # MF6 6.8.1: SRC loading rates live in the SMASSRATE array (input-context pointer checked into the package)
    bnd = {s: mf6.get_value_ptr(mf6.get_var_address("SMASSRATE", s.upper(), "PROD")) for s in ["tce", "dce"]}
    ncell = p["nrow"] * p["ncol"]
    mask = np.ones(ncell)
    if not p["prod_in_cnc"]:
        sr0, sr1 = p["src_rows"]; sc0, sc1 = p["src_cols"]
        for i in range(sr0, sr1):
            for j in range(sc0, sc1):
                mask[i * p["ncol"] + j] = 0.0
    F = {"tce": production_coeff(p, "pce", "tce"), "dce": production_coeff(p, "tce", "dce")}
    parent = {"tce": "pce", "dce": "tce"}
    sol_species = {2: "pce", 3: "tce", 4: "dce"}
    mxit = 200
    t, tend = mf6.get_current_time(), mf6.get_end_time()
    while t < tend:
        dt = mf6.get_time_step()
        if p["lagged"]:   # trap variant: daughter source from the parent concentration of the previous step
            lagc = {s: x[s].copy() for s in SPECIES}
        mf6.prepare_time_step(dt)
        for sol in range(1, nsol + 1):
            mf6.prepare_solve(sol)
            s = sol_species.get(sol)
            if s in bnd:
                cpar = lagc[parent[s]] if p["lagged"] else x[parent[s]]
                bnd[s][:] = F[s] * np.maximum(cpar, 0.0) * mask
            for kiter in range(mxit):
                if mf6.solve(sol):
                    break
            else:
                raise RuntimeError(f"solution {sol} did not converge at t={t}")
            mf6.finalize_solve(sol)
        mf6.finalize_time_step()
        t = mf6.get_current_time()
    mf6.finalize()


def extract(ws, p):
    i, j = p["well"]
    out = {}
    series = {}
    for s in SPECIES:
        u = flopy.utils.HeadFile(os.path.join(ws, f"{s}.ucn"), text="CONCENTRATION")
        tt = np.concatenate([[0.0], u.get_times()])
        series[s] = np.concatenate([[0.0], u.get_alldata()[:, 0, i, j]])
    out["dce_well_25yr_ug_per_L"] = float(np.interp(25 * YR, tt, series["dce"]))
    c = series["tce"]; th = 5.0
    m = int(np.argmax(c >= th))
    out["time_tce_well_exceeds_5_ug_per_L_yr"] = float((tt[m - 1] + (th - c[m - 1]) * (tt[m] - tt[m - 1]) / (c[m] - c[m - 1])) / YR) if m > 0 else float("nan")
    out["pce_well_25yr_ug_per_L"] = float(np.interp(25 * YR, tt, series["pce"]))
    return out


def run(ws, **over):
    p = dict(P, **over)
    build(ws, p)
    run_coupled(ws, p)
    return extract(ws, p)


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
