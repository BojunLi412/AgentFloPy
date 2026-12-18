"""XPS06 reference: brine up-coning beneath a municipal supply well (GWF + GWT + BUY + VSC).

Freshwater sand aquifer -20 .. -80 m (8 layers x 5 m over 20 layers x 1 m, confined above).  Beneath it a 10-m shale
(-80 .. -90 m, Kv 5e-4 m/d) separates it from a brine sandstone whose DST gauge pressure is 902 kPa at -90 m
(brine 120 g/L TDS, 1084 kg/m3).  The shale + brine sandstone are represented by a GHB on every bottom-layer
cell: conductance = Kv * cell area / 10 m, boundary head = POINT-WATER head of the brine at -90 m
(h = z + p/(rho_b g)), aux CONCENTRATION = 120 g/L (BUY species and SSM), aux ELEVATION = -90 m.
Far field (outer ring of cells): CHD 2.0 m, fresh.  Supply well screened -50 .. -70 m (layers 7-10),
3000 m3/d for 10 years, split over the screened cells in proportion to their thickness.

run_case options (defaults = reference):
  brine_head  'pointwater' | 'freshwater' (equivalent freshwater head from the DST, SEAWAT habit)
  elev_aux    True | False      (MF6 default: the cell-centre elevation)
  aux_name    'CONCENTRATION' | other (BUY looks for CONCENTRATION)
  vsc         'ok' | 'viscref_default' | 'none'
  ghb_ssm     True | False
  wellconc    'flow_weighted' | 'top_cell'
  refine      1 | 2 ; nstp (steps per year)
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS06")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
G = 9.81
ZTOP, ZBOT = -20.0, -80.0
NLAY0 = 12
H0 = 2.0
Q = 3000.0
YEARS = 10
KV_SH, B_SH = 5.0e-4, 10.0
DEFAULTS = dict(brine_head="pointwater", elev_aux=True, aux_name="CONCENTRATION", vsc="ok", ghb_ssm=True,
                wellconc="flow_weighted", refine=1, nstp=12, screen=(-50.0, -70.0), q=Q, kv_sh=KV_SH,
                rl=None, rv=None, widths_file="grid_widths.csv", nlay0=NLAY0, layering="finebottom")


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    dst = pd.read_csv(os.path.join(INP, "dst_brine_sandstone.csv")).iloc[0]
    w = pd.read_csv(os.path.join(INP, o["widths_file"])).width_m.values
    rl = o["rl"] or o["refine"]
    rv = o["rv"] or o["refine"]
    if rl > 1:
        w = np.repeat(w / rl, rl)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    n = len(w)
    edges = np.concatenate([[0.0], np.cumsum(w)])
    xc = 0.5 * (edges[1:] + edges[:-1])
    ic = n // 2
    if o["layering"] == "finebottom":
        # 8 layers of 5 m (-20..-60 m) and 20 layers of 1 m (-60..-80 m); rv splits every layer
        thk = [5.0] * 8 + [1.0] * 20
    else:
        thk = [(ZTOP - ZBOT) / o["nlay0"]] * o["nlay0"]
    thk = [t / rv for t in thk for _ in range(rv)]
    nlay = len(thk)
    botm = list(ZTOP - np.cumsum(thk))
    zc = np.array([ZTOP - np.sum(thk[:k]) - 0.5 * thk[k] for k in range(nlay)])
    kscr = [k for k in range(nlay) if o["screen"][1] < zc[k] < o["screen"][0]]
    wq = np.array([thk[k] for k in kscr]) / np.sum([thk[k] for k in kscr])   # pumping share ~ thickness
    sim = flopy.mf6.MFSimulation(sim_name="xps06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(YEARS * 365.25, YEARS * o["nstp"], 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex", outer_dvclose=1e-6,
                                inner_dvclose=1e-8, linear_acceleration="bicgstab")
    sim.register_solution_package(imsf, ["gwf"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="gwt.ims", complexity="complex", outer_dvclose=1e-4,
                                inner_dvclose=1e-6, outer_maximum=200, linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["gwt"])
    for m, cls in ((gwf, flopy.mf6.ModflowGwfdis), (gwt, flopy.mf6.ModflowGwtdis)):
        cls(m, nlay=nlay, nrow=n, ncol=n, delr=w, delc=w, top=ZTOP, botm=botm, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=15.0, k33=1.5, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    rho_b = 1000.0 + 0.7 * dst.fluid_TDS_g_per_L
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, nrhospecies=1,
                            packagedata=[(0, 0.7, 0.0, "gwt", "CONCENTRATION")])
    if o["vsc"] == "ok":
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.002e-3, nviscspecies=1,
                                packagedata=[(0, 1.98e-6, 0.0, "gwt", "CONCENTRATION")])
    elif o["vsc"] == "viscref_default":
        flopy.mf6.ModflowGwfvsc(gwf, nviscspecies=1, packagedata=[(0, 1.98e-6, 0.0, "gwt", "CONCENTRATION")])
    chd = [[(k, i, j), H0, 0.0] for k in range(nlay) for i in range(n) for j in range(n)
           if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD")
    zg = dst.gauge_elev_m
    p = dst.shut_in_pressure_kPa * 1000.0
    if o["brine_head"] == "pointwater":
        hb = zg + p / (rho_b * G)
    else:
        hb = zg + p / (1000.0 * G)
    ghb = []
    for i in range(1, n - 1):
        for j in range(1, n - 1):
            rec = [(nlay - 1, i, j), hb, o["kv_sh"] * w[i] * w[j] / B_SH, dst.fluid_TDS_g_per_L]
            if o["elev_aux"]:
                rec.append(zg)
            ghb.append(rec)
    aux = [o["aux_name"]] + (["ELEVATION"] if o["elev_aux"] else [])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=aux, pname="BRINE")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, ic, ic), -o["q"] * f, 0.0] for k, f in zip(kscr, wq)],
                            auxiliary=["CONCENTRATION"], pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("BUDGET", "ALL"), ("HEAD", "LAST")])
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.30)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    flopy.mf6.ModflowGwtdsp(gwt, alh=2.0, alv=2.0, ath1=0.2, ath2=0.2, atv=0.2, diffc=8.64e-5)
    srcs = [("CHD", "AUX", "CONCENTRATION"), ("WEL", "AUX", "CONCENTRATION")]
    if o["ghb_ssm"]:
        srcs.append(("BRINE", "AUX", o["aux_name"]))
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, "\n".join(out[-15:])
    return post(ws, o, ic, kscr, zc, nlay, wq)


def post(ws, o, ic, kscr, zc, nlay, wq):
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times())
    if o["wellconc"] == "flow_weighted":
        cw = np.array([np.dot(cf.get_data(totim=t)[kscr, ic, ic], wq) for t in times]) * 1000.0
    else:
        cw = np.array([cf.get_data(totim=t)[kscr[0], ic, ic] for t in times]) * 1000.0
    yrs = times / 365.25
    i = np.where(cw >= 500.0)[0]
    if len(i) == 0:
        y500 = float("nan")
    else:
        a = i[0]
        y500 = float(yrs[a]) if a == 0 else float(yrs[a - 1] + (500.0 - cw[a - 1]) / (cw[a] - cw[a - 1]) *
                                                (yrs[a] - yrs[a - 1]))
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    q = cbc.get_data(text="GHB", totim=times[-1])[0]["q"]
    c_end = cf.get_data(totim=times[-1])
    col = c_end[:, ic, ic]
    # elevation of the 1 g/L isochlor beneath the well (searching upward from the bottom layer)
    z10 = float("nan")
    for k in range(nlay - 1, 0, -1):
        if col[k] >= 1.0 > col[k - 1]:
            z10 = float(zc[k] + (col[k] - 1.0) / (col[k] - col[k - 1]) * (zc[k - 1] - zc[k]))
            break
    ans = {
        "tds_pumped_10yr_mgL": round(float(cw[-1]), 1),
        "brine_inflow_10yr_m3d": round(float(q[q > 0].sum()), 2),
        "years_to_500_mgL": round(y500, 2),
        "z_1gL_below_well_10yr_m": round(z10, 2),
    }
    ans["_diag"] = {"net_ghb_m3d": float(q.sum()), "cw_yearly": [round(float(v), 1) for v in cw[o["nstp"] - 1::o["nstp"]]]}
    return ans


if __name__ == "__main__":
    ans = run_case(os.path.join(HERE, "work", "ref"))
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = []
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)
