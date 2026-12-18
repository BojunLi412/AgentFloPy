"""MSI01 reference: saltwater wedge in a confined coastal sand aquifer (vertical cross-section).

GWF + BUY + GWT, MF6 6.8.1.  Writes answer.json next to this script.
    python model.py            reference run
The function run(ws, **opt) is reused by verify.py and traps/run_traps.py.
"""
import json
import re
import sys
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
L = 800.0            # m, section length (x = 0 inland ... x = 800 shoreline)
TOP, BOT = -4.0, -28.0   # m, aquifer top and base
KH, KV = 25.0, 2.5   # m/d
POR = 0.30
AL, AT = 5.0, 0.5    # m
DIFF = 1.0e-9 * 86400.0   # m2/s -> m2/d
Q1, Q2 = 0.60, 0.39  # m3/d per metre of coast (period 1, period 2)
CL_SEA = 19000.0     # mg/L chloride
RHO_F, RHO_S = 1000.0, 1025.0   # kg/m3
SEA_LEVEL = 0.0
C_GHB = 5.0          # m2/d per sea-face cell
YEAR = 365.0
T1, T2 = 40.0, 10.0  # years
MW_DIST = 155.0      # m from the shoreline (cell centre), bottom layer
WIDTH = 1.0          # m, width of the modelled strip of coast (one row)


def build(ws, ncol=80, nlay=24, nstp_per_year=10, drhodc=None, sea="density_aux", ssm_sea=True,
          tight=True, complexity=None, aL=AL, aT=AT, kv=KV, scheme="TVD", q1=Q1, q2=Q2, t1=T1, t2=T2, width=WIDTH,
          ims_f=None, ims_t=None, xt3d_off=False):
    delr = L / ncol
    delv = (TOP - BOT) / nlay
    assert abs(delr * ncol - 800.0) < 1e-9 and abs(delv * nlay - 24.0) < 1e-9
    if drhodc is None:
        drhodc = (RHO_S - RHO_F) / CL_SEA          # kg/m3 per mg/L chloride
    sim = flopy.mf6.MFSimulation(sim_name="msi01", sim_ws=str(ws), exe_name=MF6)
    pd = [(t1 * YEAR, int(round(t1 * nstp_per_year)), 1.0), (t2 * YEAR, int(round(t2 * nstp_per_year)), 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    # tight=False: IMS file without closure criteria = MF6 defaults (dvclose 1e-3, rclose 0.1); complexity: flopy shortcut
    kw = (ims_f or dict(outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-7, "strict"])) if tight else {}
    if complexity:
        kw = dict(complexity=complexity)
    if not complexity:
        kw = dict(kw, linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300)
    imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", **kw)
    sim.register_ims_package(imsf, ["flow"])
    botm = [TOP - delv * (k + 1) for k in range(nlay)]
    zc = [TOP - delv * (k + 0.5) for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=width, top=TOP, botm=botm,
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KH, k33=kv)
    flopy.mf6.ModflowGwfic(gwf, strt=SEA_LEVEL)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, packagedata=[(0, drhodc, 0.0, "trans", "CONCENTRATION")])
    # inland boundary: prescribed freshwater inflow, uniform over the thickness, chloride 0
    wel = {0: [((k, 0, 0), q1 * width / nlay, 0.0) for k in range(nlay)],
           1: [((k, 0, 0), q2 * width / nlay, 0.0) for k in range(nlay)]}
    assert abs(sum(r[1] for r in wel[0]) - q1 * width) < 1e-9
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="INFLOW")
    cond = C_GHB * width * (24.0 / nlay) / (delr / 10.0)   # = 5 m2/d on the reference grid; scaled as Kh*dz/(dx/2) when refined
    j = ncol - 1
    if sea == "density_aux":       # sea level as a column of seawater: head 0, DENSITY 1025
        g = [((k, 0, j), SEA_LEVEL, cond, CL_SEA, RHO_S) for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY"], pname="SEA")
        aux = "CONCENTRATION"
    elif sea == "conc_aux":        # density from the concentration aux column (name matches the BUY species)
        g = [((k, 0, j), SEA_LEVEL, cond, CL_SEA) for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION"], pname="SEA")
        aux = "CONCENTRATION"
    elif sea == "efh":             # alternative formulation: equivalent freshwater head, no boundary density
        g = [((k, 0, j), SEA_LEVEL + (RHO_S / RHO_F - 1.0) * (SEA_LEVEL - zc[k]), cond, CL_SEA) for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CL_SEA"], pname="SEA")
        aux = "CL_SEA"
    elif sea == "no_density":      # TRAP: aux name that BUY does not recognise -> boundary treated as fresh water
        g = [((k, 0, j), SEA_LEVEL, cond, CL_SEA) for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CL_SEA"], pname="SEA")
        aux = "CL_SEA"
    elif sea == "efh_plus_density":   # TRAP: freshwater head AND seawater density (double counting)
        g = [((k, 0, j), SEA_LEVEL + (RHO_S / RHO_F - 1.0) * (SEA_LEVEL - zc[k]), cond, CL_SEA, RHO_S) for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY"], pname="SEA")
        aux = "CONCENTRATION"
    else:
        raise ValueError(sea)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", saverecord=[("HEAD", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    kw = (ims_t or dict(outer_dvclose=1e-4, inner_dvclose=1e-5, rcloserecord=[1e-5, "strict"])) if tight else {}
    if complexity:
        kw = dict(complexity=complexity)
    if not complexity:
        kw = dict(kw, linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300)
    imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", **kw)
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=width, top=TOP, botm=botm,
                            length_units="meters")
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    # cross-section: the transverse direction of the (mostly horizontal) flow is vertical -> ATH2; set all explicitly
    # full dispersion tensor (XT3D, the MF6 default); xt3d_off=True is the simplified formulation
    flopy.mf6.ModflowGwtdsp(gwt, alh=aL, alv=aL, ath1=aT, ath2=aT, atv=aT, diffc=DIFF, xt3d_off=True if xt3d_off else None)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("INFLOW", "AUX", "CONCENTRATION")]
    if ssm_sea:
        src.append(("SEA", "AUX", aux))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    return sim


def toe_distance(c_bottom, ncol):
    """Distance (m) from the shoreline to the most inland point of the bottom layer where chloride = 9,500 mg/L,
    linear interpolation between cell centres.  nan if the bottom layer never reaches 9,500 mg/L."""
    xc = (np.arange(ncol) + 0.5) * L / ncol
    thr = 0.5 * CL_SEA
    for j in range(ncol - 1):
        if c_bottom[j] < thr <= c_bottom[j + 1]:
            x = xc[j] + (thr - c_bottom[j]) / (c_bottom[j + 1] - c_bottom[j]) * (xc[j + 1] - xc[j])
            return float(L - x)
    return float("nan")


def run(ws, keep=False, **opt):
    ws = Path(ws)
    sim = build(ws, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    el = time.time() - t0
    assert ok, "MF6 failed"
    ncol = opt.get("ncol", 80)
    u = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION")
    kk = u.get_kstpkper()
    assert len(kk) == 2
    c1 = u.get_data(kstpkper=kk[0])
    c2 = u.get_data(kstpkper=kk[1])
    t_out = u.get_times()
    assert abs(t_out[0] - opt.get("t1", T1) * YEAR) < 1e-6 and abs(t_out[1] - (opt.get("t1", T1) + opt.get("t2", T2)) * YEAR) < 1e-6
    # monitoring well: bottom layer, cell centre 155 m from the shoreline (on the reference grid: column 65);
    # on refined grids interpolate linearly between the two neighbouring cell centres
    xc = (np.arange(ncol) + 0.5) * L / ncol
    cl_mw = float(np.interp(L - MW_DIST, xc, c2[-1, 0, :]))
    if ncol == 80:
        assert abs(xc[64] - (L - MW_DIST)) < 1e-9
    ans = {"toe_year40_m": toe_distance(c1[-1, 0, :], ncol), "toe_year50_m": toe_distance(c2[-1, 0, :], ncol),
           "cl_mw_year50_mgL": cl_mw}
    lst = (ws / "flow.lst").read_text()
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "flow.hds")).get_data()
    diag = {"mf6_seconds": round(el, 1), "flow_max_pct_discrepancy": max(pdis), "head_min_m": float(h.min()),
            "head_max_m": float(h.max()), "conc_min": float(min(c1.min(), c2.min())),
            "conc_max": float(max(c1.max(), c2.max()))}
    if not keep:
        for p in ws.glob("*"):
            if p.suffix in (".hds", ".ucn", ".cbc", ".bud"):
                p.unlink()
    return ans, diag


if __name__ == "__main__":
    t0 = time.time()
    ans, diag = run(HERE / "run")
    ans = {k: round(v, 3) for k, v in ans.items()}
    diag["workflow_seconds"] = round(time.time() - t0, 1)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "diagnostics": diag}, indent=1))
    print(json.dumps(ans), json.dumps(diag))
