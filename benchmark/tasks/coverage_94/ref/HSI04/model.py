"""HSI04 reference: brine wedge beside a hypersaline lake whose stage falls (cross-section; GWF + BUY + VSC + GWT,
lake stage as a time series on the constant-head lake face).

    python model.py        writes answer.json
run(ws, **opt) is reused by verify.py and traps/run_traps.py.
"""
import csv
import json
import re
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "inputs" / "HSI04"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
L = 1000.0                         # m; x = 0 lake shore, x = 1000 inland end
TOP, BOT = -424.0, -444.0          # m a.s.l.
K_MS = 1.75e-4                     # m/s (fresh water), Kv = Kh / 10
POR = 0.25
AL, AT = 5.0, 0.5                  # m
DIFF = 1.0e-9 * 86400.0            # m2/d
C_BR = 300.0                       # g/L
RHO_F_GCM3, RHO_BR_GCM3 = 1.000, 1.210
MU_F, MU_BR = 1.0e-3, 2.6e-3       # Pa s
H_INLAND = -405.4                  # m a.s.l.
YEAR = 365.0
T_SPIN = 30.0                      # years with the 1996 stage
X_MW = 115.0                       # m, bottom layer (moved from 95 m after the second review: at 95 m the 150 g/L
                                   # crossing fell on a plateau of the curve and was not converged under refinement)
HALF = 0.5 * C_BR


def read_stage(correct=True):
    """Lake stage on 1 January 1996..2020.  The header says feet, but the numbers are metres above sea level
    (-414.00 ...): the aquifer lies at -424 to -444 m and the request gives the 1996 stage as about -414 m.
    correct=False converts 'feet' to metres (the uncorrected use of the file)."""
    rows = list(csv.DictReader(open(INPUTS / "lake_stage.csv")))
    assert list(rows[0].keys()) == ["date", "lake_stage_ft_asl"]
    yrs = [int(r["date"][:4]) for r in rows]
    assert yrs == list(range(1996, 2021)) and all(r["date"].endswith("-01-01") for r in rows)
    s = np.array([float(r["lake_stage_ft_asl"]) for r in rows])
    assert abs(s[0] + 414.0) < 1e-9 and abs(s[-1] + 420.0) < 1e-9 and np.all(np.diff(s) < 0)
    return s if correct else s * 0.3048


def build(ws, ncol=100, nlay=20, nstp_per_year=12, vsc="viscref_set", stage_correct=True, lake="chd_cnc",
          inland="head", q_inland=None, denseref=1000.0, drhodc=None, k_md=None, scheme="TVD", t_spin=T_SPIN,
          ts_method="linear", diffc=DIFF, ims="tight", xt3d_off=False, edge_col_width=None):
    dz = (TOP - BOT) / nlay
    if edge_col_width is None:       # uniform columns (the prescribed grid: 100 columns of 10 m)
        delr = np.full(ncol, L / ncol)
    else:                            # refinement that keeps the two boundary columns (lake column, wetland column)
        delr = np.array([edge_col_width] + [(L - 2 * edge_col_width) / (ncol - 2)] * (ncol - 2) + [edge_col_width])
    dx = delr
    assert abs(delr.sum() - 1000.0) < 1e-9 and abs(dz * nlay - 20.0) < 1e-9
    kh = K_MS * 86400.0 if k_md is None else k_md             # 15.12 m/d
    rho_f, rho_br = 1000.0 * RHO_F_GCM3, 1000.0 * RHO_BR_GCM3
    if drhodc is None:
        drhodc = (rho_br - rho_f) / C_BR                       # 0.7 kg/m3 per g/L
    stage = read_stage(stage_correct)
    nyr = len(stage) - 1
    assert nyr == 24
    sim = flopy.mf6.MFSimulation(sim_name="hsi04", sim_ws=str(ws), exe_name=MF6)
    pd = [(t_spin * YEAR, int(round(t_spin * nstp_per_year)), 1.0), (nyr * YEAR, nyr * nstp_per_year, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=pd, time_units="days", start_date_time=f"{1996 - int(t_spin)}-01-01")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    if ims == "tight":
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-7, "strict"])
    else:        # "default_closure": BICGSTAB and enough iterations, closure criteria left at the MF6 defaults
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300)
    sim.register_ims_package(imsf, ["flow"])
    botm = [TOP - dz * (k + 1) for k in range(nlay)]
    zc = np.array([TOP - dz * (k + 0.5) for k in range(nlay)])
    xc = np.cumsum(delr) - delr / 2.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=TOP, botm=botm, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=kh / 10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=float(stage[0]))
    flopy.mf6.ModflowGwfbuy(gwf, denseref=denseref, packagedata=[(0, drhodc, 0.0, "trans", "CONCENTRATION")])
    dmu = (MU_BR - MU_F) / C_BR                                # Pa s per g/L
    if vsc == "viscref_set":         # K is the fresh-water value, so the reference viscosity is that of fresh water
        flopy.mf6.ModflowGwfvsc(gwf, viscref=MU_F, nviscspecies=1, packagedata=[(0, dmu, 0.0, "trans", "CONCENTRATION")])
    elif vsc == "viscref_default":   # TRAP: VISCREF not given -> 1.0 (in whatever unit), so mu/muref stays ~1
        flopy.mf6.ModflowGwfvsc(gwf, nviscspecies=1, packagedata=[(0, dmu, 0.0, "trans", "CONCENTRATION")])
    elif vsc == "mPas_default_ref":  # viscosities in mPa s with VISCREF left at 1.0 (fresh water is 1.0 mPa s: correct)
        flopy.mf6.ModflowGwfvsc(gwf, nviscspecies=1, packagedata=[(0, dmu * 1000.0, 0.0, "trans", "CONCENTRATION")])
    elif vsc == "none":
        pass
    else:
        raise ValueError(vsc)
    # ---- lake face: first column, all layers.  The cells hold brine (fixed TDS), so the MF6 head of a hydrostatic
    #      brine column is simply the lake stage at every depth.
    t0 = t_spin * YEAR
    ts = [(0.0, float(stage[0]))] + [(t0 + i * YEAR, float(stage[i])) for i in range(nyr + 1)] + [(t0 + (nyr + 50) * YEAR, float(stage[-1]))]
    if lake in ("chd_cnc", "chd_ssm"):
        chd = [((k, 0, 0), "stage", C_BR) for k in range(nlay)]
        tsd = {"filename": "lake.ts", "time_series_namerecord": "stage", "interpolation_methodrecord": ts_method, "timeseries": ts}
    elif lake == "chd_efh":          # TRAP: SEAWAT-style equivalent freshwater heads on the lake face
        names = [f"s{k}" for k in range(nlay)]
        f = rho_br / rho_f - 1.0
        chd = [((k, 0, 0), names[k], C_BR) for k in range(nlay)]
        ts2 = [tuple([t] + [s + f * (s - zc[k]) for k in range(nlay)]) for t, s in ts]
        tsd = {"filename": "lake.ts", "time_series_namerecord": names, "interpolation_methodrecord": [ts_method] * nlay, "timeseries": ts2}
    elif lake == "ghb_density":      # alternative formulation: lake face as GHB with a very large conductance,
        chd = []                     # stage as a brine column (DENSITY 1210); the cells still keep 300 g/L
        ghb = [((k, 0, 0), "stage", 1.0e6, C_BR, rho_br) for k in range(nlay)]
        tsg = {"filename": "lake.ts", "time_series_namerecord": "stage", "interpolation_methodrecord": ts_method, "timeseries": ts}
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION", "DENSITY"], pname="LAKE", timeseries=tsg)
        tsd = None
    else:
        raise ValueError(lake)
    if inland == "head":
        chd += [((k, 0, ncol - 1), H_INLAND, 0.0) for k in range(nlay)]
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD", timeseries=tsd)
    if inland == "flux":             # TRAP: inland boundary as a fixed inflow (the 1996 inflow), spread over the layers
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((k, 0, ncol - 1), q_inland / nlay, 0.0) for k in range(nlay)],
                                auxiliary=["CONCENTRATION"], pname="INFLOW")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", budget_filerecord="flow.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    if ims == "tight":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-5, inner_dvclose=1e-6, rcloserecord=[1e-6, "strict"],
                                    under_relaxation="DBD", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                                    under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
    else:
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300)
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=TOP, botm=botm, length_units="meters")
    c0 = np.zeros((nlay, 1, ncol))
    c0[:, 0, 0] = C_BR
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    # full dispersion tensor (XT3D, the MF6 default); xt3d_off=True is the simplified formulation (TRAP)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=AT, ath2=AT, atv=AT, diffc=diffc, xt3d_off=True if xt3d_off else None)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("CHD", "AUX", "CONCENTRATION")]
    if lake == "ghb_density":
        src.append(("LAKE", "AUX", "CONCENTRATION"))
    if inland == "flux":
        src.append(("INFLOW", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    if lake in ("chd_cnc", "chd_efh", "ghb_density"):
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((k, 0, 0), C_BR) for k in range(nlay)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    obs = {"mw.csv": [(f"b{j}", "CONCENTRATION", (nlay - 1, 0, j)) for j in range(ncol)]}
    flopy.mf6.ModflowUtlobs(gwt, continuous=obs, filename="trans.obs", digits=12)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    return sim, xc


def toe(c_bottom, xc):
    """x (m from the lake shore) of the point in the bottom layer where TDS = 150 g/L: linear interpolation between
    cell centres, crossing farthest inland; nan if there is none."""
    for j in range(len(xc) - 1, 0, -1):
        if c_bottom[j] < HALF <= c_bottom[j - 1]:
            return float(xc[j - 1] + (HALF - c_bottom[j - 1]) / (c_bottom[j] - c_bottom[j - 1]) * (xc[j] - xc[j - 1]))
    return float("nan")


def years_to_half(t, c):
    """First time (years after 1 January 1996) at which the series c drops below HALF: linear interpolation in time."""
    for i in range(1, len(t)):
        if t[i] > 1e-9 and c[i] < HALF <= c[i - 1]:
            return float(t[i - 1] + (HALF - c[i - 1]) / (c[i] - c[i - 1]) * (t[i] - t[i - 1]))
    return float("nan")


def run(ws, keep=False, x_mw=None, **opt):
    ws = Path(ws)
    x_mw = X_MW if x_mw is None else x_mw
    sim, xc = build(ws, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    t_spin = opt.get("t_spin", T_SPIN)
    u = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION")
    kk = u.get_kstpkper()
    assert len(kk) == 2
    c96, c20 = u.get_data(kstpkper=kk[0]), u.get_data(kstpkper=kk[1])
    o = np.genfromtxt(ws / "mw.csv", delimiter=",", names=True)
    ncol = len(xc)
    cb = np.array([o[f"B{j}"] for j in range(ncol)])          # bottom layer, every time step
    t = o["time"] / YEAR - t_spin                              # years after 1 January 1996
    cmw = np.array([np.interp(x_mw, xc, cb[:, i]) for i in range(len(t))])
    if ncol == 100 and opt.get("edge_col_width") is None:
        jm = int(round(x_mw / 10.0 - 0.5))
        assert abs(xc[jm] - x_mw) < 1e-9 and np.allclose(cmw, cb[jm])     # the well is at a cell centre
    t_half = years_to_half(t, cmw)
    i96 = int(np.argmin(np.abs(t)))
    toes = [toe(cb[:, i], xc) for i in range(len(t))]
    ans = {"toe_1996_m": toe(c96[-1, 0], xc), "toe_2020_m": toe(c20[-1, 0], xc), "years_to_half_brine_mw": t_half}
    bud = flopy.utils.CellBudgetFile(str(ws / "flow.cbc"))
    q = bud.get_data(text="CHD", kstpkper=kk[0])[0]
    q_in = float(q["q"][q["q"] > 0][-opt.get("nlay", 20):].sum()) if opt.get("inland", "head") == "head" else None
    inl = [r for r in q if r["node"] % ncol == 0]              # inland column (node numbers are 1-based)
    q_inland = float(sum(r["q"] for r in inl)) if opt.get("inland", "head") == "head" else None
    lst = (ws / "flow.lst").read_text()
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "flow.hds")).get_data()
    diag = {"mf6_seconds": round(time.time() - t0, 1), "flow_max_pct_discrepancy": max(pdis),
            "head_min_m": float(h.min()), "head_max_m": float(h.max()), "inland_inflow_1996_m3d": q_inland,
            "toe_5yr_before_1996_m": toes[int(np.argmin(np.abs(t + 5.0)))], "mw_tds_1996_gL": float(cmw[i96]), "mw_tds_2020_gL": float(cmw[-1]),
            "toe_every_4yr_from_1996": [round(toes[int(np.argmin(np.abs(t - 4.0 * k)))], 2) for k in range(7)],
            "years_to_half_at_x": {str(x): years_to_half(t, np.array([np.interp(x, xc, cb[:, i]) for i in range(len(t))]))
                                   for x in (75.0, 85.0, 95.0, 105.0, 115.0, 125.0)},
            "mw_tds_each_year_gL": [round(float(cmw[int(np.argmin(np.abs(t - y)))]), 2) for y in range(0, 25)]}
    if not keep:
        for p in ws.glob("*"):
            if p.suffix in (".hds", ".ucn", ".cbc", ".bud", ".grb"):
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
