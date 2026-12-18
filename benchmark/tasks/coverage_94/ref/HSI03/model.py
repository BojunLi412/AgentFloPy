"""HSI03 reference: largest abstraction from a well line in a recharge-fed, two-unit coastal aquifer with an
offshore seabed boundary (vertical cross-section, 1 m of coast; GWF + BUY + GWT).

    python model.py     stage 1 (100 years, no pumping), then the search for the largest abstraction; answer.json
workflow(**opt) is reused by verify.py and traps/run_traps.py.
"""
import json
import re
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
X_OFF, X_ON = 200.0, 800.0        # m offshore / onshore; x = 0 at the shoreline, positive inland
B = 30.0                          # m, aquifer top 0 m (sea level), base -30 m
K_UP, K_LOW, Z_UNIT = 12.0, 60.0, -15.0   # m/d; contact between the units at -15 m
ANIS = 10.0                       # Kh / Kv
POR = 0.30
AL, ATH, ATV = 10.0, 1.0, 0.25    # m
DIFF = 1.0e-9 * 86400.0           # m2/d
YEAR = 365.0
RECH = 182.5e-3 / YEAR            # 182.5 mm/yr -> 5.0e-4 m/d
C_SEA, SG_SEA = 35.0, 1.025       # g/L TDS, specific gravity
RHO_F = 1000.0                    # kg/m3
LEAKANCE = 0.05 / 0.5             # seabed silt: Kv 0.05 m/d over 0.5 m -> 0.1 per day
XW, SCREEN = 505.0, (-12.0, -24.0)
LIMIT = 0.45                      # g/L TDS in the pumped water
T1, T2 = 100.0, 30.0              # years
Q_STEP = 5.0                      # m3/d per km of coast (search resolution)
Q_FIXED = 150.0                   # m3/d per km: the rate of the stated-rate key


def build(ws, years, c0=None, q_km=0.0, dx=10.0, nlay=20, nstp_per_year=12, ath2="set", sea="ghb_density",
          ssm_sea=True, denseref=RHO_F, drhodc=None, ims="tight", scheme="TVD", rech=RECH, obs_all=False,
          xt3d_off=False):
    ncol = int(round((X_OFF + X_ON) / dx))
    noff = int(round(X_OFF / dx))
    dz = B / nlay
    assert abs(ncol * dx - 1000.0) < 1e-9 and abs(noff * dx - 200.0) < 1e-9
    sim = flopy.mf6.MFSimulation(sim_name="hsi03", sim_ws=str(ws), exe_name=MF6)
    nstp = int(round(years * nstp_per_year))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YEAR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    if ims == "tight":
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-7, inner_dvclose=1e-8,
                                    rcloserecord=[1e-7, "strict"])
    elif ims == "default":                 # MF6 defaults for everything (CG, 25 outer iterations)
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims")
    elif ims == "default_closure":         # BICGSTAB and enough iterations, but the default closure criteria
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300)
    else:                                  # flopy shortcut: complexity SIMPLE / MODERATE / COMPLEX
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", complexity=ims, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imsf, ["flow"])
    botm = [-dz * (k + 1) for k in range(nlay)]
    zc = np.array([-dz * (k + 0.5) for k in range(nlay)])
    xc = -X_OFF + (np.arange(ncol) + 0.5) * dx
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm,
                            length_units="meters")
    kh = np.where(zc > Z_UNIT, K_UP, K_LOW)
    assert abs((kh == K_UP).sum() * dz - 15.0) < 1e-9
    k3 = kh[:, None, None] * np.ones((nlay, 1, ncol))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k3, k33=k3 / ANIS)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    rho_s = SG_SEA * RHO_F
    if drhodc is None:
        drhodc = (rho_s - RHO_F) / C_SEA                    # kg/m3 per g/L
    flopy.mf6.ModflowGwfbuy(gwf, denseref=denseref, packagedata=[(0, drhodc, 0.0, "trans", "CONCENTRATION")])
    rch = [((0, 0, j), rech, 0.0) for j in range(noff, ncol)]
    assert abs(len(rch) * dx - 800.0) < 1e-9
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH")
    cond = LEAKANCE * dx * 1.0
    if sea == "ghb_density":          # sea level as a column of sea water acting at the seabed (z = 0)
        g = [((0, 0, j), 0.0, cond, C_SEA, rho_s, 0.0) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY", "ELEVATION"], pname="SEA")
        aux = "CONCENTRATION"
    elif sea == "ghb_density_noelev":  # same without the ELEVATION aux (BUY then assumes the cell-centre elevation)
        g = [((0, 0, j), 0.0, cond, C_SEA, rho_s) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY"], pname="SEA")
        aux = "CONCENTRATION"
    elif sea == "ghb_no_density":      # TRAP: BUY cannot tell that the boundary water is sea water
        g = [((0, 0, j), 0.0, cond, C_SEA) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["TDS"], pname="SEA")
        aux = "TDS"
    elif sea == "chd":                 # TRAP: constant head at sea level in the top offshore cells
        g = [((0, 0, j), 0.0, C_SEA) for j in range(noff)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=g, auxiliary=["CONCENTRATION"], pname="SEA")
        aux = "CONCENTRATION"
    elif sea == "chd_cnc":             # TRAP variant: constant head and constant sea-water concentration
        g = [((0, 0, j), 0.0, C_SEA) for j in range(noff)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=g, auxiliary=["CONCENTRATION"], pname="SEA")
        aux = "CONCENTRATION"
    else:
        raise ValueError(sea)
    jw = int(np.argmin(np.abs(xc - XW)))
    if dx == 10.0:
        assert abs(xc[jw] - XW) < 1e-9
    lays = [k for k in range(nlay) if -dz * k <= SCREEN[0] + 1e-9 and botm[k] >= SCREEN[1] - 1e-9]
    assert abs(len(lays) * dz - 12.0) < 1e-9
    tk = kh[lays] * dz
    if q_km > 0:
        q = q_km / 1000.0                                   # m3/d per metre of coast
        w = [((k, 0, jw), -q * tk[i] / tk.sum()) for i, k in enumerate(lays)]
        assert abs(sum(r[1] for r in w) + q) < 1e-12
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=w, pname="WELLS")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", saverecord=[("HEAD", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    if ims == "tight":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-6, inner_dvclose=1e-7,
                                    rcloserecord=[1e-7, "strict"], under_relaxation="DBD", under_relaxation_theta=0.7,
                                    under_relaxation_kappa=0.1, under_relaxation_gamma=0.2,
                                    under_relaxation_momentum=0.0)
    elif ims == "default":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims")
    elif ims == "default_closure":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300)
    else:
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", complexity=ims, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm,
                            length_units="meters")
    if c0 is None:                                          # initial state: sea water offshore, fresh on land
        c0 = np.zeros((nlay, 1, ncol))
        c0[:, :, :noff] = C_SEA
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    xo = True if xt3d_off else None    # None = full dispersion tensor (XT3D, the MF6 default); True = XT3D_OFF (TRAP)
    if ath2 == "set":      # vertical transverse dispersivity of horizontally flowing water is ATH2 in MF6
        flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=DIFF, xt3d_off=xo)
    elif ath2 == "mt3d_style":   # TRAP: ALH, ATH1, ATV only -> ATH2 defaults to ATH1 (1 m instead of 0.25 m)
        flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=ATH, atv=ATV, diffc=DIFF)
    elif ath2 == "atv_as_ath":   # check of what the answer depends on: ATV for vertical flow = ATH
        flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATH, diffc=DIFF)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("RCH", "AUX", "CONCENTRATION")]
    if ssm_sea:
        src.append(("SEA", "AUX", aux))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    if sea == "chd_cnc":
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, j), C_SEA) for j in range(noff)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    obs = {"screen.csv": [(f"c{k}", "CONCENTRATION", (k, 0, jw)) for k in lays]}
    flopy.mf6.ModflowUtlobs(gwt, continuous=obs, filename="trans.obs", digits=12)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    return sim, dict(xc=xc, lays=lays, tk=tk, noff=noff, ncol=ncol)


def toe(c_bottom, xc):
    """x (m inland of the shoreline) of the most inland point of the bottom layer where TDS = 17.5 g/L, linear
    interpolation between cell centres (negative = offshore); nan if absent."""
    thr = 0.5 * C_SEA
    for j in range(len(xc) - 1, 0, -1):
        if c_bottom[j] < thr <= c_bottom[j - 1]:
            return float(xc[j - 1] + (thr - c_bottom[j - 1]) / (c_bottom[j] - c_bottom[j - 1]) * (xc[j] - xc[j - 1]))
    return float("nan")


def run(ws, years, **opt):
    ws = Path(ws)
    sim, g = build(ws, years, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    c = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION").get_data()
    o = np.genfromtxt(ws / "screen.csv", delimiter=",", names=True)
    cw = sum(o[f"C{k}"] * g["tk"][i] for i, k in enumerate(g["lays"])) / g["tk"].sum()    # flow-weighted (rates ~ Kh dz)
    cmean = np.mean([o[f"C{k}"] for k in g["lays"]], axis=0)
    lst = (ws / "flow.lst").read_text()
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "flow.hds")).get_data()
    res = {"toe_m": toe(c[-1, 0], g["xc"]), "cw_max": float(np.max(cw)), "cw_end": float(cw[-1]),
           "cmean_max": float(np.max(cmean)), "cmean_end": float(cmean[-1]),
           "flow_max_pct_discrepancy": max(pdis), "head_max_m": float(h.max()), "head_min_m": float(h.min()),
           "mf6_seconds": round(time.time() - t0, 1)}
    for p in ws.glob("*"):
        if p.suffix in (".hds", ".ucn", ".cbc", ".bud", ".grb"):
            p.unlink()
    return res, c


def workflow(ws, extraction="flow_weighted", q_lo=0.0, q_hi=300.0, log=None, **opt):
    """Stage 1, then bisection on the abstraction (multiples of Q_STEP).  Returns answers and a log of all runs."""
    ws = Path(ws)
    log = [] if log is None else log
    key = "cw_max" if extraction == "flow_weighted" else "cmean_max"
    s1, c1 = run(ws / "stage1", T1, **opt)
    log.append({"run": "stage 1", **s1})

    def pumped(q_km, tag):
        r, _ = run(ws / tag, T2, c0=c1, q_km=q_km, **opt)
        log.append({"run": f"stage 2, {q_km} m3/d/km", **r})
        return r

    lo, hi = int(round(q_lo / Q_STEP)), int(round(q_hi / Q_STEP))      # indices: lo feasible, hi infeasible
    r_hi = pumped(hi * Q_STEP, "s2_hi")
    if r_hi[key] <= LIMIT:          # only happens in wrong setups (trap runs): no limit below the upper bound
        rf = pumped(Q_FIXED, "s2_fixed")
        return ({"toe_stage1_m": s1["toe_m"], "q_max_m3d_per_km": float("inf"), "toe_at_q_max_m": float("nan"),
                 "tds_at_150_gL": rf["cw_end"] if extraction == "flow_weighted" else rf["cmean_end"]}, log)
    best = None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        r = pumped(mid * Q_STEP, "s2_trial")
        if r[key] <= LIMIT:
            lo, best = mid, r
        else:
            hi = mid
    if best is None:
        best = pumped(lo * Q_STEP, "s2_trial") if lo > 0 else s1
    rf = pumped(Q_FIXED, "s2_fixed")
    ans = {"toe_stage1_m": s1["toe_m"], "q_max_m3d_per_km": lo * Q_STEP, "toe_at_q_max_m": best["toe_m"],
           "tds_at_150_gL": rf["cw_end"] if extraction == "flow_weighted" else rf["cmean_end"]}
    return ans, log


if __name__ == "__main__":
    t0 = time.time()
    ans, log = workflow(HERE / "run")
    ans = {k: round(v, 3) for k, v in ans.items()}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "runs": log,
                                                       "workflow_seconds": round(time.time() - t0, 1)}, indent=1))
    print(json.dumps(ans), round(time.time() - t0, 1))
    for r in log:
        print(r)
