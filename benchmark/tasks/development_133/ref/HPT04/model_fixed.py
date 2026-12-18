"""HPT04 reference for the fixed request text (text fix 2026-11-16).

Spill particles in a two-aquifer system with an old farm well screened in both sands (it short-circuits the clay)
and a fen (DRN cells, PRT stop zone). GWF + PRT in one simulation, three layers.
Outputs: fraction of the 400 particles that end at the well, fraction that ends at the fen, median travel time to
the well.

What the fixed text settles: the upper screen is 18-24 m (6 m) inside a layer that spans 18-32 m (about 9.7 m
saturated at the well). The text now says that each screen is connected to its cell through the Thiem conductance
of its SCREENED LENGTH, C = 2 pi Kh L / ln(re / rw), L = 6 m and 14 m, re = 0.14 x cell diagonal = 4.95 m
(193.2 and 676.3 m2/d). The original reference used MAW with CONDEQN THIEM, for which MODFLOW 6 resets the screen
to the cell top and bottom, so its upper connection drew over the whole saturated thickness (about 308 m2/d).

How it is built here: MAW with CONDEQN SPECIFIED. MODFLOW 6 multiplies a SPECIFIED conductance in a convertible
cell by the cell's saturated fraction, so the input value of the upper connection is divided by that fraction and
the flow model is rerun until the conductance MODFLOW 6 reports (MAW observation CONDUCTANCE) equals the target.
The lower sand is confined, so its conductance is used as given.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; under 1 min)
"""
import json
import os
import time

import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
GPM = 0.003785411784 * 1440.0          # m3/d per US gpm
INCH = 0.0254
TOP, BOTM = 32.0, [18.0, 14.0, 0.0]
KH, KV = [20.0, 0.02, 30.0], [2.0, 0.02, 3.0]
POR = [0.30, 0.45, 0.25]               # effective porosity (not the specific yield)
RCH_IN, HW, HE = 8.0, 31.0, 26.0
Q_GPM, XW, YW, RW = 110.0, 1112.5, 712.5, 0.10
SCREENS = [(0, 24.0, 18.0), (2, 14.0, 0.0)]      # (layer, screen top, screen bottom)
WET = (1300.0, 1600.0, 900.0, 1200.0)
WET_ELEV, LEAK = 27.0, 0.8
Lx, Ly, DX = 2000.0, 1500.0, 25.0
RE = 0.14 * np.hypot(DX, DX)           # Peaceman effective radius of a 25 m square cell, 4.9497 m


def thiem_screen_conductances(re=RE):
    """Thiem conductance of each screen for its screened length: 2 pi Kh L / ln(re / rw)."""
    return [2.0 * np.pi * KH[lay] * (zt - zb) / np.log(re / RW) for lay, zt, zb in SCREENS]


def build_run(ws, well="maw_specified", cond_in=None, f_upper=None, prt=True, newton=True, nside=20,
              dvclose=1e-8, stopzone=True, refine=1):
    """well: 'maw_specified' (cond_in = input conductances of the two connections), 'maw_thiem' (the original
    reference: MF6 uses the full cell thickness) or 'wel_split' (fixed split, f_upper = share of the upper screen).
    refine: 1 = the 25 m grid of the request. An odd refine > 1 (grid check only) splits every cell refine x refine;
    the well is connected to the fine cell at the well, and capture is still counted on the 25 m footprint."""
    dx = DX / refine
    ncol, nrow, nlay = int(round(Lx / dx)), int(round(Ly / dx)), 3
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="hpt04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=[1, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=29.0)
    chd = [((l, i, 0), HW) for l in range(nlay) for i in range(nrow)]
    chd += [((l, i, ncol - 1), HE) for l in range(nlay) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    r = RCH_IN * INCH / YR
    # recharge enters across the water table: IFLOWFACE -1 assigns it to the top face for PRT
    rspd = [((0, i, j), r, -1) for i in range(nrow) for j in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["IFLOWFACE"])
    x0, x1, y0, y1 = WET
    wet = [(0, i, j) for i in range(nrow) for j in range(ncol)
           if x0 < (j + 0.5) * dx < x1 and y0 < Ly - (i + 0.5) * dx < y1]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[(c, WET_ELEV, LEAK * dx * dx) for c in wet])
    i, j = row(YW), col(XW)
    q = Q_GPM * GPM
    wcells = [(lay, i, j) for lay, _, _ in SCREENS]          # cells the well is connected to
    h = refine // 2                                          # capture footprint = the 25 m cell of the request
    capcells = [(lay, ii, jj) for lay, _, _ in SCREENS for ii in range(i - h, i + h + 1) for jj in range(j - h, j + h + 1)]
    if well in ("maw_specified", "maw_thiem"):
        eqn = "SPECIFIED" if well == "maw_specified" else "THIEM"
        hk = cond_in if well == "maw_specified" else [0.0, 0.0]
        flopy.mf6.ModflowGwfmaw(
            gwf, nmawwells=1, packagedata=[(0, RW, 0.0, 28.0, eqn, 2)],
            connectiondata=[(0, n, wcells[n], SCREENS[n][1], SCREENS[n][2], hk[n], 0.0) for n in range(2)],
            perioddata={0: [(0, "RATE", -q)]},
            observations={"maw.csv": [("c1", "CONDUCTANCE", (0, 0)), ("c2", "CONDUCTANCE", (0, 1)),
                                      ("q1", "MAW", (0, 0)), ("q2", "MAW", (0, 1)), ("hw", "HEAD", (0,))]})
    elif well == "wel_split":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wcells[0], -q * f_upper), (wcells[1], -q * (1 - f_upper))])
    else:
        raise ValueError(well)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0,
                               linear_acceleration="BICGSTAB", outer_maximum=500, inner_maximum=500)
    sim.register_solution_package(ims, ["gwf"])
    if prt:
        prtm = flopy.mf6.ModflowPrt(sim, modelname="prt")
        flopy.mf6.ModflowPrtdis(prtm, **dis)
        iz = np.zeros((nlay, nrow, ncol), dtype=int)
        for c in wet:
            iz[c] = 1                                        # fen cells are a stop zone (weak sinks otherwise)
        flopy.mf6.ModflowPrtmip(prtm, porosity=POR, izone=iz)
        s = 200.0 / nside
        xs = 500.0 + s / 2 + s * np.arange(nside)
        ys = 650.0 + s / 2 + s * np.arange(nside)
        # local z = 1 in a layer-1 cell: the water table
        pts = [(n, (0, row(y), col(x)), x, y, 1.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
        flopy.mf6.ModflowPrtprp(prtm, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                                local_z=True, exit_solve_tolerance=1e-6, extend_tracking=True,
                                istopzone=1 if stopzone else 0)
        flopy.mf6.ModflowPrtoc(prtm, trackcsv_filerecord="prt.csv")
        flopy.mf6.ModflowPrtfmi(prtm)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
        ems = flopy.mf6.ModflowEms(sim)
        sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    info = {}
    hds = gwf.output.head().get_data()
    info["head_well_cells_m"] = [float(hds[c]) for c in wcells]
    if well.startswith("maw"):
        mo = pd.read_csv(os.path.join(ws, "maw.csv"))
        info.update(maw_cond_upper=float(mo["C1"].iloc[-1]), maw_cond_lower=float(mo["C2"].iloc[-1]),
                    maw_q_upper=float(mo["Q1"].iloc[-1]), maw_q_lower=float(mo["Q2"].iloc[-1]),
                    maw_head=float(mo["HW"].iloc[-1]))
        info["upper_share"] = info["maw_q_upper"] / (info["maw_q_upper"] + info["maw_q_lower"])
    else:
        info["upper_share"] = f_upper
    if not prt:
        return None, info

    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    node = lambda c: c[0] * nrow * ncol + c[1] * ncol + c[2] + 1
    wn = {node(c) for c in capcells}
    zn = {node(c) for c in wet}
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    dest, tw = {}, {}
    for irpt, g in df.sort_values("t", kind="stable").groupby("irpt"):
        for c, t in zip(g.icell.values, g.t.values):
            if c in wn:                                      # first entry into a cell the well is screened in
                dest[irpt] = "well"
                tw[irpt] = t - g.trelease.values[0]
                break
            if c in zn and stopzone:                         # reaches a fen cell first
                dest[irpt] = "wetland"
                break
        else:
            dest[irpt] = "wetland" if g.icell.values[-1] in zn else "other"
    d = pd.Series(dest)
    ans = {"frac_well": float((d == "well").mean()), "frac_wetland": float((d == "wetland").mean()),
           "median_travel_time_well_yr": float(np.median(list(tw.values())) / YR) if tw else float("nan")}
    info["frac_other"] = float((d == "other").mean())
    info["status"] = {int(a): int(b) for a, b in term.istatus.value_counts().items()}
    info["n_particles"] = int(len(d))
    return ans, info


def run_fixed(ws, newton=True, nside=20, dvclose=1e-8, re=None, targets=None, rtol=1e-8, verbose=False, refine=1):
    """MAW SPECIFIED whose effective conductances equal the Thiem values of the screened lengths."""
    re = RE / refine if re is None else re                   # effective radius of the cell the well sits in
    c_t = list(targets) if targets is not None else thiem_screen_conductances(re)
    c_in = list(c_t)
    for it in range(30):                                     # flow-only runs to find the input conductance
        _, info = build_run(ws, cond_in=c_in, prt=False, newton=newton, dvclose=dvclose, refine=refine)
        err = [info["maw_cond_upper"] / c_t[0] - 1.0, info["maw_cond_lower"] / c_t[1] - 1.0]
        if verbose:
            print(it, c_in, info["maw_cond_upper"], info["maw_cond_lower"], info["upper_share"])
        if max(abs(e) for e in err) < rtol:
            break
        c_in = [c_in[0] * c_t[0] / info["maw_cond_upper"], c_in[1] * c_t[1] / info["maw_cond_lower"]]
    else:
        raise RuntimeError("conductance iteration did not converge")
    ans, info = build_run(ws, cond_in=c_in, prt=True, newton=newton, nside=nside, dvclose=dvclose, refine=refine)
    info.update(target_cond=c_t, input_cond=c_in, iterations=it + 1, re_m=float(re),
                saturated_fraction_upper=info["maw_cond_upper"] / c_in[0])
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run_fixed(os.path.join(HERE, "ws_fixed"), verbose=True)
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    assert abs(ans["frac_well"] + ans["frac_wetland"] - 1.0) < 1e-12 and info["frac_other"] == 0.0
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
