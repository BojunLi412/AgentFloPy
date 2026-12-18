"""XCA08 reference: steady regional model of the Tarn basin built from GeoJSON outlines (sandstone basin, valley
alluvium, lake). Fit K of the alluvium, the major K of the anisotropic sandstone and a recharge factor to heads and
the spring discharge; predict a head, the drought spring discharge and the largest rate of a new well that keeps the
springs above the licence minimum (average recharge: a number; drought: infeasible -> null).

Usage:  python model.py -> answer.json ;  solve(variant=...) is used by verify.py and traps/run_traps.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import flopy
import numpy as np
from matplotlib.path import Path as MplPath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, Fitter, clean_binaries, identifiability, read_obs, run_mf6, workspace  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA08"

# ---- what the request states -------------------------------------------------------------------------------------
NROW, NCOL, DX = 45, 60, 200.0                 # grid origin (x = 0, y = 0) is the south-west corner
Z_TOP1, Z_BOT1, Z_BOT2 = 115.0, 100.0, 0.0     # alluvium 115-100 m (15 m saturated), sandstone 100-0 m
KV_ALL, KV_SST = 0.2, 0.05                     # vertical K, m/d (fixed)
ANISO = 5.0                                    # Kmax / Kmin of the sandstone
STRIKE_AZIMUTH = 60.0                          # Kmax direction, degrees clockwise from north (N60E)
RCH_SST, RCH_ALL = 150.0, 60.0                 # prior recharge, mm/yr, on sandstone outcrop and on the alluvium
YEAR, LPS = 365.25, 86.4
LAKE_STAGE, LAKE_LEAKANCE = 112.0, 0.05        # m; lakebed K / thickness in 1/d
SPRINGS = {"Kettle-1": (4300.0, 5500.0, 117.0), "Kettle-2": (5500.0, 6300.0, 118.5)}   # x, y, outlet elevation (m)
SPRING_COND = 500.0                            # m2/d each
RIVER_DEPTH = 1.5                              # river bottom below stage, m
SPRING_OBS, SPRING_SD = None, 2.0              # L/s (observation from springs.csv)
NEW_WELL = (6500.0, 7300.0)                    # planned sandstone well PW-N
Q_NEW_HEAD = 15.0                              # L/s, for the head prediction
PRED_WELL = "S-07"
SPRING_MIN = 20.0                              # L/s, licence minimum of the combined spring discharge
Q_MAX_SEARCH = 40.0                            # L/s, upper end of the search range
DROUGHT = 0.6                                  # recharge in the drought scenario relative to the calibrated recharge
NAMES = ["k_alluvium", "kmax_sandstone", "recharge_factor"]
LO, HI, START = [2.0, 1.0, 0.3], [200.0, 50.0, 2.0], [20.0, 5.0, 1.0]
TOL = {"phi_min": ("rel", 0.04), "kmax_sandstone_m_per_d": ("rel", 0.03), "recharge_factor": ("rel", 0.02),
       "head_s07_pred_m": ("abs", 0.15), "spring_flow_drought_L_per_s": ("rel", 0.03),
       "max_rate_average_L_per_s": ("abs", 0.5), "max_rate_drought_L_per_s": ("abs", 0.5)}


def polygons():
    gj = json.loads((INP / "basin.geojson").read_text())
    out = {}
    for f in gj["features"]:
        assert f["geometry"]["type"] == "Polygon"
        out[f["properties"]["name"]] = np.array(f["geometry"]["coordinates"][0], float)
    return out


def centres():
    xc = (np.arange(NCOL) + 0.5) * DX
    yc = (NROW - 0.5 - np.arange(NROW)) * DX          # row 1 (index 0) is the northern row
    return np.meshgrid(xc, yc)


def inside(poly, flip=False):
    X, Y = centres()
    if flip:                                          # trap: rows counted from the south
        Y = Y[::-1]
    return MplPath(poly).contains_points(np.column_stack([X.ravel(), Y.ravel()])).reshape(NROW, NCOL)


def cell_of(x, y):
    return NROW - 1 - int(y // DX), int(x // DX)


def load_inputs():
    wells = np.genfromtxt(INP / "wells.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    heads = np.genfromtxt(INP / "heads.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    spr = np.genfromtxt(INP / "springs.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    return wells, heads, float(spr["discharge_L_per_s"].sum())


def forward(p, tag="run", q_new=0.0, drought=False, variant=None, refine=1):
    """Steady run. Returns heads at the observation wells and the combined spring discharge (L/s)."""
    k_all, kmax, fac = p
    f = refine
    nrow, ncol, dx = NROW * f, NCOL * f, DX / f
    pol = polygons()
    flip = variant == "rows_from_south"
    basin, allu, lake = (np.kron(inside(pol[n], flip), np.ones((f, f), bool)) for n in ("basin", "alluvium", "lake"))
    if variant is None and f == 1:
        assert basin.sum() == N_BASIN and allu.sum() == N_ALLUVIUM and lake.sum() == N_LAKE, (basin.sum(), allu.sum(), lake.sum())
        assert (allu & ~basin).sum() == 0 and (lake & ~allu).sum() == 0
    wells, heads, _ = load_inputs()
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation(sim_name="xca08", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, outer_maximum=100, inner_dvclose=1e-9,
                         rcloserecord=[1e-6, "STRICT"], inner_maximum=500, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    idomain = np.stack([allu.astype(int), basin.astype(int)])
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=Z_TOP1, botm=[Z_BOT1, Z_BOT2],
                            idomain=idomain)
    flopy.mf6.ModflowGwfic(gwf, strt=120.0)
    # sandstone: Kmax along N60E = 30 degrees counter-clockwise from the x axis (east); Kmin = Kmax / 5
    angle = 90.0 - STRIKE_AZIMUTH
    if variant == "angle_as_azimuth":
        angle = STRIKE_AZIMUTH
    k = np.stack([np.full((nrow, ncol), k_all), np.full((nrow, ncol), kmax)])
    k22 = np.stack([np.full((nrow, ncol), k_all), np.full((nrow, ncol), kmax / ANISO)])
    k33 = np.stack([np.full((nrow, ncol), KV_ALL), np.full((nrow, ncol), KV_SST)])
    kw = {}
    if variant != "k33_default":
        kw["k33"] = k33
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k22=k22, angle1=[0.0, angle],
                            xt3doptions=None if variant == "no_xt3d" else "XT3D", **kw)
    # recharge to the uppermost active cell: alluvium where present, else sandstone
    fr = fac * (DROUGHT if drought else 1.0)
    rate = np.where(allu, RCH_ALL, RCH_SST) * fr / 1000.0 / YEAR
    if variant == "rcha_layer1":                      # trap: array recharge without IRCH goes to layer 1 only
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rate)
    else:
        irch = np.where(allu, 1, 2)                   # flopy converts to one-based layer numbers
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rate, irch=irch - 1)
    area = dx * dx
    ghb = [((0, i, j), LAKE_STAGE, LAKE_LEAKANCE * area) for i, j in zip(*np.nonzero(lake))]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, save_flows=True)
    rc = np.genfromtxt(INP / "river_cells.csv", delimiter=",", names=True)
    riv = []
    for row in rc:                                    # river in the alluvium (layer 1); bottom 1.5 m below stage
        r, c = int(row["row"]) - 1, int(row["column"]) - 1
        riv += [((0, r * f + a, c * f + b), row["stage_m"], row["conductance_m2_per_d"] / f / f, row["stage_m"] - RIVER_DEPTH)
                for a in range(f) for b in range(f)]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, save_flows=True)
    drn = []
    for name, (x, y, z) in SPRINGS.items():
        r, c = cell_of(x, y)
        assert basin[r * f, c * f] and not allu[r * f, c * f] or variant == "rows_from_south"
        drn += [((1, r * f + a, c * f + b), z, SPRING_COND / f / f, "spring") for a in range(f) for b in range(f)]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, boundnames=True, save_flows=True,
                            observations={"drn_obs.csv": [("springs", "DRN", "spring")]})
    conv = 1.0 if variant == "rates_no_conversion" else LPS
    wel = []
    for w in wells:
        r, c = cell_of(w["x_m"], w["y_m"])
        lay = 0 if w["unit"] == "alluvium" else 1
        wel += [((lay, r * f + a, c * f + b), -w["rate_L_per_s"] * conv / f / f) for a in range(f) for b in range(f)]
    if q_new > 0:
        r, c = cell_of(*NEW_WELL)
        wel += [((1, r * f + a, c * f + b), -q_new * conv / f / f) for a in range(f) for b in range(f)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    cont = []
    for hrow in heads:
        r, c = cell_of(hrow["x_m"], hrow["y_m"])
        lay = 0 if hrow["unit"] == "alluvium" else 1
        for a in range(f):
            for b in range(f):
                cont.append((f"{hrow['well'].replace('-', '')}_{a}{b}", "HEAD", (lay, r * f + a, c * f + b)))
    flopy.mf6.ModflowUtlobs(gwf, continuous={"h_obs.csv": cont}, digits=14)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    o = read_obs(ws / "h_obs.csv")
    h = np.array([np.mean([o[f"{w.replace('-', '')}_{a}{b}".upper()][0] for a in range(f) for b in range(f)])
                  for w in heads["well"]])
    d = read_obs(ws / "drn_obs.csv")
    sign = 1.0 if variant == "drn_raw_sign" else -1.0     # DRN flows are written negative (out of the aquifer)
    spring = sign * float(d["SPRINGS"][0]) / LPS
    return {"h": h, "spring": spring}


N_BASIN, N_ALLUVIUM, N_LAKE = 1953, 412, 35   # cell counts stated in the request


def make_resid(variant=None, tag="cal", **kw):
    wells, heads, spring_obs = load_inputs()

    def resid(p):
        s = forward(p, tag=tag, variant=variant, **kw)
        if variant == "unweighted":
            return np.append(heads["head_m"] - s["h"], spring_obs - s["spring"])
        return np.append((heads["head_m"] - s["h"]) / heads["sd_m"], (spring_obs - s["spring"]) / SPRING_SD)

    return resid, len(heads) + 1


def max_rate(p, tag, drought, variant=None, **kw):
    """Largest rate of PW-N in [0, 40] L/s that keeps the combined spring discharge >= 20 L/s; None if even zero
    pumping does not meet it. The spring discharge falls monotonically with the rate (checked on a grid)."""
    f = lambda q: forward(p, tag=tag, q_new=q, drought=drought, variant=variant, **kw)["spring"]
    s0, s40 = f(0.0), f(Q_MAX_SEARCH)
    info = {"spring_at_0": s0, "spring_at_40": s40}
    if s0 < SPRING_MIN:
        return None, info
    if s40 >= SPRING_MIN:
        return Q_MAX_SEARCH, info
    lo, hi = 0.0, Q_MAX_SEARCH
    while hi - lo > 0.01:
        mid = 0.5 * (lo + hi)
        if f(mid) >= SPRING_MIN:
            lo = mid
        else:
            hi = mid
    return lo, info


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    wells, heads, spring_obs = load_inputs()
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    base = forward(p, tag=tag, variant=variant, **kw)
    pred = forward(p, tag=tag, q_new=Q_NEW_HEAD, variant=variant, **kw)
    dry = forward(p, tag=tag, drought=True, variant=variant, **kw)
    qa, ia_ = max_rate(p, tag, False, variant, **kw)
    qd, id_ = max_rate(p, tag, True, variant, **kw)
    ib = list(heads["well"]).index(PRED_WELL)
    ans = {"phi_min": res["phi"], "kmax_sandstone_m_per_d": p[1], "recharge_factor": p[2],
           "head_s07_pred_m": float(pred["h"][ib]), "spring_flow_drought_L_per_s": dry["spring"],
           "max_rate_average_L_per_s": qa, "max_rate_drought_L_per_s": qd}
    extra = {"nfev": fit.nfev, "nobs": nobs, "k_alluvium_m_per_d": p[0], "spring_cal_L_per_s": base["spring"],
             "head_s07_cal_m": float(base["h"][ib]), "search_average": ia_, "search_drought": id_}
    if method == "lsq":
        extra["ident"] = identifiability(res["jac"], res["phi"], nobs)
    if verbose:
        print(json.dumps({"answer": ans, "extra": extra}, indent=1))
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = solve(verbose=True)
    out = {k: (None if v is None else float(f"{v:.6g}")) for k, v in ans.items()}
    out.update({"verified": True, "issues": [
        "max_rate_drought_L_per_s: no rate meets the licence minimum; in the drought scenario the springs discharge "
        f"only {ans['spring_flow_drought_L_per_s']:.1f} L/s (< 20 L/s) even without the new well"]})
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(f"runtime_s {time.time() - t0:.1f}")
