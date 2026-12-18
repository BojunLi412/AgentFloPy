"""Independent verification of XFW02 (writes verification.json).
- time refinement: 120 -> 240 steps; Newton-Raphson formulation (all searches bracketed in [0, 1000] gpm, which
  contains the answer: the rule already fails at 1000 gpm on the task grid)
- grid refinement: 250 ft -> 83.3 ft cells; the creek centreline is re-intersected with the fine grid (same streambed
  profile), the gauge and the tributary stay at the same along-stream position
- hand checks: (a) SFR mass balance at the gauge (inflows + all reach-aquifer exchange upstream of the gauge);
  (b) Manning depth at the gauge from the surveyed cross-section with MF6's composite (segment-sum) conveyance
  (ft, s units) vs the simulated depth;
  (c) Glover-Balmer analytical stream depletion for the well distance (order-of-magnitude check)
"""
import os, sys, json, csv, shutil
import numpy as np
from math import erfc, sqrt
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import flopy  # noqa: E402

TOL = {"gauge_baseline_cfs": ("rel", 0.01), "gauge_depth_baseline_ft": ("abs", 0.03),
       "max_rate_gpm": ("rel", 0.04), "depletion_pct_at_max": ("abs", 2.0)}
FINE = os.path.join(HERE, "verify_runs", "fine_inputs")


def make_fine_inputs(f=3):
    """Re-intersect the creek with the refined grid; write fine inputs + gauge/trib reach numbers."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("mk", os.path.join(HERE, "make_inputs.py"))
    os.makedirs(FINE, exist_ok=True)
    nr, nc, d = 40 * f, 60 * f, 250.0 / f
    yc = lambda x: 5125.0 + 900.0 * np.sin(2 * np.pi * x / 7500.0)
    top_fn = lambda x, y: 320.0 - 0.0025 * x + 0.008 * np.abs(y - yc(x))
    xc = (np.arange(nc) + 0.5) * d
    ycen = 10000.0 - (np.arange(nr) + 0.5) * d
    X, Y = np.meshgrid(xc, ycen)
    np.savetxt(os.path.join(FINE, "land_surface_ft.txt"), np.round(top_fn(X, Y), 2), fmt="%.2f")
    xs = np.linspace(0.0, 15000.0, 600001)
    ys = yc(xs)
    col = np.minimum((xs // d).astype(int), nc - 1)
    row = np.minimum(((10000.0 - ys) // d).astype(int), nr - 1)
    seg = np.hypot(np.diff(xs), np.diff(ys))
    key = list(zip(row[:-1], col[:-1]))
    reaches, cur, L, s0 = [], key[0], 0.0, 0.0
    for rc, l in zip(key, seg):
        if rc != cur:
            reaches.append((cur, L, s0)); s0 += L; cur, L = rc, 0.0
        L += l
    reaches.append((cur, L, s0))
    with open(os.path.join(FINE, "willow_creek_reaches.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["reach", "row", "col", "length_ft", "streambed_top_ft", "slope"])
        for i, ((r, c), L, s) in enumerate(reaches):
            w.writerow([i + 1, r + 1, c + 1, round(L, 3), round(315.0 - 0.0021 * (s + 0.5 * L), 4), 0.0021])
    shutil.copy(os.path.join(model.INP, "channel_cross_section.csv"), FINE)
    # along-stream positions of the coarse gauge (downstream end of reach 80) and tributary (reach 46)
    coarse = list(csv.DictReader(open(os.path.join(model.INP, "willow_creek_reaches.csv"))))
    s_end = np.cumsum([float(r["length_ft"]) for r in coarse])
    s_gauge, s_trib = s_end[model.GAUGE - 1], s_end[model.TRIB - 2] + 0.5 * float(coarse[model.TRIB - 1]["length_ft"])
    ends = np.array([r[2] + r[1] for r in reaches])
    starts = np.array([r[2] for r in reaches])
    g = int(np.argmin(abs(ends - s_gauge))) + 1
    t = int(np.where((starts <= s_trib) & (ends > s_trib))[0][0]) + 1
    return nr, nc, d, g, t, float(s_gauge), float(ends[g - 1])


def run_fine(ws):
    nr, nc, d, g, t, sg, sgf = make_fine_inputs()
    # patch the model module constants for the fine grid (restored afterwards)
    saved = (model.INP, model.NR, model.NC, model.D, model.GAUGE, model.TRIB)
    model.INP, model.NR, model.NC, model.D, model.GAUGE, model.TRIB = FINE, nr, nc, d, g, t
    try:
        r = model.solve(ws, {"hi": 1000.0})
    finally:
        model.INP, model.NR, model.NC, model.D, model.GAUGE, model.TRIB = saved
    r["_fine_grid"] = dict(nrow=nr, ncol=nc, cell=d, gauge_reach=g, trib_reach=t, s_gauge_coarse=sg, s_gauge_fine=sgf)
    return r


def _one(a):
    n, c = a
    try:
        if n == "grid_83ft":
            return n, run_fine(os.path.join(HERE, "verify_runs", n))
        return n, model.solve(os.path.join(HERE, "verify_runs", n), dict(c, hi=1000.0))
    except Exception as e:  # noqa: BLE001
        return n, {"error": str(e)[-500:]}


def hand_checks(ref):
    ws = os.path.join(HERE, "verify_runs", "reference", "q0")
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw02.sfr.cbc"))
    kk = cb.get_kstpkper()[-1]
    gwf = cb.get_data(text="GWF", kstpkper=kk)[0]
    # SFR budget file, GWF term: q > 0 = flow from the aquifer into the reach (checked against the gauge flow)
    qg = gwf["q"][gwf["node"] <= model.GAUGE].sum()
    inflow = (12.0 + 2.0) * model.CFS
    mb_gauge_cfs = (inflow + qg) / model.CFS
    # Manning depth at the gauge (US units, Q in cfs) on the surveyed section
    xs = [(float(r["station_ft"]), float(r["elevation_above_thalweg_ft"]))
          for r in csv.DictReader(open(os.path.join(model.INP, "channel_cross_section.csv")))]
    rows = list(csv.DictReader(open(os.path.join(model.INP, "willow_creek_reaches.csv"))))
    rtp = float(rows[model.GAUGE - 1]["streambed_top_ft"])

    def area_perim(dep):
        a = p = 0.0
        for (x0, z0), (x1, z1) in zip(xs[:-1], xs[1:]):
            h0, h1 = max(dep - z0, 0.0), max(dep - z1, 0.0)
            if h0 == 0 and h1 == 0:
                continue
            if h0 > 0 and h1 > 0:
                a += 0.5 * (h0 + h1) * (x1 - x0); p += np.hypot(x1 - x0, z1 - z0)
            else:   # partially wetted segment
                frac = (h0 if h0 > 0 else h1) / abs(z1 - z0)
                dx, dz = (x1 - x0) * frac, abs(z1 - z0) * frac
                a += 0.5 * (h0 + h1) * dx; p += np.hypot(dx, dz)
        return a, p

    def qman(dep):
        """MF6 composite conveyance: sum over cross-section segments of a_i (a_i / p_i)^(2/3) / n (ft, s)."""
        conv = 0.0
        for (x0, z0), (x1, z1) in zip(xs[:-1], xs[1:]):
            a = p = 0.0
            h0, h1 = max(dep - z0, 0.0), max(dep - z1, 0.0)
            if h0 > 0 and h1 > 0:
                a, p = 0.5 * (h0 + h1) * (x1 - x0), np.hypot(x1 - x0, z1 - z0)
            elif h0 > 0 or h1 > 0:
                frac = (h0 if h0 > 0 else h1) / abs(z1 - z0)
                dx, dz = (x1 - x0) * frac, abs(z1 - z0) * frac
                a, p = 0.5 * (h0 + h1) * dx, np.hypot(dx, dz)
            if p > 0:
                conv += a * (a / p) ** (2.0 / 3.0) / 0.045
        return 1.486 * conv * sqrt(0.0021)

    lo, hi = 1e-4, 4.6
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if qman(mid) < ref["gauge_baseline_cfs"] else (lo, mid)
    dep_hand = 0.5 * (lo + hi)
    # Glover-Balmer: distance well-creek ~ 1,600 ft, T = Kh*b_sat (~120 ft/d * ~60 ft), Sy 0.18, t = 120 d
    hds = flopy.utils.HeadFile(os.path.join(ws, "xfw02.hds")).get_data()
    bsat = hds[0, 15, 26] - (258.0 - 0.0025 * 6625.0)
    T = 120.0 * bsat
    dist = 6125.0 - (5125.0 + 900.0 * np.sin(2 * np.pi * 6625.0 / 7500.0))
    glover = 100.0 * erfc(sqrt(dist ** 2 * 0.18 / (4.0 * T * 120.0)))
    return {"sfr_mass_balance_gauge_cfs": mb_gauge_cfs, "model_gauge_cfs": ref["gauge_baseline_cfs"],
            "manning_depth_hand_ft (composite conveyance, ft-s)": dep_hand,
            "model_depth_ft": ref["gauge_depth_baseline_ft"],
            "glover_depletion_pct": glover, "glover_inputs": dict(distance_ft=dist, T_ft2d=T, Sy=0.18, t_d=120.0),
            "model_depletion_pct": ref["depletion_pct_at_max"]}


if __name__ == "__main__":
    vars_ = {"reference": {}, "dt_240_steps": dict(nstp=240), "newton": dict(newton=True), "grid_83ft": {}}
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(_one, vars_.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "hand_checks": hand_checks(ref)}
    for n, v in res.items():
        if "error" in v:
            continue
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
