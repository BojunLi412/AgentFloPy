"""XFW06 reference model: Granite Wash basin -- calibrate the fault-zone conductivity (HFB) to observed heads on a
Voronoi DISV grid, then predict spring flow and drawdown for a new well field with a grout curtain completed after
year 1.  Feet / days.  Writes answer.json."""
import os, sys, json, csv, argparse, shutil
import numpy as np
import flopy
from shapely.geometry import Point, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW06"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 0.133680556 * 1440.0
CFS = 86400.0
LX, LY = 12000.0, 10000.0
FAULT_W, WALL_K, WALL_W = 20.0, 1.0e-4, 3.0
SPRING_XY = (2500.0, 6000.0)
MW5_XY = (4900.0, 5600.0)              # MW-5, layer 1
SPRING_R, SPRING_LEAK = 450.0, 0.25    # seepage zone radius (ft) and drain leakance (1/d) x cell area
OLD_WELLS = [(8000.0, 7000.0), (8400.0, 5500.0), (8800.0, 4000.0)]
NEW_WELLS = [(7600.0, 2200.0), (8200.0, 1600.0)]

CFG = dict(
    k_fault=None,          # ft/d; None -> calibrate
    hydchr_mode="k_over_w",   # trap: "k_as_hydchr" (fault K entered directly as HYDCHR)
    hfb_relist_fault=True,    # year-2 HFB block re-lists the fault (False: only the new wall -> fault vanishes)
    ss_first=True, strt=1200.0,
    obs_drawdown=False,       # trap: drawdown from MF6 OBS 'drawdown' (STRT - h)
    fix_mw11=True,            # MW-11 measuring-point elevation is in metres
    nstp=24, tsmult=1.15,
    s2_as_ss=False,           # trap: layer-2 storativity 1.5e-3 entered as specific storage
    newton=False,
    obs_cell="contains",      # how an observation point is mapped to a cell
)


def load_grid():
    g = json.load(open(os.path.join(INP, "grid_voronoi.json")))
    verts = {v[0]: (v[1], v[2]) for v in g["vertices"]}
    polys = [Polygon([verts[i] for i in c[4:]]) for c in g["cell2d"]]
    return g, verts, polys


def edges_on_segment(g, verts, p0, p1, tol=1e-2):
    """Cell pairs (icell2d_a, icell2d_b) whose shared edge lies on the segment p0-p1."""
    p0, p1 = np.array(p0), np.array(p1)
    u = (p1 - p0) / np.linalg.norm(p1 - p0)
    L = np.linalg.norm(p1 - p0)
    owner = {}
    for c in g["cell2d"]:
        ids = c[4:]
        for a, b in zip(ids, ids[1:] + ids[:1]):
            owner.setdefault(tuple(sorted((a, b))), []).append(c[0])
    pairs = []
    for (a, b), cs in owner.items():
        if len(cs) != 2:
            continue
        pa, pb = np.array(verts[a]), np.array(verts[b])
        ok = True
        for q in (pa, pb):
            d = q - p0
            t = float(np.dot(d, u))
            if abs(d[0] * u[1] - d[1] * u[0]) > tol or t < -tol or t > L + tol:
                ok = False
        if ok:
            pairs.append(tuple(sorted(cs)))
    return pairs


def boundary_edges(g, verts, x=None):
    """{icell2d: edge length on the vertical boundary x}"""
    out = {}
    for c in g["cell2d"]:
        ids = c[4:]
        for a, b in zip(ids, ids[1:] + ids[:1]):
            (xa, ya), (xb, yb) = verts[a], verts[b]
            if abs(xa - x) < 1e-3 and abs(xb - x) < 1e-3:
                out[c[0]] = out.get(c[0], 0.0) + abs(yb - ya)
    return out


def cell_of(polys, g, x, y, mode="contains"):
    if mode == "contains":
        p = Point(x, y)
        for i, pg in enumerate(polys):
            if pg.covers(p):
                return i
        raise ValueError("point outside grid")
    c = np.array([[r[1], r[2]] for r in g["cell2d"]])
    return int(np.argmin(np.hypot(c[:, 0] - x, c[:, 1] - y)))


def read_obs(fix):
    rows = list(csv.DictReader(open(os.path.join(INP, "observation_wells.csv"))))
    out = []
    for r in rows:
        mp = float(r["mp_elev_ft"])
        if fix and mp < 600.0:          # reported in metres (land surface is ~1,180-1,230 ft)
            mp *= 3.28084
        out.append((r["well_id"], float(r["x_ft"]), float(r["y_ft"]), int(r["layer"]), mp - float(r["dtw_ft"])))
    return out


def build(ws, k_fault, cfg, predict=True):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    g, verts, polys = load_grid()
    ncpl = g["ncpl"]
    xc = np.array([r[1] for r in g["cell2d"]])
    top = 1230.0 - 0.004 * xc
    per = [(1.0, 1, 1.0)] + ([(365.0, cfg["nstp"], cfg["tsmult"])] * 2 if predict else [])
    sim = flopy.mf6.MFSimulation(sim_name="xfw06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(per), perioddata=per, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw06", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    flopy.mf6.ModflowGwfdisv(gwf, length_units="feet", nlay=2, ncpl=ncpl, nvert=g["nvert"], top=top,
                             botm=[np.full(ncpl, 1100.0), np.full(ncpl, 800.0)],
                             vertices=g["vertices"], cell2d=g["cell2d"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[35.0, 15.0], k33=[3.5, 1.5])
    flopy.mf6.ModflowGwfic(gwf, strt=cfg["strt"])
    if predict:
        stokw = dict(steady_state={0: True}, transient={1: True}) if cfg["ss_first"] else dict(transient={1: True})
        ss2 = 1.5e-3 if cfg["s2_as_ss"] else 1.5e-3 / 300.0
        flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=[1e-5, ss2], sy=[0.15, 0.0], **stokw)
    west = boundary_edges(g, verts, x=0.0)
    east = boundary_edges(g, verts, x=LX)
    ghb = [((0, c), 1218.0, 5.0 * L) for c, L in west.items()] + [((1, c), 1218.0, 6.0 * L) for c, L in west.items()]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, c), 1172.0, 8.0 * L, 1168.0) for c, L in east.items()])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=1.5 / 12.0 / 365.25)
    sp = cell_of(polys, g, *SPRING_XY)
    yc = np.array([r[2] for r in g["cell2d"]])
    zone = [i for i in range(ncpl) if np.hypot(xc[i] - SPRING_XY[0], yc[i] - SPRING_XY[1]) <= SPRING_R]
    flopy.mf6.ModflowGwfdrn(gwf, boundnames=True,
                            stress_period_data=[((0, i), 1200.0, SPRING_LEAK * polys[i].area, "spring") for i in zone],
                            observations={"xfw06.drn.csv": [("spring", "drn", "spring")]})
    old = [((1, cell_of(polys, g, *xy)), -600.0 * GPM) for xy in OLD_WELLS]
    new = [((1, cell_of(polys, g, *xy)), -900.0 * GPM) for xy in NEW_WELLS]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: old, 1: old + new} if predict else {0: old})
    A, B = (3600.0, 10000.0), (6600.0, 3000.0)
    C = (A[0] + (B[0] - A[0]) * 9000.0 / 7000.0, 1000.0)
    fpairs = edges_on_segment(g, verts, A, B)
    wpairs = edges_on_segment(g, verts, B, C)
    hyd_f = k_fault / FAULT_W if cfg["hydchr_mode"] == "k_over_w" else k_fault
    hyd_w = WALL_K / WALL_W
    fault = [((k, a), (k, b), hyd_f) for k in (0, 1) for a, b in fpairs]
    wall = [((k, a), (k, b), hyd_w) for k in (0, 1) for a, b in wpairs]
    hspd = {0: fault}
    if predict:
        hspd[2] = (fault + wall) if cfg["hfb_relist_fault"] else wall
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=len(fault) + len(wall), stress_period_data=hspd)
    mw5 = cell_of(polys, g, *MW5_XY)
    flopy.mf6.ModflowUtlobs(gwf, continuous={"xfw06.obs.csv": [("mw5_dd", "drawdown", (0, mw5))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw06.hds", budget_filerecord="xfw06.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf, dict(sp=sp, mw5=mw5, zone=zone, polys=polys, g=g, nf=len(fpairs), nw=len(wpairs), cfg=cfg)


def run_ss_heads(ws, k_fault, cfg):
    sim, gwf, info = build(ws, k_fault, cfg, predict=False)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    return gwf.output.head().get_data(), info


def rmse(ws, k_fault, cfg):
    cfg = dict(CFG, **cfg)
    h, info = run_ss_heads(ws, k_fault, cfg)
    obs = read_obs(cfg["fix_mw11"])
    res = [h[lay - 1, 0, cell_of(info["polys"], info["g"], x, y, cfg["obs_cell"])] - hobs
           for _, x, y, lay, hobs in obs]
    return float(np.sqrt(np.mean(np.square(res))))


def calibrate(ws, cfg, lo=-4.0, hi=1.0, tol=1e-4):
    """Golden-section search on log10(K_fault) minimising the head RMSE."""
    gr = (np.sqrt(5) - 1) / 2
    f = lambda lk: rmse(os.path.join(ws, "cal"), 10 ** lk, cfg)
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    lk = 0.5 * (a + b)
    return 10 ** lk, f(lk)


def solve(ws, cfg=None):
    cfg = dict(CFG, **(cfg or {}))
    if cfg["k_fault"] is None:
        kf, rm = calibrate(ws, cfg)
    else:
        kf, rm = cfg["k_fault"], rmse(os.path.join(ws, "cal"), cfg["k_fault"], cfg)
    pws = os.path.join(ws, "predict")
    sim, gwf, info = build(pws, kf, cfg, predict=True)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    hds = gwf.output.head()
    kk = hds.get_kstpkper()
    c5 = info["mw5"]
    h_ss, h_end = hds.get_data(kstpkper=kk[0])[0, 0, c5], hds.get_data(kstpkper=kk[-1])[0, 0, c5]
    q = np.atleast_1d(np.genfromtxt(os.path.join(pws, "xfw06.drn.csv"), delimiter=",", names=True))
    if cfg["obs_drawdown"]:
        o = np.atleast_1d(np.genfromtxt(os.path.join(pws, "xfw06.obs.csv"), delimiter=",", names=True))
        dd = float(o["MW5_DD"][-1])
    else:
        dd = float(h_ss - h_end)
    return {"k_fault_ft_per_d": round(float(kf), 6), "calibration_rmse_ft": round(rm, 4),
            "spring_flow_ss_cfs": round(abs(float(q["SPRING"][0])) / CFS, 4),
            "spring_flow_2yr_cfs": round(abs(float(q["SPRING"][-1])) / CFS, 4),
            "mw5_drawdown_2yr_ft": round(dd, 4)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = solve(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
