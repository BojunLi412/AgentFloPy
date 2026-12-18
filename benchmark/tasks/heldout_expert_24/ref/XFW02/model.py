"""XFW02 reference model: Willow Creek valley -- maximum permittable irrigation pumping under a
minimum-streamflow rule (SFR with surveyed cross-section, feet/days).  Writes answer.json."""
import os, sys, json, csv, argparse, shutil
import numpy as np
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW02"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 0.133680556 * 1440.0     # ft3/d per gpm
CFS = 86400.0                  # ft3/d per cfs
NR, NC, D = 40, 60, 250.0
QMIN_CFS = 13.9                # minimum flow at the gauge (rule)
GAUGE = 80                     # reach number of the gauge (1-based)
TRIB = 46                      # tributary enters reach 46
WELL_XY = (6625.0, 6125.0)

CFG = dict(
    length_conversion=3.28081, time_conversion=86400.0,   # SFR Manning conversion to ft and days
    xs_mode="fraction",          # fraction: station / RWID (correct) | absolute: station in ft entered as XFRACTION
    ss_first=True,               # period 1 steady state (False -> STO default transient from STRT)
    strt="top",                  # starting heads (irrelevant if ss_first)
    nstp=120, tsmult=1.0,        # time steps of the 120-day season
    inflow_cfs=12.0, trib_cfs=2.0, cfs=CFS,
    rch_inyr=4.0,
    gauge_obs="downstream-flow",
    newton=False,
    cell_div=1,                  # grid refinement factor (verification)
    sbk_m_per_d=0.60, m_to_ft=3.28084,   # streambed K given in m/d
    index_base=1,                # reach table row/col are 1-based (0 -> trap: used as 0-based)
    hi=1500.0,                   # upper bracket of the rate search (gpm)
    well_row_from_south=False,   # trap: row index counted from the south edge
)


def read_inputs():
    top = np.loadtxt(os.path.join(INP, "land_surface_ft.txt"))
    reaches = [dict(r) for r in csv.DictReader(open(os.path.join(INP, "willow_creek_reaches.csv")))]
    xs = [tuple(map(float, (r["station_ft"], r["elevation_above_thalweg_ft"])))
          for r in csv.DictReader(open(os.path.join(INP, "channel_cross_section.csv")))]
    return top, reaches, xs


def build(ws, q_gpm, cfg):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    top, reaches, xs = read_inputs()
    f = cfg["cell_div"]
    nr, nc, d = NR * f, NC * f, D / f
    top = np.kron(top, np.ones((f, f)))
    xcen = (np.arange(nc) + 0.5) * d
    bot1 = np.tile(258.0 - 0.0025 * xcen, (nr, 1))
    bot2 = bot1 - 80.0
    sim = flopy.mf6.MFSimulation(sim_name="xfw02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days",
                          perioddata=[(1.0, 1, 1.0), (120.0, cfg["nstp"], cfg["tsmult"])])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw02", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=2, nrow=nr, ncol=nc, delr=d, delc=d,
                            top=top, botm=[bot1, bot2])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[120.0, 2.0], k33=[12.0, 0.2])
    strt = np.array([top, top]) if cfg["strt"] == "top" else cfg["strt"]
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    stokw = dict(steady_state={0: True}, transient={1: True}) if cfg["ss_first"] else dict(transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=[1e-5, 2e-6], sy=[0.18, 0.02], **stokw)
    ghb = []
    for i in range(nr):
        c1, c2 = 4000.0 * d / 250.0, 80.0 * d / 250.0     # stated per 250 ft of boundary length
        ghb += [((0, i, 0), 316.5, c1), ((1, i, 0), 316.5, c2),
                ((0, i, nc - 1), 281.0, c1), ((1, i, nc - 1), 281.0, c2)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=cfg["rch_inyr"] / 12.0 / 365.25)
    # --- SFR
    rwid = max(p[0] for p in xs)
    nrch = len(reaches)
    pk, cn = [], []
    for i, r in enumerate(reaches):
        row, col = int(r["row"]) - cfg["index_base"], int(r["col"]) - cfg["index_base"]
        if f > 1:   # refined grid: reach stays in the sub-cell at the centre of the old cell (verification only)
            row, col = row * f + f // 2, col * f + f // 2
        ncon = (1 if i == 0 or i == nrch - 1 else 2)
        pk.append((i, (0, row, col), float(r["length_ft"]), rwid, float(r["slope"]), float(r["streambed_top_ft"]),
                   1.5, cfg["sbk_m_per_d"] * cfg["m_to_ft"], 0.045, ncon, 1.0, 0))
        c = [i]
        if i > 0:
            c.append(i - 1)
        if i < nrch - 1:
            c.append(-(i + 1))
        cn.append(c)
    if cfg["xs_mode"] == "fraction":
        tab = [(s / rwid, z) for s, z in xs]
    else:
        tab = [(s, z) for s, z in xs]
    xsf = "channel.xs.tab"
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf, nreaches=nrch, packagedata=pk, connectiondata=cn,
        length_conversion=cfg["length_conversion"], time_conversion=cfg["time_conversion"],
        crosssections=[(i, xsf) for i in range(nrch)],
        perioddata=[(0, "inflow", cfg["inflow_cfs"] * cfg["cfs"]), (TRIB - 1, "inflow", cfg["trib_cfs"] * cfg["cfs"])],
        observations={"xfw02.sfr.csv": [("gauge_q", cfg["gauge_obs"], GAUGE), ("gauge_stage", "stage", GAUGE),
                                         ("gauge_depth", "depth", GAUGE)]},
        budget_filerecord="xfw02.sfr.cbc", maximum_depth_change=1e-5)
    flopy.mf6.ModflowUtlsfrtab(sfr, filename=xsf, nrow=len(tab), ncol=2, table=tab)
    # --- irrigation well
    wr, wc = int((10000.0 - WELL_XY[1]) // d), int(WELL_XY[0] // d)
    if cfg["well_row_from_south"]:
        wr = int(WELL_XY[1] // d)
    if q_gpm > 0:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [((0, wr, wc), -q_gpm * GPM)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw02.hds", budget_filerecord="xfw02.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf


def run_q(ws, q_gpm, cfg=None):
    sim, gwf = build(ws, q_gpm, cfg or {})
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    o = np.genfromtxt(os.path.join(ws, "xfw02.sfr.csv"), delimiter=",", names=True)
    o = np.atleast_1d(o)
    return {"q_end_cfs": abs(float(o["GAUGE_Q"][-1])) / CFS, "stage_end_ft": float(o["GAUGE_STAGE"][-1]),
            "depth_end_ft": float(o["GAUGE_DEPTH"][-1]),
            "q_ss_cfs": abs(float(o["GAUGE_Q"][0])) / CFS, "stage_ss_ft": float(o["GAUGE_STAGE"][0])}


def solve(ws_root, cfg=None, lo=0.0, hi=None, tol_gpm=1.0, check_bracket=True):
    """Bisection for the largest constant rate with gauge flow at the end of the season >= QMIN_CFS."""
    cfg = cfg or {}
    hi = hi if hi is not None else dict(CFG, **cfg)["hi"]
    base = run_q(os.path.join(ws_root, "q0"), 0.0, cfg)
    f = lambda q: run_q(os.path.join(ws_root, "qtry"), q, cfg)["q_end_cfs"] - QMIN_CFS
    if check_bracket and f(hi) > 0:
        raise RuntimeError("upper bracket still satisfies the rule")
    if base["q_end_cfs"] < QMIN_CFS:
        qmax = 0.0
    else:
        while hi - lo > tol_gpm:
            mid = 0.5 * (lo + hi)
            if f(mid) >= 0:
                lo = mid
            else:
                hi = mid
        qmax = 0.5 * (lo + hi)
    at = run_q(os.path.join(ws_root, "qmax"), qmax, cfg) if qmax > 0 else base
    dep = (base["q_end_cfs"] - at["q_end_cfs"]) * CFS / (qmax * GPM) * 100.0 if qmax > 0 else float("nan")
    return {"gauge_baseline_cfs": round(base["q_end_cfs"], 4), "gauge_depth_baseline_ft": round(base["depth_end_ft"], 4),
            "max_rate_gpm": round(qmax, 1), "depletion_pct_at_max": round(dep, 3)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = solve(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
