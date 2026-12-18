"""XFW04 reference model: Sunnyside spreading basin (managed aquifer recharge) -- UZF through a two-layer vadose
zone (Newton), riparian groundwater ET on the river terrace.  Metres / days.  Writes answer.json."""
import os, sys, json, csv, argparse, shutil
import numpy as np
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW04"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NR, NC, D = 30, 40, 50.0
VKS, THTR, THTS, EPS = 0.30, 0.06, 0.32, 4.0
EXTDP, EXTWC = 3.0, 0.08
MWB_XY = (875.0, 775.0)
BASIN = (500.0, 700.0, 700.0, 800.0)        # xmin, xmax, ymin, ymax (m): 8 cells of 50 m

CFG = dict(
    uzf_layers="all",        # all: UZF in every layer above the water table, IVERTCON chain | top_only
    newton=True,
    thti_mode="equilibrium",  # equilibrium with the pre-operation infiltration | fixed (trap: 0.10)
    gwet="linear",            # linear (LINEAR_GWET) | none (SIMULATE_ET only)
    ivertcon_base=0,          # flopy index base used for IVERTCON (trap: 1 -> MF6 numbers passed to flopy)
    nstp_per_period=None,     # None -> daily steps
    finf_bg_mm_yr=60.0,
    basin_rate=0.82 * 0.3048, # applied infiltration in the basin while flooded: 0.82 ft/d
    cell_div=1,
    ntrail=15, nwavesets=60,
    half_day=False,
)


def thti_eq(q):
    return THTR + (THTS - THTR) * (q / VKS) ** (1.0 / EPS)


def geometry(f=1):
    nr, nc, d = NR * f, NC * f, D / f
    xc = (np.arange(nc) + 0.5) * d
    top1 = np.where(xc < 1400.0, 150.0, np.where(xc > 1700.0, 120.0, 150.0 - (xc - 1400.0) * 0.1))
    top = np.tile(top1, (nr, 1))
    botm = np.array([top - 20.0, top - 40.0, np.full((nr, nc), 70.0), np.full((nr, nc), 30.0)])
    return nr, nc, d, top, botm


def build(ws, cfg):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    f = cfg["cell_div"]
    nr, nc, d, top, botm = geometry(f)
    # periods: SS, then flooding Jan1-Mar31 (90 d), rest of year 1 (275 d), year 2 (365 d)
    plen = [1.0, 90.0, 275.0, 365.0]
    if cfg["nstp_per_period"] is None:
        nstp = [1] + [int(p) * (2 if cfg.get("half_day") else 1) for p in plen[1:]]
    else:
        nstp = [1] + [cfg["nstp_per_period"]] * 3
    sim = flopy.mf6.MFSimulation(sim_name="xfw04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=4, time_units="days", perioddata=[(p, n, 1.0) for p, n in zip(plen, nstp)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-5, inner_dvclose=1e-7,
                         outer_maximum=500, inner_maximum=300, linear_acceleration="bicgstab",
                         under_relaxation="dbd", backtracking_number=0)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw04", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=4, nrow=nr, ncol=nc, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 1, 1, 0], k=[8.0, 8.0, 15.0, 15.0], k33=[0.8, 0.8, 1.5, 1.5])
    flopy.mf6.ModflowGwfic(gwf, strt=122.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 1, 1, 0], ss=1e-5, sy=THTS - THTR,
                            steady_state={0: True}, transient={1: True})
    # river along the east edge (layer 1 on the terrace) and regional inflow on the west edge
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, i, nc - 1), 117.5, 500.0 / f, 116.5) for i in range(nr)])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((k, i, 0), 124.0, 40.0 / f) for i in range(nr) for k in (2, 3)])
    # ---- UZF
    q_bg = cfg["finf_bg_mm_yr"] / 1000.0 / 365.25
    thti = thti_eq(q_bg) if cfg["thti_mode"] == "equilibrium" else float(cfg["thti_mode"])
    xc = (np.arange(nc) + 0.5) * d
    yc = 1500.0 - (np.arange(nr) + 0.5) * d
    in_basin = lambda i, j: BASIN[0] < xc[j] < BASIN[1] and BASIN[2] < yc[i] < BASIN[3]
    terrace = lambda j: xc[j] > 1700.0
    pk, ids = [], {}
    nuz_lay = 2 if cfg["uzf_layers"] == "all" else 1
    for k in range(nuz_lay):
        for i in range(nr):
            for j in range(nc):
                if k == 1 and terrace(j):
                    continue        # terrace: water table in layer 1, no UZF cell needed below
                ids[(k, i, j)] = len(pk)
                pk.append(None)
    pk = []
    for (k, i, j), n in sorted(ids.items(), key=lambda t: t[1]):
        below = ids.get((k + 1, i, j))
        if cfg["ivertcon_base"] == 0:          # flopy convention: 0-based index, -1 = no underlying UZF cell
            ivc = -1 if below is None else below
        else:                                  # trap: MF6 numbering passed to flopy (0 = none, 1-based ids)
            ivc = 0 if below is None else below + 1
        pk.append((n, (k, i, j), 1 if k == 0 else 0, ivc, 0.5, VKS, THTR, THTS, thti, EPS))
    def pdat(flood):
        out = []
        for (k, i, j), n in ids.items():
            if k != 0:
                continue
            fi = cfg["basin_rate"] if (flood and in_basin(i, j)) else q_bg
            pet = 0.004 if terrace(j) else 0.0
            out.append((n, fi, pet, EXTDP, EXTWC, 0.0, 0.0, 0.0))
        return out
    uzkw = dict(simulate_et=True, unsat_etwc=True)
    if cfg["gwet"] == "linear":
        uzkw["linear_gwet"] = True
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=len(pk), ntrailwaves=cfg["ntrail"], nwavesets=cfg["nwavesets"], packagedata=pk,
                            perioddata={0: pdat(False), 1: pdat(True), 2: pdat(False)},
                            budget_filerecord="xfw04.uzf.cbc", **uzkw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw04.hds", budget_filerecord="xfw04.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    return sim, gwf, dict(ids=ids, in_basin=in_basin, terrace=terrace, nr=nr, nc=nc, d=d, cfg=cfg, botm=botm)


def water_table(h, botm, i, j):
    """head of the uppermost layer whose head is above its bottom (water-table cell)."""
    for k in range(h.shape[0]):
        if h[k, i, j] > botm[k, i, j]:
            return float(h[k, i, j])
    return float("nan")


def extract(ws, sim, gwf, info):
    hds = gwf.output.head()
    times = np.array(hds.get_times())
    botm = info["botm"]
    d = info["d"]
    i, j = int((1500.0 - MWB_XY[1]) // d), int(MWB_XY[0] // d)
    wt = np.array([water_table(hds.get_data(totim=t), botm, i, j) for t in times])
    t_after = times - 1.0
    rise = wt - wt[0]
    hit = np.where(rise >= 0.5)[0]
    arrival = float(np.ceil(t_after[hit[0]] - 1e-9)) if len(hit) else float("nan")
    cbc = gwf.output.budget()
    kk = cbc.get_kstpkper()
    dts = np.diff(np.concatenate([[0.0], times]))
    et2 = 0.0
    for n, k in enumerate(kk):
        if t_after[n] > 365.0 + 1e-9:
            if b"UZF-GWET" not in b"".join(cbc.get_unique_record_names()):
                break                       # no groundwater ET term in the budget (no LINEAR/SQUARE_GWET)
            d_ = cbc.get_data(kstpkper=k, text="UZF-GWET")
            if d_:
                et2 += -float(d_[0]["q"].sum()) * dts[n]
    return {"arrival_day_mwb": arrival, "peak_rise_mwb_m": round(float(rise.max()), 4),
            "peak_day_mwb": float(np.round(t_after[int(np.argmax(rise))])),
            "riparian_gwet_yr2_m3": round(et2, 1)}


def run(ws, cfg=None):
    sim, gwf, info = build(ws, cfg or {})
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-25:]))
    return extract(ws, sim, gwf, info)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = run(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
