"""XFW01 reference model: Cedar Flats wellfield, multi-aquifer production well PW-3 (MAW), 2024 season.

Writes answer.json (next to this script, or in --out).  Reads inputs from tasks/heldout_expert_24/inputs/XFW01/.
All trap variants are switches in CFG (see traps/run_traps.py).
"""
import os, sys, json, csv, argparse, shutil, datetime as dt
import numpy as np
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW01"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 0.133680556 * 1440.0          # 1 US gpm = 192.5 ft3/d

CFG = dict(
    cell=100.0,              # cell size (ft); grid 8100 ft x 8100 ft
    nstp_day=1,              # time steps per daily stress period
    pw3_eqn="SPECIFIED",     # SPECIFIED (cumulative Thiem + skin on the screened length, correct) |
                             # CUMULATIVE (MF6 resets the screen to the full cell -> skin over full thickness)
    flow_correction=True,    # MAW FLOW_CORRECTION (cascading above the well level)
    pw1_list_zero=True,      # list PW-1 with rate 0 after shutdown (False: omit it -> MAW keeps old rate)
    ss_first=True,           # stress period 1 STEADY-STATE (False: STO default -> transient)
    strt=120.0,              # starting heads (irrelevant when period 1 is steady state)
    fix_mw2=True,            # MW-2 screen listed as depths below land surface -> convert to elevations
    rch_inyr=6.0,            # recharge, in/yr
    rch_div=12.0 * 365.25,   # in/yr -> ft/d divisor
    report_cell_head=False,  # report the PW-3 cell head instead of the MAW (wellbore) head
    obs_drawdown=False,      # drawdown from the MF6 OBS 'drawdown' type (STRT - h) instead of h_ss - h
    newton=False,
    well_storage=True,       # MAW wellbore storage (MF6 default)
    clay_kv_factor=0.0328084 * 86400.0,   # cm/s -> ft/d
    lower_s_as_ss=False,     # enter the Lower Sand storage COEFFICIENT (3e-4) directly as SS
)

# ---------------------------------------------------------------- site data (also stated in the task text)
TOP = 120.0
BOTM = [85.0, 60.0, 40.0, -60.0]
KH = [10.0, 50.0, 0.01, 40.0]
KV = [1.0, 5.0, None, 4.0]          # Blue Clay Kv given as 7.0e-7 cm/s in the task text
CLAY_KV_CMS = 7.0e-7
SS = [1e-5, 5e-6, 5e-5, None]       # Lower Sand given as storage coefficient S = 3.0e-4 (100 ft thick)
S_LOWER = 3.0e-4
SY = [0.15, 0.20, 0.05, 0.20]
ICELL = [1, 0, 0, 0]
GHB_W, GHB_E = 112.0, 108.0
GHB_C = {0: 100.0, 1: 125.0, 3: 400.0}   # ft2/d per edge cell (layers 1, 2, 4)
RW = 0.5
RS, KS = 1.0, 12.0     # PW-3 skin (damaged zone) radius (ft) and hydraulic conductivity (ft/d)


def read_meter():
    rows = list(csv.DictReader(open(os.path.join(INP, "pw3_meter_2024.csv"))))
    dates = [dt.date.fromisoformat(r["date"]) for r in rows]
    q = np.array([float(r["pumping_gpm"]) for r in rows])
    return dates, q


def monitoring_wells(fix):
    """Return {well_id: (x, y, layer index)} for MW-1/MW-2 from wells.csv (layer from the screen midpoint)."""
    out = {}
    for r in csv.DictReader(open(os.path.join(INP, "wells.csv"))):
        if r["type"] != "monitoring":
            continue
        top, bot = float(r["screen_top_elev_ft"]), float(r["screen_bottom_elev_ft"])
        if fix and top < bot:                     # listed as depths below land surface (120 ft)
            top, bot = TOP - top, TOP - bot
        zmid = 0.5 * (top + bot)
        elev = [TOP] + BOTM
        lay = next(k for k in range(4) if elev[k + 1] <= zmid <= elev[k])
        out[r["well_id"]] = (float(r["x_ft"]), float(r["y_ft"]), lay)
    return out


def build(ws, cfg):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    dates, q3 = read_meter()
    mws = monitoring_wells(cfg["fix_mw2"])
    nd = len(dates)
    off_pw1 = dt.date(2024, 8, 16)
    nper = 1 + nd
    pd = [(1.0, 1, 1.0)] + [(1.0, cfg["nstp_day"], 1.0)] * nd
    sim = flopy.mf6.MFSimulation(sim_name="xfw01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=pd, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw01", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    d = cfg["cell"]
    n = int(round(8100.0 / d))
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=4, nrow=n, ncol=n, delr=d, delc=d, top=TOP, botm=BOTM)
    kv = list(KV)
    kv[2] = CLAY_KV_CMS * cfg["clay_kv_factor"]
    ss = list(SS)
    ss[3] = S_LOWER if cfg["lower_s_as_ss"] else S_LOWER / (BOTM[2] - BOTM[3])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=ICELL, k=KH, k33=kv)
    flopy.mf6.ModflowGwfic(gwf, strt=cfg["strt"])
    stokw = dict(steady_state={0: True}, transient={1: True}) if cfg["ss_first"] else dict(transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=ICELL, ss=ss, sy=SY, **stokw)
    ghb = []
    for k, c in GHB_C.items():
        c_cell = c * d / 100.0   # conductance per 100 ft of boundary length
        for i in range(n):
            ghb.append(((k, i, 0), GHB_W, c_cell))
            ghb.append(((k, i, n - 1), GHB_E, c_cell))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=cfg["rch_inyr"] / cfg["rch_div"])

    def cell_of(x, y):
        return int((8100.0 - y) // d), int(x // d)

    r3, c3 = cell_of(4050.0, 4050.0)
    r1, c1 = cell_of(2550.0, 4850.0)
    area = d * d
    r0 = np.sqrt(area / (8.0 * np.pi))
    lnr = np.log(r0 / RW)
    def c_cum(kh, b, ls):
        """MNW2-type cumulative Thiem + skin conductance, skin acting over the screened length ls."""
        return 1.0 / (np.log(r0 / RS) / (2 * np.pi * kh * b) + np.log(RS / RW) / (2 * np.pi * KS * ls))

    if cfg["pw3_eqn"] == "SPECIFIED":
        cu = c_cum(KH[1], 25.0, 72.0 - 60.0)
        cl = c_cum(KH[3], 100.0, 40.0 - 10.0)
        pk3 = (0, RW, -60.0, 110.0, "SPECIFIED", 2, "PW-3")
        cd3 = [(0, 0, (1, r3, c3), 72.0, 60.0, cu, 0.0), (0, 1, (3, r3, c3), 40.0, 10.0, cl, 0.0)]
    else:   # MF6 CUMULATIVE with the screen elevations (silently reset to the cell top/bottom)
        pk3 = (0, RW, 10.0, 110.0, "CUMULATIVE", 2, "PW-3")
        cd3 = [(0, 0, (1, r3, c3), 72.0, 60.0, KS, RS), (0, 1, (3, r3, c3), 40.0, 10.0, KS, RS)]
    pk1 = (1, RW, -60.0, 110.0, "THIEM", 1, "PW-1")
    cd1 = [(1, 0, (3, r1, c1), 40.0, -60.0, 0.0, 0.0)]
    spd = {0: [(0, "rate", 0.0), (1, "rate", 0.0)]}
    for i, day in enumerate(dates):
        rec = [(0, "rate", -q3[i] * GPM)]
        if day < off_pw1:
            rec.append((1, "rate", -500.0 * GPM))
        elif cfg["pw1_list_zero"]:
            rec.append((1, "rate", 0.0))
        spd[i + 1] = rec
    flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, print_input=True, flow_correction=cfg["flow_correction"],
                            no_well_storage=not cfg["well_storage"],
                            head_filerecord="xfw01.maw.hds", budget_filerecord="xfw01.maw.cbc",
                            packagedata=[pk3, pk1], connectiondata=cd3 + cd1, perioddata=spd)
    mw1 = (mws["MW-1"][2],) + cell_of(*mws["MW-1"][:2])
    mw2 = (mws["MW-2"][2],) + cell_of(*mws["MW-2"][:2])
    flopy.mf6.ModflowUtlobs(gwf, continuous={"xfw01.obs.csv": [("mw1_dd", "drawdown", mw1),
                                                                  ("mw2_dd", "drawdown", mw2)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw01.hds", budget_filerecord="xfw01.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf, dict(r3=r3, c3=c3, mw1=mw1, mw2=mw2, nd=nd, cfg=cfg)


def extract(sim, gwf, info):
    ws = sim.simulation_data.mfpath.get_sim_path()
    cfg = info["cfg"]
    hds = gwf.output.head()
    kk = hds.get_kstpkper()
    h_ss = hds.get_data(kstpkper=kk[0])
    h_end = hds.get_data(kstpkper=kk[-1])
    mh = flopy.utils.HeadFile(os.path.join(ws, "xfw01.maw.hds"), text="HEAD")
    hw = mh.get_data(kstpkper=mh.get_kstpkper()[-1]).ravel()
    mcb = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw01.maw.cbc"))
    g = mcb.get_data(text="GWF", kstpkper=mcb.get_kstpkper()[-1])[0]
    # rows of the MAW budget: id1 = well number, q > 0 into the well
    q = g["q"]
    w = g["node"]   # well number (1-based) for MAW budget entries
    q3 = q[w == 1]
    pct_upper = 100.0 * q3[0] / q3.sum() if q3.sum() != 0 else float("nan")
    r3, c3 = info["r3"], info["c3"]
    pw3 = float(h_end[1, r3, c3]) if cfg["report_cell_head"] else float(hw[0])
    if cfg["obs_drawdown"]:
        obs = np.genfromtxt(os.path.join(ws, "xfw01.obs.csv"), delimiter=",", names=True)
        dd1, dd2 = float(obs["MW1_DD"][-1]), float(obs["MW2_DD"][-1])
    else:
        dd1 = float(h_ss[info["mw1"]] - h_end[info["mw1"]])
        dd2 = float(h_ss[info["mw2"]] - h_end[info["mw2"]])
    return {"pw3_level_ft": round(pw3, 3), "pw3_upper_sand_pct": round(float(pct_upper), 3),
            "mw1_drawdown_ft": round(dd1, 4), "mw2_drawdown_ft": round(dd2, 4)}


def run(ws, cfg=None, quiet=True):
    sim, gwf, info = build(ws, cfg or {})
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=quiet, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    return extract(sim, gwf, info)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = run(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
