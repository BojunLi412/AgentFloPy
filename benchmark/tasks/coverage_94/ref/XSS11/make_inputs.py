"""XSS11 - generator of the delivered model (tasks/coverage_94/inputs/XSS11/model/) and of the 2027 operation schedule.

Larkspur Regulating Reservoir (fictional): an off-stream storage reservoir behind a ring embankment, excavated into a
surface silt that lies on sand and gravelly sand.  The delivered MODFLOW 6 model simulates the 2026 season
(1 March - 31 October, 245 days) with the measured operation.  Units: feet, days.

    python make_inputs.py            -> writes tasks/coverage_94/inputs/XSS11/model/*  and  operation_schedule_2027.csv
    build(ws, shift=1)               -> the same site on a grid refined once more (used by verify.py only)

Nothing in this file is seen by a solver except the files it writes.
"""
from __future__ import annotations
import sys, shutil
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.gridgen import Gridgen

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, GRIDGEN, MF6, scratch, run_mf6  # noqa: E402

TID = "XSS11"
NAME = "lark"
ACFT = 43560.0                       # ft3 per acre-ft
# ---------------------------------------------------------------- geometry (ft, local site coordinates)
LX, LY, D0 = 6400.0, 5200.0, 200.0   # model domain and base cell size
FLOOR = (2400.0, 3800.0, 2000.0, 3000.0)          # reservoir floor (inner toe of the embankment): x0, x1, y0, y1
TOE = (2250.0, 3950.0, 1850.0, 3150.0)            # outer toe of the embankment
L1BOX = (1800.0, 4400.0, 1400.0, 3600.0)          # refinement level 1 (100 ft)
RING_OUT = (2100.0, 4100.0, 1700.0, 3300.0)       # refinement level 2 (50 ft): ring between RING_OUT and RING_IN
RING_IN = (2600.0, 3600.0, 2200.0, 2800.0)
GROUND = 5214.0
SILT_BASE = 5202.0                   # base of the surface silt outside the reservoir
BOT2, BOT3 = 5170.0, 5120.0
FLOOR_THK = 2.0                      # silt left below the excavated floor = layer 1 below the reservoir
BENCH_N, BENCH_MID, BENCH_DEEP = 5206.0, 5204.0, 5202.0
LINER = (2400.0, 3500.0, 2500.0, 3000.0)          # area to be lined in 2027 (not used by the delivered model)
WEIR_CREST, WEIR_WIDTH = 5230.0, 12.0
DRAIN_C_PER_FT = 20.0                # toe (relief) drain conductance per foot of drain, ft2/d per ft
CHD_W, CHD_E = 5208.0, 5203.5
PZ = (2925.0, 3075.0)                # piezometer PZ-N2 on the north embankment crest, screened in the sand (layer 2)
# ---------------------------------------------------------------- time (days from 1 March, 00:00)
MONTH_DAYS = [31, 30, 31, 30, 31, 31, 30, 31]     # March ... October
T_MONTH = np.concatenate([[0.0], np.cumsum(MONTH_DAYS)])   # 0, 31, 61, 92, 122, 153, 184, 214, 245
RECH_IN_PER_YR = [2.0, 4.0, 8.0, 12.0, 14.0, 12.0, 7.0, 3.0, 2.0]   # irrigated land, at the month starts (linear between)
RAIN = [0.004, 0.005, 0.006, 0.004, 0.003, 0.003, 0.004, 0.004]     # ft/d on the reservoir, monthly (stepwise)
EVAP = [0.008, 0.012, 0.017, 0.022, 0.024, 0.021, 0.015, 0.009]
# 2026 operation of the delivered model (acre-ft/d per month) and its starting stage
DIV_2026 = [9.0, 8.0, 6.0, 4.0, 9.0, 7.0, 3.0, 2.0]
REL_2026 = [0.0, 3.0, 5.0, 6.0, 4.0, 6.0, 5.0, 2.0]
STAGE0_2026 = 5205.0
# 2027 schedule handed to the solver: (from date, days from 1 March, diversion acre-ft/d, release acre-ft/d)
SCHEDULE_2027 = [
    ("2027-03-01", 0, 14.0, 0.0),
    ("2027-04-01", 31, 11.0, 5.0),
    ("2027-05-16", 76, 0.0, 22.0),
    ("2027-06-10", 101, 0.0, 0.0),
    ("2027-07-01", 122, 25.0, 4.0),
    ("2027-08-11", 163, 20.0, 12.0),
    ("2027-08-21", 173, 4.0, 12.0),
    ("2027-10-01", 214, 0.0, 6.0),
]
# delivered solver settings (adequate for the district's screening runs, too loose for the study)
IMS_DELIVERED = dict(outer_dvclose=0.2, outer_maximum=50, inner_maximum=30, inner_dvclose=0.1, rcloserecord=[10000.0, "strict"],
                     linear_acceleration="BICGSTAB", under_relaxation="SIMPLE", under_relaxation_gamma=0.7,
                     relaxation_factor=0.97)


def inrect(x, y, r, eps=1e-6):
    return (x > r[0] + eps) & (x < r[1] - eps) & (y > r[2] + eps) & (y < r[3] - eps)


def make_grid(ws: Path, shift: int = 0):
    """Quadtree grid with gridgen: base 200 ft, 100 ft in L1BOX, 50 ft in the ring around the embankment and its toe drain.
    shift = 1 refines every level once more (verification only). Returns the DISV and GNC properties."""
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    d0 = D0 / 2 ** shift
    ncol, nrow = int(round(LX / d0)), int(round(LY / d0))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws))
    gwf = flopy.mf6.ModflowGwf(sim, modelname="base")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d0, delc=d0, top=GROUND, botm=[SILT_BASE, BOT2, BOT3])
    g = Gridgen(gwf.modelgrid, model_ws=str(ws), exe_name=str(GRIDGEN))

    def rect(x0, x1, y0, y1, e=1.0):          # shrunk by 1 ft so that cells only touching the edge are not refined
        return [[[(x0 + e, y0 + e), (x1 - e, y0 + e), (x1 - e, y1 - e), (x0 + e, y1 - e), (x0 + e, y0 + e)]]]

    g.add_refinement_features(rect(*L1BOX), "polygon", 1, [0, 1, 2])
    xo0, xo1, yo0, yo1 = RING_OUT
    xi0, xi1, yi0, yi1 = RING_IN
    for r in [(xo0, xo1, yi1, yo1), (xo0, xo1, yo0, yi0), (xo0, xi0, yi0, yi1), (xi1, xo1, yi0, yi1)]:
        g.add_refinement_features(rect(*r), "polygon", 2, [0, 1, 2])
    g.build(verbose=False)
    gp = g.get_gridprops_disv()
    gnc = g.get_gridprops_gnc6(dis_type="disv")
    return gp, gnc


def site_arrays(gp):
    """Everything that is defined by geometry, per cell2d (so that it is the same site on any grid)."""
    verts = np.array([(v[1], v[2]) for v in gp["vertices"]])
    c2 = gp["cell2d"]
    ncpl = len(c2)
    xc = np.array([c[1] for c in c2]); yc = np.array([c[2] for c in c2])
    dx = np.empty(ncpl); dy = np.empty(ncpl)
    for i, c in enumerate(c2):
        iv = [j for j in c[4:4 + c[3]] if j is not None]
        vx, vy = verts[iv, 0], verts[iv, 1]
        dx[i], dy[i] = vx.max() - vx.min(), vy.max() - vy.min()
    area = dx * dy
    s = dict(ncpl=ncpl, xc=xc, yc=yc, dx=dx, dy=dy, area=area)
    floor = inrect(xc, yc, FLOOR)
    emb = inrect(xc, yc, TOE) & ~floor
    s["floor"], s["emb"] = floor, emb
    bench = np.full(ncpl, np.nan)
    bench[floor] = BENCH_MID
    bench[floor & (yc > 2500.0)] = BENCH_N
    bench[floor & (xc > 3100.0) & (yc < 2300.0)] = BENCH_DEEP
    s["bench"] = bench
    top = np.where(floor, bench, GROUND)
    bot1 = np.where(floor, bench - FLOOR_THK, SILT_BASE)
    s["top"], s["botm"] = top, np.array([bot1, np.full(ncpl, BOT2), np.full(ncpl, BOT3)])
    # Hydraulic conductivity. Zones follow the 100-ft lattice and the smooth trends the 200-ft lattice, so that the
    # K field is the same object on the delivered grid and on the refined grid of verify.py.
    xz, yz = np.floor(xc / 100.0) * 100.0 + 50.0, np.floor(yc / 100.0) * 100.0 + 50.0
    xt, yt = np.floor(xc / 200.0) * 200.0 + 100.0, np.floor(yc / 200.0) * 200.0 + 100.0
    # old channel (sandy fill) crossing the north bench from the north-west: distance to a line segment
    ax, ay, bx, by = 2100.0, 3350.0, 3100.0, 2676.0
    t = np.clip(((xz - ax) * (bx - ax) + (yz - ay) * (by - ay)) / ((bx - ax) ** 2 + (by - ay) ** 2), 0, 1)
    dist = np.hypot(xz - (ax + t * (bx - ax)), yz - (ay + t * (by - ay)))
    chan = dist < 130.0
    s["chan"] = chan
    # sandy silt in the north-west (an ellipse), clayey silt elsewhere, the channel fill inside the sandy zone
    sandy = ((xz - 2650.0) / 800.0) ** 2 + ((yz - 3050.0) / 480.0) ** 2 < 1.0
    s["sandy"] = sandy
    f1 = np.sin(xt / 900.0) * np.cos(yt / 700.0)
    f2 = np.sin(xt / 1300.0 + 1.0) * np.sin(yt / 1100.0 + 0.5)
    f3 = np.cos(xt / 1700.0) * np.sin(yt / 1500.0 + 2.0)
    k1 = 0.04 * np.exp(0.4 * f1); k1[sandy] = 0.4; k1[chan] = 6.0
    # every floor cell of the sandy zone and of the channel lies inside the area that is lined in 2027
    assert not np.any(floor & (sandy | chan) & ~inrect(xc, yc, LINER))
    k2 = 25.0 * np.exp(0.3 * f2); k2[chan] *= 1.5
    k3 = 90.0 * np.exp(0.25 * f3)
    s["k"] = np.array([k1, k2, k3])
    s["k33ratio"] = np.array([np.full(ncpl, 0.1), np.full(ncpl, 0.1), np.full(ncpl, 0.2)])
    # toe (relief) drain: the ring of cells just outside the outer toe, north, east and south sides
    w = dx.min()                                                     # finest cell size
    x0, x1, y0, y1 = TOE
    fine = np.isclose(dx, w)
    north = fine & (yc > y1) & (yc < y1 + w) & (xc > x0 - w) & (xc < x1 + w)
    south = fine & (yc < y0) & (yc > y0 - w) & (xc > x0 - w) & (xc < x1 + w)
    east = fine & (xc > x1) & (xc < x1 + w) & (yc > y0) & (yc < y1)
    s["drn_n"], s["drn_e"], s["drn_s"] = north, east, south
    elev = np.full(ncpl, np.nan)
    elev[north] = 5208.0 - 1.0 * (xc[north] - (x0 - w)) / (x1 + w - (x0 - w))       # falls to the north-east corner
    elev[east] = 5207.0 - 0.5 * (y1 - yc[east]) / (y1 - y0)                        # falls to the pump station (south-east)
    elev[south] = 5208.0 - 1.0 * (xc[south] - (x0 - w)) / (x1 + w - (x0 - w))
    s["drn_elev"] = elev
    # recharge factor: irrigated land 1, road corridor and pasture 0.25, embankment and reservoir 0
    rf = np.ones(ncpl)
    rf[(xc > 5000.0) & (xc < 5200.0)] = 0.25
    rf[(xc < 1800.0) & (yc < 1400.0)] = 0.25
    rf[inrect(xc, yc, (TOE[0] - 50.0, TOE[1] + 50.0, TOE[2] - 50.0, TOE[3] + 50.0))] = 0.0
    s["rfac"] = rf
    s["chd_w"] = np.isclose(xc, xc.min())
    s["chd_e"] = np.isclose(xc, xc.max())
    return s


def lake_volume(s, stage):
    """Volume of the reservoir as MF6 LAK computes it from the vertical connections (ft3)."""
    f = s["floor"]
    return float(np.sum(s["area"][f] * np.clip(stage - s["bench"][f], 0.0, None)))


def stage_from_volume(s, vol):
    f = s["floor"]
    lev = np.unique(s["bench"][f])
    v_at = [lake_volume(s, z) for z in lev]
    for z, v, znext in zip(lev[::-1], v_at[::-1], list(lev[::-1][1:]) + [None]):
        if vol >= v:
            a = float(np.sum(s["area"][f & (s["bench"] <= z)]))
            return float(z + (vol - v) / a)
    raise ValueError


def build(ws, gp, gnc, lake_constant_stage=None, steady=False, strt=None, ims=None, write=True):
    """The delivered model (2026 operation). steady=True with lake_constant_stage gives the spin-up used for the
    starting heads."""
    s = site_arrays(gp)
    ncpl, nlay = s["ncpl"], 3
    sim = flopy.mf6.MFSimulation(sim_name=NAME, sim_ws=str(ws), exe_name=str(MF6))
    if steady:
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    else:
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", start_date_time="2026-03-01", nper=8,
                              perioddata=[(float(d), int(d), 1.0) for d in MONTH_DAYS])
    kw = dict(IMS_DELIVERED) if ims is None else dict(ims)
    flopy.mf6.ModflowIms(sim, print_option="SUMMARY", **kw)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=NAME, newtonoptions="NEWTON UNDER_RELAXATION", save_flows=False)
    flopy.mf6.ModflowGwfdisv(gwf, length_units="FEET", nlay=nlay, ncpl=ncpl, nvert=gp["nvert"], top=s["top"], botm=s["botm"],
                             vertices=gp["vertices"], cell2d=gp["cell2d"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=s["k"], k33overk=True, k33=s["k33ratio"])
    if not steady:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], sy=[0.10, 0.20, 0.20], ss=3.0e-6, transient={0: True})
    if strt is None:
        strt = np.full((nlay, ncpl), 5206.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfgnc(gwf, **gnc)
    chd = [((k, int(i)), CHD_W) for k in (1, 2) for i in np.where(s["chd_w"])[0]] + \
          [((k, int(i)), CHD_E) for k in (1, 2) for i in np.where(s["chd_e"])[0]]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: chd}, save_flows=True, pname="chd")
    # toe drain (layer 2), listed north (west to east), east (north to south), south (west to east)
    order = []
    for key, name, sortkey in (("drn_n", "toe_north", lambda i: s["xc"][i]), ("drn_e", "toe_east", lambda i: -s["yc"][i]),
                               ("drn_s", "toe_south", lambda i: s["xc"][i])):
        ids = sorted(np.where(s[key])[0], key=sortkey)
        order += [(int(i), name) for i in ids]
    drn = [((1, i), round(float(s["drn_elev"][i]), 3), round(DRAIN_C_PER_FT * float(max(s["dx"][i], s["dy"][i])), 3), name)
           for i, name in order]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: drn}, boundnames=True, mover=True, save_flows=True, pname="toe_drain")
    # recharge: array based with a time-array series in inches per year (SFAC converts to ft/d)
    tas = {float(t): (r * s["rfac"]).round(4) for t, r in zip(T_MONTH, RECH_IN_PER_YR)}
    tas.update(filename=f"{NAME}.rcha.tas", time_series_namerecord="rech_in_per_yr", interpolation_methodrecord="LINEAR",
               sfacrecord=round(1.0 / (12.0 * 365.0), 10))
    if steady:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH_IN_PER_YR[0] * s["rfac"] / (12.0 * 365.0), pname="rcha")
    else:
        flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES rech_in_per_yr", timearrayseries=tas, save_flows=True, pname="rcha")
    # reservoir = lake 1, vertical connections to the layer-1 cells below the floor, no separate bed layer
    fl = np.where(s["floor"])[0]
    conn = [(0, j, (0, int(i)), "VERTICAL", 3.0e30, 0.0, 0.0, 0.0, 0.0) for j, i in enumerate(fl)]
    stage0 = STAGE0_2026 if lake_constant_stage is None else lake_constant_stage
    pak = [(0, stage0, len(conn), "reservoir")]
    outlets = [(0, 0, -1, "WEIR", WEIR_CREST, WEIR_WIDTH, 0.0, 0.0)]
    if steady:
        per = {0: [(0, "STATUS", "CONSTANT"), (0, "STAGE", stage0)]}
        ts = None
    else:
        per = {}
        for ip in range(8):
            rows = [(0, "INFLOW", round(DIV_2026[ip] * ACFT, 1)), (0, "WITHDRAWAL", round(REL_2026[ip] * ACFT, 1))]
            if ip == 0:
                rows = [(0, "RAINFALL", "rain"), (0, "EVAPORATION", "evap")] + rows
            per[ip] = rows
        ts = dict(filename=f"{NAME}.lak.ts", time_series_namerecord=["rain", "evap"],
                  interpolation_methodrecord=["STEPWISE", "STEPWISE"],
                  timeseries=[(float(t), RAIN[min(i, 7)], EVAP[min(i, 7)]) for i, t in enumerate(T_MONTH)])
    lak = flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=1, packagedata=pak, connectiondata=conn, outlets=outlets,
                                  perioddata=per, boundnames=True, mover=True, save_flows=True, print_stage=False,
                                  stage_filerecord=f"{NAME}.lak.stg", budget_filerecord=f"{NAME}.lak.cbc",
                                  timeseries=ts, pname="reservoir")
    # pump station: the north and east reaches of the toe drain are pumped back into the reservoir
    mv = [("toe_drain", j, "reservoir", 0, "FACTOR", 1.0) for j, (i, name) in enumerate(order) if name != "toe_south"]
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=len(mv), maxpackages=2, packages=[("toe_drain",), ("reservoir",)],
                            perioddata={0: mv}, budget_filerecord=f"{NAME}.mvr.cbc", pname="mvr")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{NAME}.hds", budget_filerecord=f"{NAME}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    if write:
        sim.write_simulation(silent=True)
    return sim, s, dict(drn_order=order, floor_cells=fl)


SPINUP_IMS = dict(outer_dvclose=1e-6, outer_maximum=200, inner_maximum=200, inner_dvclose=1e-7,
                  rcloserecord=[1e-3, "strict"], linear_acceleration="BICGSTAB")


def write_delivered(out: Path, work: Path, shift: int = 0):
    """Grid, spin-up and the delivered model in folder out. shift = 1: the same site on a grid refined once more."""
    gp, gnc = make_grid(work / "gridgen", shift)
    # 1. spin-up: steady state with the reservoir held at the 2026 starting stage and the March recharge
    build(work / "spinup", gp, gnc, lake_constant_stage=STAGE0_2026, steady=True, ims=SPINUP_IMS)
    run_mf6(work / "spinup")
    h = flopy.utils.HeadFile(str(work / "spinup" / f"{NAME}.hds")).get_data()[:, 0, :]
    # 2. the delivered model, starting heads rounded to 0.001 ft
    out = Path(out)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    sim, s, info = build(out, gp, gnc, strt=np.round(h, 3))
    return gp, gnc, s, info


def main():
    work = scratch(TID, "make_inputs")
    gp, gnc, s, info = write_delivered(INPUTS / TID / "model", work)
    # 3. the 2027 operation schedule
    lines = ["from_date,diversion_acft_per_day,release_acft_per_day"]
    lines += [f"{d},{div:g},{rel:g}" for d, _, div, rel in SCHEDULE_2027]
    (INPUTS / TID / "operation_schedule_2027.csv").write_text("\n".join(lines) + "\n")
    size = sum(p.stat().st_size for p in (INPUTS / TID).rglob("*") if p.is_file())
    binaries = [p.name for p in (INPUTS / TID).rglob("*") if p.suffix.lower() in (".hds", ".cbc", ".grb", ".bin", ".stg")]
    assert not binaries and size < 5e6
    lined = s["floor"] & inrect(s["xc"], s["yc"], LINER)
    print(f"ncpl {s['ncpl']}  cells {3 * s['ncpl']}  floor cells {len(info['floor_cells'])}  lined cells {int(lined.sum())}"
          f"  drain cells {len(info['drn_order'])}  gnc {gnc['numgnc']}  inputs {size / 1e6:.2f} MB")
    print("floor area ft2", s["area"][s["floor"]].sum(), " lined area ft2", s["area"][lined].sum(),
          " volume at 5206 / 5230 acre-ft", lake_volume(s, 5206.0) / ACFT, lake_volume(s, 5230.0) / ACFT,
          " stage for 30 acre-ft", stage_from_volume(s, 30.0 * ACFT))
    from common import clean_binaries
    clean_binaries(work)
    return gp, gnc, s, info


if __name__ == "__main__":
    main()
