"""XSS09: generate everything the solver receives in tasks/coverage_94/inputs/XSS09/.

    model/                 the pre-mining MF6 model (steady state, DISU quadtree grid with ghost nodes, creek as SFR)
    pit_schedule.csv       mining stages: start date, floor elevation, footprint file
    pit_stage1.geojson ... footprint polygons of the stages
    dewatering_bores.csv   the two dewatering bores
    monitoring.csv         monitoring bore, pit-lake gauge point, creek discharge point and stream gauge

    python make_inputs.py        (needs gridgen; a few seconds)

The model is deliberately left as a consultant would hand over a calibrated steady-state model:
  * layers 2 and 3 are non-convertible (ICELLTYPE = 0 in NPF, ICONVERT = 0 in STO): fine before mining, wrong for a
    pit that drains them and for a void with specific yield 1 (trap: existing_model_setting);
  * mfsim.nam has CONTINUE and the IMS file allows 6 outer iterations at a closure of 0.05 m (a set-up for fast
    calibration runs): the steady model converges with it, the mining run does not (trap: solver_convergence);
  * the STO file has a single PERIOD block (STEADY-STATE in period 1).
"""
from __future__ import annotations
import json, shutil, sys
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.gridgen import Gridgen

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, GRIDGEN, INPUTS, scratch, run_mf6, clean_binaries

TID = "XSS09"
OUT = INPUTS / TID

# ------------------------------------------------------------------------------------------------------ geometry
LX, LY, D0 = 5000.0, 4000.0, 250.0
NLAY = 3
TOP = 200.0                                         # flat model top, m AHD
BOT = [170.0, 140.0, 100.0]                         # flat layer bottoms, m AHD
ACTIVE = [(0.0, 500.0), (750.0, 0.0), (5000.0, 0.0), (5000.0, 3250.0), (4250.0, 4000.0), (0.0, 4000.0), (0.0, 500.0)]
REFINE_PIT = [(2000.0, 1750.0), (3250.0, 1750.0), (3250.0, 2750.0), (2000.0, 2750.0), (2000.0, 1750.0)]   # level 2
CREEK = [(0.0, 1300.0), (1200.0, 1250.0), (2200.0, 1050.0), (3300.0, 1100.0), (4200.0, 1400.0), (5000.0, 1450.0)]
# pit stages (footprint polygons, floors)
STAGE_A = [(2395.0, 2020.0), (2850.0, 1940.0), (3010.0, 2255.0), (2835.0, 2530.0), (2380.0, 2495.0), (2310.0, 2270.0)]
STAGE_B = [(2520.0, 2130.0), (2785.0, 2105.0), (2840.0, 2305.0), (2725.0, 2455.0), (2505.0, 2425.0)]
STAGE_C = [(2260.0, 1880.0), (2940.0, 1860.0), (3135.0, 2270.0), (2960.0, 2650.0), (2315.0, 2610.0), (2130.0, 2250.0)]
SCHEDULE = [(1, "2027-01-01", 170.0, "pit_stage1.geojson", STAGE_A),
            (2, "2028-01-01", 140.0, "pit_stage2.geojson", STAGE_B),
            (3, "2029-07-01", 170.0, "pit_stage3.geojson", STAGE_C)]
# dewatering bores (name, x, y, screen top, screen bottom, radius m, rate L/s)
BORES = [("DW1", 3200.0, 2510.0, 165.0, 100.0, 0.15, 6.0),    # both in the fault zone, outside the final pit
         ("DW2", 2790.0, 1800.0, 165.0, 100.0, 0.15, 4.0)]
MONITOR = dict(MB3=(3150.0, 2540.0, 3),            # monitoring bore: x, y, layer
               PITGAUGE=(2660.0, 2280.0, 2),        # staff gauge of the future pit lake (inside stage 2)
               DISCHARGE=(2590.0, 1070.0),          # where the mine water enters the creek
               GAUGE=(3560.0, 1190.0))              # stream gauge


def dist_to_polyline(x, y, line):
    d = np.full(np.shape(x), 1e30)
    for (x0, y0), (x1, y1) in zip(line[:-1], line[1:]):
        vx, vy = x1 - x0, y1 - y0
        t = np.clip(((x - x0) * vx + (y - y0) * vy) / (vx * vx + vy * vy), 0.0, 1.0)
        d = np.minimum(d, np.hypot(x - (x0 + t * vx), y - (y0 + t * vy)))
    return d


def in_poly(x, y, poly):
    """Even-odd rule; also returns the distance of the point to the polygon outline."""
    inside = False
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        if (y0 > y) != (y1 > y) and x < (x1 - x0) * (y - y0) / (y1 - y0) + x0:
            inside = not inside
    d = float(dist_to_polyline(np.array(x), np.array(y), list(poly) + [poly[0]]))
    return inside, d


def build_grid(ws, d0=D0, top_mode="flat"):
    ncol, nrow = int(LX / d0), int(LY / d0)
    xb = (np.arange(ncol) + 0.5) * d0
    yb = LY - (np.arange(nrow) + 0.5) * d0
    X, Y = np.meshgrid(xb, yb)
    # The model top is a flat level of 200 m AHD, above the water table everywhere (ground level is not represented).
    # Reason (found while building, see evidence/ev_gnc_newton.py): with NEWTON the conductance of a connection is
    # weighted with the saturation of the upstream cell; if the two cells of a ghost-node connection have different
    # tops, the ghost-node correction jumps when the flow across that connection reverses, and the outer iteration
    # can cycle for ever at a step where the two heads are almost equal.
    top = np.full((nrow, ncol), TOP)
    if top_mode == "terrain":                         # (evidence run only) a terrain-like top that differs from cell to cell
        top = np.round(190.0 + 0.010 * dist_to_polyline(X, Y, CREEK) - 0.0012 * X, 1)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws))
    gwf = flopy.mf6.ModflowGwf(sim, modelname="base")
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=nrow, ncol=ncol, delr=d0, delc=d0, top=top, botm=BOT)
    g = Gridgen(gwf.modelgrid, model_ws=str(ws), exe_name=str(GRIDGEN))
    g.add_active_domain([[ACTIVE]], range(NLAY))
    g.add_refinement_features([[REFINE_PIT]], "polygon", 2, range(NLAY))
    g.add_refinement_features([CREEK], "line", 1, range(NLAY))
    g.build(verbose=False)
    props = g.get_gridprops_disu6()
    gnc = g.get_gridprops_gnc6(dis_type="disu")
    nodelay = g.get_nodelay()
    assert len(set(nodelay)) == 1
    creek = g.intersect([CREEK], "line", 0)
    return props, gnc, int(nodelay[0]), creek


def smooth(x, y, a, b, p, q):
    return np.sin(2 * np.pi * x / a + p) * np.cos(2 * np.pi * y / b + q)


def main(out=OUT, d0=D0, top_mode="flat", check=True):
    """out: folder to write (default: the solver's inputs); d0: base cell size (125 m for the refined check grid)."""
    out = Path(out)
    ws = scratch(TID, "make_inputs_" + out.name)
    props, gnc, ncpl, creek = build_grid(ws / "gridgen", d0, top_mode)
    fine = (D0 / 4.0) * d0 / D0                      # cell size inside the pit refinement
    nodes = props["nodes"]
    assert nodes == NLAY * ncpl
    c2 = np.array([(c[1], c[2]) for c in props["cell2d"]])
    xc, yc = c2[:, 0], c2[:, 1]
    lay = np.repeat(np.arange(NLAY), ncpl)
    top, bot, area = np.array(props["top"]), np.array(props["bot"]), np.array(props["area"])
    assert np.allclose(bot[lay == 0], 170.0) and np.allclose(bot[lay == 2], 100.0)

    # ---------------------------------------------------------------------------- hydraulic properties (m/d)
    k = np.zeros(nodes)
    f1 = smooth(xc, yc, 3100.0, 2700.0, 0.7, -0.4)
    f2 = smooth(xc, yc, 2300.0, 3500.0, 1.9, 0.8)
    f3 = smooth(xc, yc, 4100.0, 1900.0, -0.6, 2.2)
    k[lay == 0] = (1.5 * np.exp(0.6 * f1))[lay == 0]                # weathered rock and alluvium
    k[lay == 1] = (0.08 * np.exp(0.8 * f2))[lay == 1]               # fractured rock
    k[lay == 2] = (0.012 * np.exp(0.5 * f3))[lay == 2]              # fresh rock
    # fault zone: a 150 m wide band through the east of the pit, striking N 30 E, in layers 2 and 3
    fx0, fy0, ang = 3050.0, 2250.0, np.radians(60.0)                # direction of the band (60 deg from the x axis)
    dfault = np.abs(-(xc - fx0) * np.sin(ang) + (yc - fy0) * np.cos(ang))
    k[(lay == 1) & (dfault < 75.0)] = 1.2
    k[(lay == 2) & (dfault < 75.0)] = 0.15
    k = np.round(k, 5)
    k33 = np.round(k / 10.0, 6)
    ss = np.choose(lay, [1.0e-5, 5.0e-6, 2.0e-6])
    sy = np.choose(lay, [0.05, 0.02, 0.01])
    icelltype = np.where(lay == 0, 1, 0)                            # layers 2 and 3 non-convertible (see docstring)

    # ---------------------------------------------------------------------------- the pre-mining model
    mws = out / "model"
    if out.exists():
        shutil.rmtree(out)
    mws.mkdir(parents=True)
    sim = flopy.mf6.MFSimulation(sim_name="valley", sim_ws=str(mws), exe_name=str(MF6), continue_=True)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, print_option="SUMMARY", outer_dvclose=0.05, outer_maximum=6,
                         under_relaxation="DBD", under_relaxation_theta=0.8, under_relaxation_kappa=1e-4,
                         under_relaxation_gamma=0.0, under_relaxation_momentum=0.0,
                         backtracking_number=20, backtracking_tolerance=1.05, backtracking_reduction_factor=0.1,
                         backtracking_residual_limit=0.002,
                         inner_maximum=100, inner_dvclose=0.01, rcloserecord=50.0, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True)
    flopy.mf6.ModflowGwfdisu(gwf, length_units="METERS", **props)
    flopy.mf6.ModflowGwfgnc(gwf, print_input=False, **gnc)
    flopy.mf6.ModflowGwfic(gwf, strt=190.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=k, k33=k33, save_specific_discharge=False)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=icelltype, ss=ss, sy=sy, steady_state={0: True})
    # recharge (m/d): about 45 mm/yr, more on the higher ground
    dcreek = dist_to_polyline(xc[:ncpl], yc[:ncpl], CREEK)
    rech = 1.1e-4 * (1.0 + 0.00012 * dcreek) * (1.0 + 0.15 * f2[:ncpl])
    rch = [[(n,), float(np.round(rech[n], 8))] for n in range(ncpl)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, maxbound=len(rch))
    # head-dependent boundaries on the eastern edge (groundwater leaving down the valley), layers 1 and 2
    ghb = []
    for n in range(2 * ncpl):
        if xc[n] > LX - 0.5 * np.sqrt(area[n]) - 1.0 and yc[n] < 3250.0:
            cond = k[n] * np.sqrt(area[n]) * (top[n] - bot[n] if lay[n] > 0 else 15.0) / 250.0
            ghb.append([(n,), 181.5, float(np.round(cond, 4))])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, maxbound=len(ghb))
    # two stock bores
    def node_at(x, y, k_):
        d = np.hypot(xc[:ncpl] - x, yc[:ncpl] - y)
        cand = [n for n in range(ncpl) if abs(xc[n] - x) <= 0.5 * np.sqrt(area[n]) and abs(yc[n] - y) <= 0.5 * np.sqrt(area[n])]
        assert len(cand) == 1, (x, y, cand)
        return cand[0] + k_ * ncpl
    wel = [[(node_at(1130.0, 2870.0, 1),), -25.0], [(node_at(3880.0, 2620.0, 1),), -40.0]]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, maxbound=2)
    # the creek: one reach per cell crossed, upstream (west) to downstream (east)
    pieces = sorted([r for r in creek if r["length"] > 0.0], key=lambda r: r["starting_distance"])
    cr = []
    for r in pieces:
        if cr and cr[-1]["nodenumber"] == int(r["nodenumber"]):
            cr[-1]["length"] += float(r["length"])
            cr[-1]["ending_distance"] = float(r["ending_distance"])
        else:
            cr.append(dict(nodenumber=int(r["nodenumber"]), length=float(r["length"]),
                           starting_distance=float(r["starting_distance"]), ending_distance=float(r["ending_distance"])))
    assert len({r["nodenumber"] for r in cr}) == len(cr) and (min(r["length"] for r in cr) > 20.0 or not check)
    assert abs(sum(r["length"] for r in cr) - sum(np.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(CREEK[:-1], CREEK[1:]))) < 1.0
    nreach = len(cr)
    pak, con = [], []
    for i, r in enumerate(cr):
        n = int(r["nodenumber"])
        mid = 0.5 * (r["starting_distance"] + r["ending_distance"])
        rtp = 187.0 - 0.0012 * mid                                   # bed top
        assert bot[n] + 5.0 < rtp < top[n] - 0.5, (i, rtp, top[n])
        pak.append([i, (n,), float(np.round(r["length"], 2)), 5.0, 0.0012, float(np.round(rtp, 3)), 0.5, 0.25, 0.035,
                    (1 if i in (0, nreach - 1) else 2), 1.0, 0])
        c = [i]
        if i > 0:
            c.append(i - 1)
        if i < nreach - 1:
            c.append(-(i + 1))
        con.append(c)
    flopy.mf6.ModflowGwfsfr(gwf, save_flows=True, print_flows=False, time_conversion=86400.0, length_conversion=1.0,
                            nreaches=nreach, packagedata=pak, connectiondata=con,
                            perioddata={0: [[0, "INFLOW", 2600.0]]},
                            budget_filerecord="valley.sfr.bud", pname="SFR-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="valley.hds", budget_filerecord="valley.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    run_mf6(mws, must_converge=False)
    h = flopy.utils.HeadFile(mws / "valley.hds").get_data().ravel()
    lst = (mws / "valley.lst").read_text()
    simlst = (mws / "mfsim.lst").read_text()
    assert "did not converge" not in simlst, "the delivered steady model must converge with its own settings"
    clean_binaries(mws)
    for f in list(mws.glob("*.lst")) + list(mws.glob("*.grb")) + list(mws.glob("*.bud")):
        f.unlink()

    # ---------------------------------------------------------------------------- data files
    for num, date, floor, fname, poly in SCHEDULE:
        gj = {"type": "FeatureCollection", "name": fname.replace(".geojson", ""),
              "features": [{"type": "Feature", "properties": {"stage": num, "floor_m_AHD": floor},
                            "geometry": {"type": "Polygon", "coordinates": [[list(p) for p in poly + [poly[0]]]]}}]}
        (out / fname).write_text(json.dumps(gj, indent=1))
    (out / "pit_schedule.csv").write_text(
        "stage,start_date,floor_m_AHD,footprint_file\n" +
        "".join(f"{num},{date},{floor:.1f},{fname}\n" for num, date, floor, fname, poly in SCHEDULE))
    (out / "dewatering_bores.csv").write_text(
        "bore,x_m,y_m,screen_top_m_AHD,screen_bottom_m_AHD,radius_m,rate_L_per_s\n" +
        "".join(f"{b[0]},{b[1]:.1f},{b[2]:.1f},{b[3]:.1f},{b[4]:.1f},{b[5]:.2f},{b[6]:.1f}\n" for b in BORES))
    (out / "monitoring.csv").write_text(
        "point,x_m,y_m,layer,what\n"
        f"MB3,{MONITOR['MB3'][0]:.1f},{MONITOR['MB3'][1]:.1f},3,monitoring bore in the fresh rock\n"
        f"PITGAUGE,{MONITOR['PITGAUGE'][0]:.1f},{MONITOR['PITGAUGE'][1]:.1f},2,pit-lake level gauge (deepest part of the pit)\n"
        f"DISCHARGE,{MONITOR['DISCHARGE'][0]:.1f},{MONITOR['DISCHARGE'][1]:.1f},,point where the mine water enters the creek\n"
        f"GAUGE,{MONITOR['GAUGE'][0]:.1f},{MONITOR['GAUGE'][1]:.1f},,stream gauge on the creek\n")

    # ---------------------------------------------------------------------------- checks and a summary for the builder
    info = {"nodes": int(nodes), "ncpl": int(ncpl), "nreach": nreach, "numgnc": int(gnc["numgnc"]),
            "head_min": float(h.min()), "head_max": float(h.max()),
            "cells_above_top_layer1": int((h[:ncpl] > top[:ncpl]).sum())}
    # every footprint lies in the 62.5 m cells and no cell centre is closer than 4 m to an outline
    for num, date, floor, fname, poly in SCHEDULE:
        ins, dmin = [], 1e9
        for n in range(ncpl):
            a, d = in_poly(xc[n], yc[n], poly)
            dmin = min(dmin, d)
            if a:
                ins.append(n)
                assert abs(area[n] - fine ** 2) < 1.0, "footprint cell outside the fine grid"
        assert dmin > 4.0 or not check, (fname, dmin)
        info[f"stage{num}_cells"] = len(ins)
        info[f"stage{num}_area_ha"] = len(ins) * fine ** 2 / 1e4
        info[f"stage{num}_min_dist_centre_to_outline_m"] = dmin
        info[f"stage{num}_premining_head_mean"] = float(h[ins].mean())
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    info["inputs_bytes"] = size
    info["files"] = sorted(str(p.relative_to(out)) for p in out.rglob("*") if p.is_file())
    import re
    m = re.findall(r"PERCENT DISCREPANCY =\s+([-\d.]+)", lst)
    info["steady_percent_discrepancy"] = float(m[-1]) if m else None
    if out == OUT:
        (Path(__file__).resolve().parent / "make_inputs_info.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))
    return info


if __name__ == "__main__":
    main()
