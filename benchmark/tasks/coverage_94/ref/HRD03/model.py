"""HRD03 reference: funnel-and-gate with a reactive gate, added to the handed-over DISV model
(GWF + PRT + GWT in one simulation).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads ../../inputs/HRD03/ (model/, funnel_walls.csv, zones.geojson, release_points.csv); writes answer.json.
Units of the handed-over model: metres and days.  Concentrations in ug/L.
"""
import json
import os
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "HRD03"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

K_GATE = 5.0e-4 * 86400.0          # 5e-4 m/s -> 43.2 m/d
PORO_AQ, PORO_GATE = 0.30, 0.45
WALL_K = 1.0e-9 * 86400.0          # 1e-9 m/s -> 8.64e-5 m/d
WALL_B = 0.5                       # m equivalent thickness
HALF_LIFE_D = 36.0 / 24.0          # 36 hours: the value the solver has to ask for (key file, clarifications)
C_SOURCE = 2000.0                  # ug/L
AL, AT = 1.0, 0.1                  # m
T_END, NSTP = 3650.0, 365
MP3 = (113.75, 60.25)              # monitoring port MP-3 inside the gate, 0.25 m from its downstream face


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def cell_edges(vx, vy, cell2d):
    """For every cell the list of its edges ((x1, y1), (x2, y2))."""
    out = []
    for c in cell2d:
        iv = list(c[4:4 + c[3]])
        if iv[0] == iv[-1]:
            iv = iv[:-1]
        out.append([((vx[a], vy[a]), (vx[b], vy[b])) for a, b in zip(iv, iv[1:] + iv[:1])])
    return out


def faces_on_segment(edges, xc, yc, seg, tol=1e-6):
    """Pairs of cells (i, j) whose common face lies on the wall segment seg = (x1, y1, x2, y2), with the
    length of the common face.  Walls are parallel to an axis."""
    x1, y1, x2, y2 = seg
    vertical = abs(x1 - x2) < tol
    lo, hi = (min(y1, y2), max(y1, y2)) if vertical else (min(x1, x2), max(x1, x2))
    side_a, side_b = [], []
    for i, es in enumerate(edges):
        for (xa, ya), (xb, yb) in es:
            if vertical:
                if abs(xa - x1) < tol and abs(xb - x1) < tol:
                    a, b = min(ya, yb), max(ya, yb)
                    if a >= lo - tol and b <= hi + tol:
                        (side_a if xc[i] < x1 else side_b).append((i, a, b))
            else:
                if abs(ya - y1) < tol and abs(yb - y1) < tol:
                    a, b = min(xa, xb), max(xa, xb)
                    if a >= lo - tol and b <= hi + tol:
                        (side_a if yc[i] < y1 else side_b).append((i, a, b))
    pairs = []
    for i, a, b in side_a:
        for j, c, d in side_b:
            ov = min(b, d) - max(a, c)
            if ov > tol:
                pairs.append((i, j, ov))
    return pairs


def run(half_life_d=HALF_LIFE_D, model_dir=None, walls=("wing_south", "wing_north", "gate_side_south", "gate_side_north"),
        k_gate=K_GATE, poro_gate_prt=PORO_GATE, poro_gate_gwt=PORO_GATE, decay_keyword=True, extend=True,
        tdis=(T_END, NSTP), scheme="TVD", keep=False, ws=None, with_gwt=True, hydchr=None, xt3d_dsp=True,
        cw=MP3, strict=True, no_disp_ring=False, al=AL, at=AT):
    model_dir = Path(model_dir or INPUTS / "model")
    ws = Path(ws or tempfile.mkdtemp(prefix="hrd03_", dir=tmp_base()))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(model_dir), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("site")
    disv = gwf.disv
    ncpl = disv.ncpl.get_data()
    verts = disv.vertices.get_data()
    c2 = disv.cell2d.get_data()
    vx, vy = np.array(verts["xv"]), np.array(verts["yv"])
    cell2d = [[r[0], r[1], r[2], r[3]] + [v for v in list(r)[4:] if v is not None] for r in c2]
    xc, yc = np.array([c[1] for c in cell2d]), np.array([c[2] for c in cell2d])
    edges = cell_edges(vx, vy, cell2d)
    # ---- design files
    wdf = pd.read_csv(INPUTS / "funnel_walls.csv")
    zones = json.loads((INPUTS / "zones.geojson").read_text())
    poly = {f["properties"]["name"]: np.array(f["geometry"]["coordinates"][0]) for f in zones["features"]}

    def inside(name):
        p = poly[name]
        return (xc > p[:, 0].min()) & (xc < p[:, 0].max()) & (yc > p[:, 1].min()) & (yc < p[:, 1].max())
    gate = np.where(inside("gate"))[0]
    src = np.where(inside("source_zone"))[0]
    # ---- gate conductivity
    k = gwf.npf.k.array.copy()
    k[0, gate] = k_gate
    gwf.npf.k = k
    # ---- funnel walls as horizontal flow barriers
    hc = hydchr if hydchr is not None else WALL_K / WALL_B
    hfb, wall_len = [], {}
    for r in wdf.itertuples():
        if r.name not in walls:
            continue
        prs = faces_on_segment(edges, xc, yc, (r.x1_m, r.y1_m, r.x2_m, r.y2_m))
        wall_len[r.name] = float(sum(p[2] for p in prs))
        seg_len = abs(r.x2_m - r.x1_m) + abs(r.y2_m - r.y1_m)
        assert abs(wall_len[r.name] - seg_len) < 1e-6, (r.name, wall_len[r.name], seg_len)   # no gaps, no overlap
        hfb += [((0, int(i)), (0, int(j)), hc) for i, j, _ in prs]
    if hfb:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    # ---- time discretisation
    sim.tdis.perioddata = [(tdis[0], tdis[1], 1.0)]
    # ---- particle tracking
    grid_kw = dict(nlay=1, ncpl=ncpl, nvert=disv.nvert.get_data(), top=disv.top.array, botm=disv.botm.array,
                   vertices=[list(v) for v in verts], cell2d=cell2d)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdisv(prt, **grid_kw)
    poro = np.full((1, ncpl), PORO_AQ)
    poro[0, gate] = poro_gate_prt
    izone = np.zeros((1, ncpl), dtype=int)
    izone[0, gate] = 1
    flopy.mf6.ModflowPrtmip(prt, porosity=poro, izone=izone)
    rp = pd.read_csv(INPUTS / "release_points.csv")
    from matplotlib.path import Path as MPath
    polys = [MPath(np.array(e)[:, 0, :]) for e in edges]

    def cell_of(x, y):
        cand = np.argsort((xc - x) ** 2 + (yc - y) ** 2)[:12]
        for i in cand:
            if polys[i].contains_point((x, y), radius=1e-9) or polys[i].contains_point((x, y), radius=-1e-9):
                return int(i)
        raise ValueError((x, y))
    rel = [(n, (0, cell_of(r.x_m, r.y_m)), r.x_m, r.y_m, r.z_m) for n, r in enumerate(rp.itertuples())]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rel), packagedata=rel, perioddata={0: ["FIRST"]}, pname="PRP",
                            extend_tracking=extend, exit_solve_tolerance=1e-7)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_exit=True,
                           track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="site", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    # ---- transport
    icw = cell_of(*cw)
    if with_gwt:
        gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
        imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8,
                                    rcloserecord=1e-6, outer_maximum=100, inner_maximum=500,
                                    linear_acceleration="BICGSTAB")
        sim.register_ims_package(imst, ["gwt"])
        flopy.mf6.ModflowGwtdisv(gwt, **grid_kw)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
        alh, ath = np.full((1, ncpl), al), np.full((1, ncpl), at)
        if no_disp_ring:                       # diagnostic only: no dispersion in the cells that touch a wall
            ring = sorted({int(i) for a, b, _ in hfb for i in (a[1], b[1])})
            alh[0, ring] = 0.0
            ath[0, ring] = 0.0
        flopy.mf6.ModflowGwtdsp(gwt, alh=alh, ath1=ath, diffc=0.0, xt3d_off=not xt3d_dsp)
        porg = np.full((1, ncpl), PORO_AQ)
        porg[0, gate] = poro_gate_gwt
        lam = np.zeros((1, ncpl))
        lam[0, gate] = np.log(2.0) / half_life_d
        if decay_keyword:
            flopy.mf6.ModflowGwtmst(gwt, porosity=porg, first_order_decay=True, decay=lam)
        else:
            flopy.mf6.ModflowGwtmst(gwt, porosity=porg, decay=lam)
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, int(i)), C_SOURCE) for i in src])
        flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn",
                               saverecord=[("CONCENTRATION", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="site", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, buff = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, (ws / "mfsim.lst").read_text()[-2000:]
    # ---- particle results.  Only cell-exit events (IREASON = 1) are used.  A particle passes the gate if it
    #      crosses the gate's upstream face (x = 110, 57 < y < 63); its residence time is the time between that
    #      crossing and the crossing of the downstream face (x = 114).  Cross-check: the same from the zone
    #      numbers (IZONE = 1 in gate cells) of the exit records.
    trk = pd.read_csv(ws / "prt.trk.csv")
    trk = trk[trk["ireason"] == 1].sort_values(["irpt", "t"])
    n = len(rel)
    gx0, gx1 = poly["gate"][:, 0].min(), poly["gate"][:, 0].max()
    gy0, gy1 = poly["gate"][:, 1].min(), poly["gate"][:, 1].max()
    through, res_times, res_zone, n_side_exit = 0, [], [], 0
    for irpt, g in trk.groupby("irpt"):
        x, y, t, z = (g[c].to_numpy() for c in ("x", "y", "t", "izone"))
        i_in = np.where((np.abs(x - gx0) < 1e-6) & (y > gy0) & (y < gy1))[0]
        if len(i_in) == 0:
            continue
        through += 1
        i_out = np.where((np.abs(x - gx1) < 1e-6) & (y > gy0) & (y < gy1) & (np.arange(len(x)) > i_in[0]))[0]
        iz = np.where(z == 1)[0]                              # exits from gate cells
        if len(iz) == 0:
            continue                                          # stopped before leaving the first gate cell
        res_zone.append(t[iz[-1]] - t[iz[0] - 1])            # last exit from a gate cell - exit from the cell before
        res_times.append(t[i_out[0]] - t[i_in[0]] if len(i_out) else res_zone[-1])
        n_side_exit += 0 if len(i_out) else 1
    if strict:                                                # reference: every path leaves through the downstream face
        assert n_side_exit == 0 and np.allclose(res_times, res_zone, rtol=1e-9, atol=1e-9)
    # ---- flow through the gate: flow across the gate's upstream opening (faces on x = 110, 57 < y < 63)
    grb = flopy.mf6.utils.MfGrdFile(str(ws / "site.disv.grb"))
    ia, ja = grb.ia, grb.ja
    cbc = flopy.utils.CellBudgetFile(str(ws / "site.cbc"), precision="double")
    fja = cbc.get_data(text="FLOW-JA-FACE")[-1].ravel()
    cbc.close()
    gset = set(int(i) for i in gate)
    xg0 = poly["gate"][:, 0].min()
    q_in = 0.0
    for i in gate:
        for p in range(ia[i] + 1, ia[i + 1]):
            j = ja[p]
            if j not in gset and xc[j] < xg0:
                q_in += fja[p]                              # positive = into the gate cell
    hf = flopy.utils.HeadFile(str(ws / "site.hds"))
    h = hf.get_data()[0, 0]
    hf.close()
    res = {
        "capture_fraction_gate": through / n,
        "median_gate_residence_d": float(np.median(res_times)) if res_times else None,
        "gate_flow_m3_d": float(q_in),
        "conc_mp3_ug_L": None,
        "_n_through": through, "_n_left_gate_through_its_side": n_side_exit, "_n_gate_cells": int(len(gate)), "_n_source_cells": int(len(src)),
        "_n_hfb": len(hfb), "_wall_len": wall_len, "_runtime_s": rt, "_mp3_cell_1based": icw + 1,
        "_head_up_down_gate": [float(h[cell_of(108.25, 60.25)]), float(h[cell_of(115.75, 60.25)])],
        "_min_sat_thickness": float((h - gwf.disv.botm.array[0]).min()),
        "_gate_sat_thickness": float(np.mean((h - gwf.disv.botm.array[0])[gate])),
        "_residence_min_max": [float(np.min(res_times)), float(np.max(res_times))] if res_times else None,
    }
    if with_gwt:
        u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
        c = u.get_data()[0, 0]
        u.close()
        res["conc_mp3_ug_L"] = float(c[icw])
        res["_conc_gate_inflow_face"] = float(np.mean(c[[cell_of(109.75, y) for y in (58.25, 60.25, 61.75)]]))
        res["_conc_behind_wing"] = float(c[cell_of(112.5, 50.5)])
        res["_conc_3m_downstream_of_gate"] = float(c[cell_of(117.25, 60.25)])
        lst = (ws / "gwt.lst").read_text()
        res["_gwt_warnings"] = [ln.strip() for ln in lst.splitlines() if "WARNING" in ln][:4]
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


KEYS = ["capture_fraction_gate", "median_gate_residence_d", "gate_flow_m3_d", "conc_mp3_ug_L"]

if __name__ == "__main__":
    t0 = time.time()
    r = run()
    (HERE / "answer.json").write_text(json.dumps({k: round(r[k], 4) for k in KEYS}, indent=1))
    print(json.dumps(r, indent=1))
    print("wall time", round(time.time() - t0, 1), "s")
