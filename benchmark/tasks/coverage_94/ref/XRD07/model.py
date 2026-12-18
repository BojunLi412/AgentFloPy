"""XRD07 reference: source removal and monitored natural attenuation on the handed-over nested-grid model
(DISU with GNC; GWF + GWT).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads ../../inputs/XRD07/ ; writes answer.json.   Units of the handed-over model: metres and SECONDS; ug/L.
"""
import json
import os
import re
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD07"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

YEAR_S = 365.25 * 86400.0
T_CAP_YR, T_END_YR = 3.0, 30.0
STEPS_PER_YEAR = 12
C_LEACH = (2000.0, 200.0)             # ug/L in the recharge through the footprint: before / after the cap
PORO = 0.25
RHOB_G_CM3, KD_L_KG = 1.7, 0.20       # R = 1 + 1.7 * 0.20 / 0.25 = 2.36
HALF_LIFE_YR = 3.0
AL, ATH, ATV = 8.0, 0.8, 0.05         # m
C_LIMIT_B = 10.0                      # ug/L at MW-B


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def run(node_base=1, half_life_s=None, ssm=True, source="rch", period2="all", mst_keywords=True, dsp=None,
        gnc=True, scheme="TVD", xt3d_off=False, steps_per_year=STEPS_PER_YEAR, keep=False, ws=None, model_dir=None,
        decay_sorbed=True, gwt_rclose=1e-9, mwc_layer=None):
    ws = Path(ws or tempfile.mkdtemp(prefix="xrd07_", dir=tmp_base()))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(model_dir or INPUTS / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("valley")
    disu = gwf.disu
    nodes = disu.nodes.get_data()
    c2 = disu.cell2d.get_data()
    vt = disu.vertices.get_data()
    vx, vy = np.array(vt["xv"]), np.array(vt["yv"])
    xc, yc = np.array(c2["xc"]), np.array(c2["yc"])
    ivs = [[v for v in list(r)[4:] if v is not None] for r in c2]
    xmin = np.array([vx[iv].min() for iv in ivs])
    xmax = np.array([vx[iv].max() for iv in ivs])
    ymin = np.array([vy[iv].min() for iv in ivs])
    ymax = np.array([vy[iv].max() for iv in ivs])
    top, bot = disu.top.array, disu.bot.array
    area = disu.area.array
    # layers: nodes with top = 50 are layer 1, the others layer 2 (the DISU file has no layer index)
    lay = np.where(np.isclose(top, top.max()), 1, 2)
    npl = int((lay == 1).sum())
    base = model_dir is None
    assert (not base) or (nodes == 3480 and npl == 1740)

    def node_at(x, y, layer):
        """Node of the given layer that contains (x, y).  On a refined comparison grid the point is the corner
        of four cells: then all cells inside the 20 m cell of the handed-over grid are returned."""
        s = np.where((lay == layer) & (xmin < x) & (x < xmax) & (ymin < y) & (y < ymax))[0]
        if len(s) == 1:
            return [int(s[0])]
        assert not base
        s = np.where((lay == layer) & (np.abs(xc - x) < 10.0) & (np.abs(yc - y) < 10.0))[0]
        assert len(s) > 1
        return [int(v) for v in s]
    # ---- time: two stress periods (before / after the cap)
    periods = [(T_CAP_YR * YEAR_S, int(round(T_CAP_YR * steps_per_year))),
               ((T_END_YR - T_CAP_YR) * YEAR_S, int(round((T_END_YR - T_CAP_YR) * steps_per_year)))]
    sim.tdis.nper = 2
    sim.tdis.perioddata = [(p[0], p[1], 1.0) for p in periods]
    # ---- residual source: recharge through the footprint carries benzene (auxiliary concentration + SSM)
    gj = json.loads((INPUTS / "source_footprint.geojson").read_text())["features"][0]
    poly = np.array(gj["geometry"]["coordinates"][0])
    fp = np.where((lay == 1) & (xc > poly[:, 0].min()) & (xc < poly[:, 0].max())
                  & (yc > poly[:, 1].min()) & (yc < poly[:, 1].max()))[0]
    assert abs(area[fp].sum() - 60.0 * 40.0) < 1e-6 and ((not base) or len(fp) == 6)
    old = gwf.rch.stress_period_data.get_data()[0]
    assert len(old) == npl
    rch0 = float(old["recharge"][0])
    gwf.remove_package("rch")
    if not gnc:
        gwf.remove_package("gnc")
    fpset = set(int(n) for n in fp)
    if source == "src":                                           # alternative formulation: mass loading (SRC)
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[(tuple(r["cellid"]), float(r["recharge"])) for r in old],
                                pname="RCH")
    elif source == "rch":
        spd = {}
        for ip in (0, 1):
            if ip == 1 and period2 == "footprint_only":          # trap: second block lists only the changed cells
                spd[ip] = [((int(n),), float(old["recharge"][0]), C_LEACH[1]) for n in fp]
            else:
                spd[ip] = [(tuple(r["cellid"]), float(r["recharge"]),
                            C_LEACH[ip] if int(r["cellid"][0]) in fpset else 0.0) for r in old]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="RCH")
    else:                                                         # trap: footprint cells held at the leachate value
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[(tuple(r["cellid"]), float(r["recharge"])) for r in old],
                                pname="RCH")
    # ---- transport model on the same DISU grid
    gp = dict(nodes=nodes, nja=disu.nja.get_data(), nvert=disu.nvert.get_data(), top=top, bot=bot, area=area,
              iac=disu.iac.array, ja=disu.ja.array, ihc=disu.ihc.array, cl12=disu.cl12.array, hwva=disu.hwva.array,
              angldegx=disu.angldegx.array, vertices=[list(v) for v in vt],
              cell2d=[[v for v in list(r) if v is not None] for r in c2])
    df = pd.read_csv(INPUTS / "benzene_2026.csv")
    nbase = 3480
    cb0 = np.zeros(nbase)
    idx = df["node"].to_numpy() - node_base                      # file numbers nodes from 1, arrays from 0
    cb0[idx[idx < nbase]] = df["benzene_ug_L"].to_numpy()[idx < nbase]
    if base:
        c0 = cb0
    else:                                                         # comparison grid: value of the handed-over cell
        bs = flopy.mf6.MFSimulation.load(sim_ws=str(INPUTS / "model"), exe_name=MF6, verbosity_level=0,
                                         load_only=["disu"])
        bd = bs.get_model("valley").disu
        bc2, bvt = bd.cell2d.get_data(), bd.vertices.get_data()
        bvx, bvy = np.array(bvt["xv"]), np.array(bvt["yv"])
        bivs = [[v for v in list(r)[4:] if v is not None] for r in bc2]
        bx0 = np.array([bvx[iv].min() for iv in bivs]); bx1 = np.array([bvx[iv].max() for iv in bivs])
        by0 = np.array([bvy[iv].min() for iv in bivs]); by1 = np.array([bvy[iv].max() for iv in bivs])
        blay = np.where(np.isclose(bd.top.array, bd.top.array.max()), 1, 2)
        c0 = np.zeros(nodes)
        for n in range(nodes):
            m = np.where((blay == lay[n]) & (bx0 < xc[n]) & (xc[n] < bx1) & (by0 < yc[n]) & (yc[n] < by1))[0]
            c0[n] = cb0[m[0]]
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=gwt_rclose,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdisu(gwt, **gp)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    d = dict(alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0)
    d.update(dsp or {})
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=xt3d_off, **{k: v for k, v in d.items() if v is not None})
    lam = np.log(2.0) / (half_life_s if half_life_s is not None else HALF_LIFE_YR * YEAR_S)
    if mst_keywords:
        flopy.mf6.ModflowGwtmst(gwt, porosity=PORO, sorption="LINEAR", bulk_density=RHOB_G_CM3, distcoef=KD_L_KG,
                                first_order_decay=True, decay=lam, decay_sorbed=lam if decay_sorbed else 0.0)
    else:
        flopy.mf6.ModflowGwtmst(gwt, porosity=PORO, bulk_density=RHOB_G_CM3, distcoef=KD_L_KG, decay=lam,
                                decay_sorbed=lam)
    if source == "rch":
        flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH", "AUX", "CONCENTRATION")] if ssm else None)
    elif source == "src":
        flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtsrc(gwt, stress_period_data={ip: [((int(n),), rch0 * float(area[n]) * C_LEACH[ip]) for n in fp]
                                                         for ip in (0, 1)})
    else:
        flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={0: [((int(n),), C_LEACH[0]) for n in fp],
                                                         1: [((int(n),), C_LEACH[1]) for n in fp]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budgetcsv_filerecord="gwt.budget.csv",
                           saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="valley", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, (ws / "mfsim.lst").read_text()[-2000:]
    # ---- results
    mw = pd.read_csv(INPUTS / "monitoring_wells.csv").set_index("name")
    na = node_at(mw.loc["MW-A", "x_m"], mw.loc["MW-A", "y_m"], int(mw.loc["MW-A", "layer"]))
    nb = node_at(mw.loc["MW-B", "x_m"], mw.loc["MW-B", "y_m"], int(mw.loc["MW-B", "layer"]))
    nc = node_at(mw.loc["MW-C", "x_m"], mw.loc["MW-C", "y_m"], mwc_layer or int(mw.loc["MW-C", "layer"]))
    assert mwc_layer or (not base) or nc[0] == na[0] + npl        # MW-C lies under MW-A, one layer down
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    times = np.array(u.get_times())
    call = np.array([u.get_data(totim=t).ravel() for t in times])
    ca, cb, cc = call[:, na].mean(axis=1), call[:, nb].mean(axis=1), call[:, nc].mean(axis=1)
    cend = u.get_data(totim=times[-1]).ravel()
    u.close()
    ty = times / YEAR_S
    i10 = int(np.argmin(np.abs(ty - 10.0)))
    i2 = int(np.argmin(np.abs(ty - 2.0)))
    assert abs(ty[i10] - 10.0) < 1e-6 and abs(ty[i2] - 2.0) < 1e-6
    t_b = None
    if cb[-1] < C_LIMIT_B:
        above = np.where(cb >= C_LIMIT_B)[0]
        if len(above):
            a = above[-1]
            t_b = float(ty[a] + (cb[a] - C_LIMIT_B) / (cb[a] - cb[a + 1]) * (ty[a + 1] - ty[a]))
        else:
            t_b = 0.0
    # mass degraded: time integral of the two decay terms (aqueous + sorbed) from the budget summary CSV,
    # cross-checked with the cumulative budget of the listing file
    bc = pd.read_csv(ws / "gwt.budget.csv")
    bc.columns = [c.strip() for c in bc.columns]
    dts = np.diff(np.concatenate([[0.0], bc["time"].to_numpy()]))
    deg = {"DECAY-AQUEOUS": 0.0, "DECAY-SORBED": 0.0}
    last_rate = 0.0
    if mst_keywords:
        for nm in deg:
            col = [c for c in bc.columns if c.startswith(nm) and c.endswith("_OUT")][0]
            colin = [c for c in bc.columns if c.startswith(nm) and c.endswith("_IN")][0]
            rate = bc[col].to_numpy() - bc[colin].to_numpy()
            deg[nm] = float(np.sum(rate * dts))
            last_rate += float(rate[-1])
    lst = (ws / "gwt.lst").read_text()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    inn, out = blk[blk.index("IN:"):blk.index("OUT:")], blk[blk.index("OUT:"):]

    def cum(txt, name):
        m = re.search(r"^\s*%s =\s*([-+0-9.Ee]+)" % name, txt, re.M)
        return float(m.group(1)) if m else 0.0
    if mst_keywords:
        assert abs(cum(out, "DECAY-AQUEOUS") + cum(out, "DECAY-SORBED") - sum(deg.values())) < 1e-6 * sum(deg.values())
    hf = flopy.utils.HeadFile(str(ws / "valley.hds"))
    h = hf.get_data(totim=hf.get_times()[-1]).ravel()
    hf.close()
    sat = np.where(lay == 1, np.clip(h - bot, 0, None), top - bot)
    rfac = PORO + (RHOB_G_CM3 * KD_L_KG if mst_keywords else 0.0)
    kg = 1.0e-6                                                   # ug/L x m3 = mg -> kg
    res = {
        "c_mwa_30yr_ug_L": float(ca[-1]),
        "c_mwc_2yr_ug_L": float(cc[i2]),
        "t_mwb_below_10_yr": t_b,
        "mass_degraded_kg": sum(deg.values()) * kg,
        "_c_mwa_10yr": float(ca[i10]),
        "_c_mwc_series": [round(float(cc[int(np.argmin(np.abs(ty - y)))]), 3) for y in (0.5, 1, 2, 3, 5, 10, 30)],
        "_c_mwc_max": float(cc.max()), "_t_mwc_max_yr": float(ty[int(np.argmax(cc))]),
        "_c_mwa_series": [round(float(ca[int(np.argmin(np.abs(ty - y)))]), 2) for y in (1, 3, 5, 10, 15, 20, 30)],
        "_c_mwb_series": [round(float(cb[int(np.argmin(np.abs(ty - y)))]), 2) for y in (1, 3, 5, 10, 15, 20, 30)],
        "_mwb_crossings": int(np.sum((cb[:-1] >= C_LIMIT_B) & (cb[1:] < C_LIMIT_B))),
        "_mass_degraded_aqueous_only_kg": deg["DECAY-AQUEOUS"] * kg,
        "_mass_degraded_last_rate_times_T_kg": last_rate * times[-1] * kg,
        "_mass_start_kg": float(np.sum(c0 * area * np.where(lay == 1, np.clip(h - bot, 0, None), top - bot) * rfac)) * kg,
        "_mass_end_kg": float(np.sum(cend * area * sat * rfac)) * kg,
        "_leachate_in_kg": (cum(inn, "RCH") + cum(inn, "SRC")) * kg, "_cnc_net_in_kg": (cum(inn, "CNC") - cum(out, "CNC")) * kg, "_river_out_kg": cum(out, "RIV") * kg, "_chd_out_kg": cum(out, "CHD") * kg,
        "_nodes_mwa_mwb_mwc_1based": [na[0] + 1, nb[0] + 1, nc[0] + 1], "_runtime_s": rt, "_c_min": float(cend.min()),
        "_head_at_mwa": float(h[na].mean()),
    }
    res["_balance_residual_kg"] = (res["_mass_start_kg"] + res["_leachate_in_kg"] + res["_cnc_net_in_kg"] - res["_river_out_kg"]
                                   - res["_chd_out_kg"] - res["mass_degraded_kg"] - res["_mass_end_kg"])
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


KEYS = ["c_mwa_30yr_ug_L", "c_mwc_2yr_ug_L", "t_mwb_below_10_yr", "mass_degraded_kg"]

if __name__ == "__main__":
    t0 = time.time()
    r = run()
    (HERE / "answer.json").write_text(json.dumps({k: (round(float(r[k]), 4) if r[k] is not None else None) for k in KEYS}, indent=1))
    for k, v in r.items():
        print(k, v)
    print("wall time", round(time.time() - t0, 1), "s")
