"""XPS05 reference: two fault-block models coupled with GWF-GWF and GWT-GWT exchanges across a normal fault
with 18 m throw (vertically staggered layers), steady flow, 20-year TCE transport.

West block x 0..1000 m, east block x 1000..2000 m, y 0..1000 m, 25-m cells, 7 layers per block:
  A (water table, convertible), B, C1..C4 (lower sand in 5-m sublayers), D.
Exchange: every pair of fault-adjacent cells (west column 40, east column 1, same row) whose vertical extents
overlap; IHC = 2 (vertically staggered), CL1 = CL2 = 12.5 m, HWVA = 25 m, ANGLDEGX = 0, CDIST = 25 m.

run_case options (defaults = reference):
  ihc        2 | 1
  connect    'overlap' | 'by_unit' (layer k <-> layer k, ignoring the throw)
  hwva_mode  'width' | 'area' (width x overlap passed as HWVA)
  disp       'ath2' | 'atv'
  src_units  'ug' (5000 ug/L, corrected) | 'mg_as_given' (5000 mg/L -> 5e6 ug/L)
  exg_adv    'tvd' | None (exchange default = upstream)
  mass_mode  'crossed' | 'east_storage'
  refine     1 | 2 ; nstp (steps per year)
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS05")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LY = 1000.0
XF = 1000.0
H_W, H_E = 44.0, 38.0
RCH = 0.150 / 365.25
YEARS = 20
DEFAULTS = dict(ihc=2, connect="overlap", hwva_mode="width", disp="ath2", src_units="ug", exg_adv="tvd",
                mass_mode="crossed", refine=1, nstp=12, atv=1.0, gouge_k=0.2, gouge_kv=1e-4)
GOUGE_W = 25.0


def layering(hs, blk):
    u = hs[hs.block == blk].set_index("unit")
    tops, bots, units = [], [], []
    for name, nsub in (("A", 1), ("B", 1), ("C", 4), ("D", 1)):
        t, b = u.loc[name, "top_m"], u.loc[name, "bottom_m"]
        dz = (t - b) / nsub
        for s in range(nsub):
            tops.append(t - s * dz)
            bots.append(t - (s + 1) * dz)
            units.append(name)
    return u, np.array(tops), np.array(bots), units


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    hs = pd.read_csv(os.path.join(INP, "hydrostratigraphy.csv"))
    ft = pd.read_csv(os.path.join(INP, "site_features.csv")).set_index("feature")
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    r = o["refine"]
    d = 25.0 / r
    nrow, ncb = int(LY / d), int(XF / d)
    sim = flopy.mf6.MFSimulation(sim_name="xps05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(YEARS * 365.25, YEARS * o["nstp"], 1.0)], time_units="days")
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex", outer_dvclose=1e-7,
                                inner_dvclose=1e-9, linear_acceleration="bicgstab")
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="gwt.ims", complexity="complex", outer_dvclose=1e-7,
                                inner_dvclose=1e-9, linear_acceleration="bicgstab")
    info = {}
    gwfs, gwts = {}, {}
    for blk, x0 in (("west", 0.0), ("east", XF)):
        u, tops, bots, units = layering(hs, blk)
        nlay = len(tops)
        info[blk] = dict(tops=tops, bots=bots, units=units, nlay=nlay, u=u, x0=x0)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="f" + blk, save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncb, delr=d, delc=d, top=tops[0], botm=list(bots),
                                xorigin=x0)
        kh = np.array([[[u.loc[un, "kh_m_per_d"]] * ncb] * nrow for un in units])
        kv = np.array([[[u.loc[un, "kv_m_per_d"]] * ncb] * nrow for un in units])
        if blk == "east" and o["gouge_k"] is not None:
            ng = int(round(GOUGE_W / d))          # fault gouge: first 25 m of the hanging wall
            kh[:, :, :ng] = o["gouge_k"]
            kv[:, :, :ng] = o["gouge_k"] if o["gouge_kv"] is None else o["gouge_kv"]
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1] + [0] * (nlay - 1), k=kh, k33=kv, save_specific_discharge=True,
                                save_saturation=True)
        flopy.mf6.ModflowGwfic(gwf, strt=42.0)
        flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
        jb = 0 if blk == "west" else ncb - 1
        hb = H_W if blk == "west" else H_E
        chd = [[(k, i, jb), hb] for k in range(nlay) if units[k] in ("A", "C") for i in range(nrow)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
        if blk == "east":
            w = ft.loc["supply_well_SW1"]
            i = int((LY - w.y_min_m) // d)
            j = int((w.x_min_m - x0) // d)
            kc = [k for k in range(nlay) if units[k] == "C"]
            info[blk]["well"] = [(k, i, j) for k in kc]
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, i, j), -w.value / len(kc), 0.0] for k in kc],
                                    auxiliary=["CONCENTRATION"], pname="WEL")
        flopy.mf6.ModflowGwfoc(gwf, budget_filerecord=f"f{blk}.cbc", head_filerecord=f"f{blk}.hds",
                               saverecord=[("BUDGET", "LAST"), ("HEAD", "LAST")])
        gwfs[blk] = gwf
    sim.register_solution_package(imsf, ["fwest", "feast"])
    for blk in ("west", "east"):
        I = info[blk]
        u = I["u"]
        gwt = flopy.mf6.ModflowGwt(sim, modelname="t" + blk, save_flows=True)
        flopy.mf6.ModflowGwtdis(gwt, nlay=I["nlay"], nrow=nrow, ncol=ncb, delr=d, delc=d, top=I["tops"][0],
                                botm=list(I["bots"]), xorigin=I["x0"])
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtmst(gwt, porosity=[u.loc[un, "porosity"] for un in I["units"]])
        flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
        if o["disp"] == "ath2":
            flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, alv=10.0, ath1=1.0, ath2=0.05, atv=o["atv"], diffc=1e-4)
        else:
            flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, alv=10.0, ath1=1.0, atv=0.05, diffc=1e-4)
        if blk == "west":
            s = ft.loc["TCE_source_zone"]
            c0 = s.value if o["src_units"] == "ug" else s.value * 1000.0
            cells = []
            for k in range(I["nlay"]):
                zc = 0.5 * (I["tops"][k] + I["bots"][k])
                if not (s.z_bottom_m < zc < s.z_top_m):
                    continue
                for i in range(nrow):
                    yc = LY - (i + 0.5) * d
                    if not (s.y_min_m < yc < s.y_max_m):
                        continue
                    for j in range(ncb):
                        xc = (j + 0.5) * d
                        if s.x_min_m < xc < s.x_max_m:
                            cells.append([(k, i, j), c0])
            I["src_cells"] = cells
            flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cells, pname="CNC")
            flopy.mf6.ModflowGwtssm(gwt)
        else:
            flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL", "AUX", "CONCENTRATION")])
        flopy.mf6.ModflowGwtoc(gwt, budget_filerecord=f"t{blk}.cbc", concentration_filerecord=f"t{blk}.ucn",
                               saverecord=[("BUDGET", "ALL"), ("CONCENTRATION", "ALL")],
                               printrecord=[("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f" + blk, exgmnameb="t" + blk,
                                filename=f"{blk}.gwfgwt")
        gwts[blk] = gwt
    sim.register_solution_package(imst, ["twest", "teast"])
    # exchange connections
    W, E = info["west"], info["east"]
    conn = []
    for i in range(nrow):
        if o["connect"] == "overlap":
            for kw in range(W["nlay"]):
                for ke in range(E["nlay"]):
                    ov = min(W["tops"][kw], E["tops"][ke]) - max(W["bots"][kw], E["bots"][ke])
                    if ov > 1e-9:
                        conn.append((kw, ke, i, ov))
        else:
            for k in range(W["nlay"]):
                conn.append((k, k, i, min(W["tops"][k] - W["bots"][k], E["tops"][k] - E["bots"][k])))
    exf, ext = [], []
    for kw, ke, i, ov in conn:
        hw = d if o["hwva_mode"] == "width" else d * ov
        exf.append([(kw, i, ncb - 1), (ke, i, 0), o["ihc"], d / 2, d / 2, hw, 0.0, d])
        ext.append([(kw, i, ncb - 1), (ke, i, 0), o["ihc"], d / 2, d / 2, hw, 0.0])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="fwest", exgmnameb="feast", nexg=len(exf),
                            exchangedata=exf, auxiliary=["ANGLDEGX", "CDIST"], save_flows=True,
                            filename="fault.gwfgwf",
                            observations={"fault_gwf.obs.csv": [(f"q{n}", "flow-ja-face", n + 1)
                                                                for n in range(len(exf))]})
    kwt = dict(adv_scheme=o["exg_adv"]) if o["exg_adv"] else {}
    flopy.mf6.ModflowGwtgwt(sim, exgtype="GWT6-GWT6", exgmnamea="twest", exgmnameb="teast", nexg=len(ext),
                            exchangedata=ext, auxiliary=["ANGLDEGX"], gwfmodelname1="fwest", gwfmodelname2="feast",
                            save_flows=True, filename="fault.gwtgwt",
                            observations={"fault_gwt.obs.csv": [(f"m{n}", "flow-ja-face", n + 1)
                                                                for n in range(len(ext))]}, **kwt)
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, "\n".join(out[-15:])
    return post(ws, o, conn, E, nrow)


def post(ws, o, conn, E, nrow):
    qo = pd.read_csv(os.path.join(ws, "fault_gwf.obs.csv"))
    q = -qo.iloc[-1, 1:].values.astype(float)           # exchange obs are + into model 1; flip: + = west -> east
    qtot = q.sum()
    ke = np.array([c[1] for c in conn])
    ec = [k for k in range(E["nlay"]) if E["units"][k] == "C"]
    q_into_c = q[np.isin(ke, ec)].sum()
    mo = pd.read_csv(os.path.join(ws, "fault_gwt.obs.csv"))
    t = mo.time.values
    m = -mo.iloc[:, 1:].values.sum(axis=1)               # (ug/L)(m3/d) = mg/d, + = west -> east
    tt = np.concatenate([[0.0], t])
    mass_mg = np.sum(m * np.diff(tt))                    # rates are constant over each time step
    if o["mass_mode"] == "final_rate":
        mass_mg = m[-1] * t[-1]                          # (wrong) final exchange rate x duration
    cf = flopy.utils.HeadFile(os.path.join(ws, "teast.ucn"), text="CONCENTRATION")
    c = cf.get_data(totim=cf.get_times()[-1])
    cw = float(np.mean([c[k, i, j] for (k, i, j) in E["well"]]))
    if o["mass_mode"] == "east_storage":
        # dissolved mass stored in the east block at the end (porosity-weighted)
        ff = flopy.mf6.MFSimulation.load(sim_ws=ws, verbosity_level=0, load_only=["dis", "mst"])
        gwt = ff.get_model("teast")
        por = gwt.mst.porosity.array
        dis = gwt.dis
        vol = (dis.delr.array[None, None, :] * dis.delc.array[None, :, None] *
               (np.vstack([[dis.top.array], dis.botm.array])[:-1] - dis.botm.array))
        mass_mg = float((c * por * vol).sum())
    ans = {
        "tce_supply_well_2025_ugL": round(cw, 2),
        "crossfault_flow_m3d": round(float(qtot), 1),
        "frac_crossfault_into_lower_sand": round(float(q_into_c / qtot), 4),
        "tce_mass_crossed_fault_kg": round(float(mass_mg) * 1e-6, 3),
    }
    ans["_diag"] = {"n_exchanges": len(conn)}
    return ans


if __name__ == "__main__":
    ans = run_case(os.path.join(HERE, "work", "ref"))
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = ["site_features.csv: TCE source concentration labelled 5000 mg/L exceeds TCE solubility "
                     "(~1100 mg/L); treated as 5000 ug/L"]
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)


def post_only(ws, **opts):
    """Re-read the results of an existing run directory (same options as the run) without re-running MF6."""
    o = dict(DEFAULTS)
    o.update(opts)
    hs = pd.read_csv(os.path.join(INP, "hydrostratigraphy.csv"))
    ft = pd.read_csv(os.path.join(INP, "site_features.csv")).set_index("feature")
    d = 25.0 / o["refine"]
    nrow, ncb = int(LY / d), int(XF / d)
    info = {}
    for blk in ("west", "east"):
        u, tops, bots, units = layering(hs, blk)
        info[blk] = dict(tops=tops, bots=bots, units=units, nlay=len(tops), u=u)
    w = ft.loc["supply_well_SW1"]
    i = int((LY - w.y_min_m) // d)
    j = int((w.x_min_m - XF) // d)
    info["east"]["well"] = [(k, i, j) for k in range(info["east"]["nlay"]) if info["east"]["units"][k] == "C"]
    W, E = info["west"], info["east"]
    conn = []
    for i in range(nrow):
        if o["connect"] == "overlap":
            for kw in range(W["nlay"]):
                for ke in range(E["nlay"]):
                    ov = min(W["tops"][kw], E["tops"][ke]) - max(W["bots"][kw], E["bots"][ke])
                    if ov > 1e-9:
                        conn.append((kw, ke, i, ov))
        else:
            for k in range(W["nlay"]):
                conn.append((k, k, i, 0.0))
    return post(ws, o, conn, E, nrow)
