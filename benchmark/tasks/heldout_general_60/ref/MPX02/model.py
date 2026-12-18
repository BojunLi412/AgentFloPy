"""MPX02 reference: locally refined child model inside a regional parent (GWF-GWF exchange, LGR-style).

Parent 400 m cells, child 50 m cells (8:1) around a supply well and a river reach. Steady confined flow.
Graded: drawdown at the monitoring well (pumping vs no pumping) and stream depletion fraction.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

LX, LY = 6000.0, 4000.0
TOP, BOT = 26.0, -14.0          # river (stage 29, bottom 27) sits on top of the confined aquifer
K_WEST, K_EAST = 25.0, 1.0e-4 * 86400.0   # m/d ; east zone given as 1.0e-4 m/s
X_KZONE = 3600.0                           # K zone boundary (x)
H_WEST = 34.0
RCH = 0.3e-3                               # 0.3 mm/d
XRIV = 3125.0
STAGE, RBOT = 29.0, 27.0
CRIV_PER_M = 0.5 * 8.0 / 1.0               # Kbed 0.5 m/d * width 8 m / thickness 1 m = 4 m2/d per m
CHILD = (2400.0, 4000.0, 1200.0, 2800.0)   # x0, x1, y0, y1
XW, YW = 3525.0, 1975.0
QW = 25.0e-3 * 86400.0                     # 25 L/s
XM, YM = 2625.0, 1975.0


def kfield(xc):
    return np.where(xc < X_KZONE, K_WEST, K_EAST)


def build_run(ws, pump=True, dp=400.0, ref=8, overlap=False, hwva_parent=False, riv_cond_parent=False, xt3d=False):
    dc = dp / ref
    ncp, nrp = int(LX / dp), int(LY / dp)
    x0, x1, y0, y1 = CHILD
    ncc, nrc = int((x1 - x0) / dc), int((y1 - y0) / dc)
    sim = flopy.mf6.MFSimulation(sim_name="mpx02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10,
                               inner_maximum=1000, linear_acceleration="bicgstab")
    # ---------------- parent ----------------
    par = flopy.mf6.ModflowGwf(sim, modelname="parent", save_flows=True)
    xcp = (np.arange(ncp) + 0.5) * dp
    ycp = LY - (np.arange(nrp) + 0.5) * dp
    Xp, Yp = np.meshgrid(xcp, ycp)
    inside = (Xp > x0) & (Xp < x1) & (Yp > y0) & (Yp < y1)
    idom = np.ones((nrp, ncp), int)
    if not overlap:
        idom[inside] = 0
    flopy.mf6.ModflowGwfdis(par, nlay=1, nrow=nrp, ncol=ncp, delr=dp, delc=dp, top=TOP, botm=BOT, idomain=idom)
    flopy.mf6.ModflowGwfnpf(par, icelltype=0, k=kfield(Xp))
    flopy.mf6.ModflowGwfic(par, strt=30.0)
    flopy.mf6.ModflowGwfrcha(par, recharge=RCH)
    flopy.mf6.ModflowGwfchd(par, stress_period_data=[[(0, i, 0), H_WEST] for i in range(nrp)])
    jr = int(XRIV // dp)
    rivp = [[(0, i, jr), STAGE, CRIV_PER_M * dp, RBOT] for i in range(nrp) if idom[i, jr] == 1]
    flopy.mf6.ModflowGwfriv(par, stress_period_data=rivp, pname="riv")
    flopy.mf6.ModflowGwfoc(par, head_filerecord="parent.hds", budget_filerecord="parent.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---------------- child ----------------
    chi = flopy.mf6.ModflowGwf(sim, modelname="child", save_flows=True)
    xcc = x0 + (np.arange(ncc) + 0.5) * dc
    ycc = y1 - (np.arange(nrc) + 0.5) * dc
    Xc, Yc = np.meshgrid(xcc, ycc)
    flopy.mf6.ModflowGwfdis(chi, nlay=1, nrow=nrc, ncol=ncc, delr=dc, delc=dc, top=TOP, botm=BOT,
                            xorigin=x0, yorigin=y0)
    flopy.mf6.ModflowGwfnpf(chi, icelltype=0, k=kfield(Xc))
    flopy.mf6.ModflowGwfic(chi, strt=30.0)
    flopy.mf6.ModflowGwfrcha(chi, recharge=RCH)
    jrc = int((XRIV - x0) // dc)
    cchild = CRIV_PER_M * (dp if riv_cond_parent else dc)
    flopy.mf6.ModflowGwfriv(chi, stress_period_data=[[(0, i, jrc), STAGE, cchild, RBOT] for i in range(nrc)], pname="riv")
    if pump:
        iw, jw = int((y1 - YW) // dc), int((XW - x0) // dc)
        flopy.mf6.ModflowGwfwel(chi, stress_period_data=[[(0, iw, jw), -QW]])
    flopy.mf6.ModflowGwfoc(chi, head_filerecord="child.hds", budget_filerecord="child.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---------------- exchange ----------------
    exd = []
    ip0, ip1 = int((LY - y1) // dp), int((LY - y0) // dp) - 1   # parent rows of the child window
    jp0, jp1 = int(x0 // dp), int(x1 // dp) - 1
    hw = dp if hwva_parent else dc
    def cd(xp, yp, xq, yq):
        return float(np.hypot(xp - xq, yp - yq))
    for k in range(ncc):                       # north and south edges
        jp = jp0 + k // ref
        xpk, xck = (jp + 0.5) * dp, x0 + (k + 0.5) * dc
        exd.append([(0, ip0 - 1, jp), (0, 0, k), 1, dp / 2, dc / 2, hw, 270.0,
                    cd(xpk, y1 + dp / 2, xck, y1 - dc / 2)])
        exd.append([(0, ip1 + 1, jp), (0, nrc - 1, k), 1, dp / 2, dc / 2, hw, 90.0,
                    cd(xpk, y0 - dp / 2, xck, y0 + dc / 2)])
    for k in range(nrc):                       # west and east edges
        ip = ip0 + k // ref
        ypk, yck = LY - (ip + 0.5) * dp, y1 - (k + 0.5) * dc
        exd.append([(0, ip, jp0 - 1), (0, k, 0), 1, dp / 2, dc / 2, hw, 0.0,
                    cd(x0 - dp / 2, ypk, x0 + dc / 2, yck)])
        exd.append([(0, ip, jp1 + 1), (0, k, ncc - 1), 1, dp / 2, dc / 2, hw, 180.0,
                    cd(x1 + dp / 2, ypk, x1 - dc / 2, yck)])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="parent", exgmnameb="child",
                            auxiliary=["ANGLDEGX", "CDIST"], xt3d=xt3d,
                            nexg=len(exd), exchangedata=exd)
    sim.register_ims_package(ims, ["parent", "child"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hc = flopy.utils.HeadFile(os.path.join(ws, "child.hds")).get_data()[0]
    im, jm = int((y1 - YM) // dc), int((XM - x0) // dc)
    riv = 0.0
    for m in ("parent", "child"):
        cb = flopy.utils.CellBudgetFile(os.path.join(ws, f"{m}.cbc"))
        riv += sum(r["q"].sum() for r in cb.get_data(text="RIV"))   # + = river -> aquifer
    return {"h_mon": float(hc[im, jm]), "riv_net_to_aquifer": float(riv)}


def solve(tag, **kw):
    a = build_run(os.path.join(WORK, tag + "_nopump"), pump=False, **kw)
    b = build_run(os.path.join(WORK, tag + "_pump"), pump=True, **kw)
    return {"drawdown_monitoring_well_m": a["h_mon"] - b["h_mon"],
            "stream_depletion_fraction": (b["riv_net_to_aquifer"] - a["riv_net_to_aquifer"]) / QW,
            "h_mon_pump": b["h_mon"], "riv_nopump": a["riv_net_to_aquifer"], "riv_pump": b["riv_net_to_aquifer"]}


def single_fine(ws, d=50.0, pump=True):
    """Alternative formulation: one uniform 50 m model of the whole domain (no exchange)."""
    nc, nr = int(LX / d), int(LY / d)
    sim = flopy.mf6.MFSimulation(sim_name="fine", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10, inner_maximum=2000,
                         linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="fine", save_flows=True)
    xc = (np.arange(nc) + 0.5) * d; yc = LY - (np.arange(nr) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nr, ncol=nc, delr=d, delc=d, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=kfield(X))
    flopy.mf6.ModflowGwfic(g, strt=30.0)
    flopy.mf6.ModflowGwfrcha(g, recharge=RCH)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), H_WEST] for i in range(nr)])
    jr = int(XRIV // d)
    flopy.mf6.ModflowGwfriv(g, stress_period_data=[[(0, i, jr), STAGE, CRIV_PER_M * d, RBOT] for i in range(nr)])
    if pump:
        flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, int((LY - YW) // d), int(XW // d)), -QW]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="fine.hds", budget_filerecord="fine.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True); sim.run_simulation(silent=True)
    h = flopy.utils.HeadFile(os.path.join(ws, "fine.hds")).get_data()[0]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "fine.cbc"))
    return float(h[int((LY - YM) // d), int(XM // d)]), float(cb.get_data(text="RIV")[0]["q"].sum())


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": solve("primary")}
        ha, ra = single_fine(os.path.join(WORK, "fine_nopump"), pump=False)
        hb, rb = single_fine(os.path.join(WORK, "fine_pump"), pump=True)
        out["single_uniform_50m"] = {"drawdown_monitoring_well_m": ha - hb, "stream_depletion_fraction": (rb - ra) / QW}
        out["parent200_child25"] = solve("p200c25", dp=200.0, ref=8)
        out["exchange_xt3d"] = solve("xt3d", xt3d=True)
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("parent_cells_under_child_active", solve("t_overlap", overlap=True))
        trap_out("exchange_hwva_parent_width", solve("t_hwva", hwva_parent=True))
        trap_out("riv_cond_not_scaled_to_child_length", solve("t_riv", riv_cond_parent=True))
    else:
        r = solve("primary")
        print(r)
        json.dump({k: r[k] for k in ("drawdown_monitoring_well_m", "stream_depletion_fraction")},
                  open(os.path.join(HERE, "answer.json"), "w"), indent=1)
