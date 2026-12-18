"""HPK02 reference: maximum constant irrigation-season pumping rate of a MAW well near Willow Creek (SFR)
such that (a) the well-bore water level on day 120 stays >= pump intake + 1 m and (b) streamflow depletion at
the downstream gauge on day 120 does not exceed 40 L/s.  Answers: max rate and depletion at that rate."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, LY = 3000.0, 3000.0
TOP, MID, BOT = 32.0, 15.0, 0.0
KH, KV, SY, SS = 30.0, 3.0, 0.20, 2.0e-5
HE = 29.0                               # fixed head along east edge
XC = 600.0                              # creek line
RTPN, SLOPE = 27.0, 0.001               # streambed top at north edge, slope (N->S)
WID, RBTH, RHK, MAN = 8.0, 1.0, 0.5, 0.04
QIN = 150.0 * 86.4
XW, YW = 950.0, 1500.0                  # well (y from south edge)
RW = 16.0 * 0.0254 / 2
SKIN_T, KSKIN = 0.04, 2.0
INTAKE = 9.0
LEVEL_MIN = INTAKE + 1.0
DEPL_MAX = 40.0                         # L/s
TS = 120.0


def axis(L, dmin, xfine, growth, dmax=50.0, halfw=60.0):
    """non-uniform 1-D spacing with uniform dmin within +/-halfw of xfine"""
    edges = [xfine - halfw, xfine + halfw]
    e = [xfine - halfw + i * dmin for i in range(int(round(2 * halfw / dmin)) + 1)]
    left, d = [], dmin
    x = e[0]
    while x > 0:
        d = min(d * growth, dmax); x -= d; left.append(max(x, 0.0))
    right, d = [], dmin
    x = e[-1]
    while x < L:
        d = min(d * growth, dmax); x += d; right.append(min(x, L))
    pts = sorted(set([round(v, 6) for v in left + e + right]))
    pts = np.array(pts)
    # merge slivers
    keep = [pts[0]]
    for p in pts[1:]:
        if p - keep[-1] > 0.3 * dmin:
            keep.append(p)
    keep[-1] = L
    return np.diff(np.array(keep))


def run(ws, q_Ls, trap=None, dmin=5.0, growth=1.2, dmax=50.0, nstp=30, tsmult=1.1, nsub=1, baseline=None):
    """q_Ls: pumping rate (L/s). Returns dict with well level, cell head, gauge flow (L/s)."""
    delr = axis(LX, dmin, XW, growth, dmax)
    delc_s = axis(LY, dmin, YW, growth, dmax)      # from south
    delc = delc_s[::-1]                              # row 0 = north
    xe = np.concatenate([[0], np.cumsum(delr)]); xc = 0.5 * (xe[1:] + xe[:-1])
    ye = LY - np.concatenate([[0], np.cumsum(delc)]); yc = 0.5 * (ye[1:] + ye[:-1])
    nrow, ncol = len(delc), len(delr)
    jc = int(np.argmin(abs(xc - XC)))
    iw, jw = int(np.argmin(abs(yc - YW))), int(np.argmin(abs(xc - XW)))
    if trap == "one_layer":
        bots = [BOT]; laytype = [1]
    else:
        e1 = [MID]; e2 = np.linspace(MID, BOT, nsub + 1)[1:]
        bots = list(e1) + list(e2); laytype = [1] + [0] * nsub
    nlay = len(bots)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=[(1.0, 1, 1.0), (TS, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-5, inner_dvclose=1e-7, outer_maximum=300,
                         linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="wc", save_flows=True, newtonoptions="under_relaxation")
    flopy.mf6.ModflowGwfdis(g, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=bots)
    flopy.mf6.ModflowGwfnpf(g, icelltype=laytype, k=KH, k33=KV)
    iconv = [0] * nlay if trap == "iconvert0" else laytype
    flopy.mf6.ModflowGwfsto(g, iconvert=iconv, sy=SY, ss=SS, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(g, strt=27.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[((k, i, ncol - 1), HE) for k in range(nlay) for i in range(nrow)])
    pd, cd = [], []
    ytop = LY
    for r in range(nrow):
        rtp = RTPN - SLOPE * (LY - yc[r])
        pd.append((r, (0, r, jc), delc[r], WID, SLOPE, rtp, RBTH, RHK, MAN, 1 if r in (0, nrow - 1) else 2, 1.0, 0))
        c = [r]
        if r > 0: c.append(r - 1)
        if r < nrow - 1: c.append(-(r + 1))
        cd.append(c)
    flopy.mf6.ModflowGwfsfr(g, pname="sfr", save_flows=True, nreaches=nrow, packagedata=pd, connectiondata=cd,
                            perioddata={0: [(0, "INFLOW", QIN)]}, time_conversion=86400.0,
                            budget_filerecord="wc.sfr.cbc")
    rw = RW; rs = RW + SKIN_T
    condeqn = {"thiem": "THIEM", "skin_only": "SKIN"}.get(trap, "CUMULATIVE")
    if trap == "one_layer":
        conn = [(0, 0, (0, iw, jw), MID, BOT, KSKIN, rs)]
    else:
        conn = [(0, i, (1 + i, iw, jw), 0, 0, KSKIN, rs) for i in range(nsub)]
    flopy.mf6.ModflowGwfmaw(g, save_flows=True, head_filerecord="wc.maw.hds", budget_filerecord="wc.maw.cbc",
                            packagedata=[(0, rw, BOT, 27.0, condeqn, len(conn))], connectiondata=conn,
                            perioddata={0: [(0, "RATE", 0.0)], 1: [(0, "RATE", -q_Ls * 86.4)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="wc.hds", budget_filerecord="wc.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    hf = flopy.utils.HeadFile(os.path.join(ws, "wc.maw.hds"), text="HEAD")
    hw = float(hf.get_data(totim=hf.get_times()[-1]).ravel()[0])
    h = flopy.utils.HeadFile(os.path.join(ws, "wc.hds"))
    hc = float(h.get_data(totim=h.get_times()[-1])[conn[0][2]])
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "wc.sfr.cbc"))
    ext = cb.get_data(text="EXT-OUTFLOW", totim=cb.get_times()[-1])[0]
    qg = -float(np.asarray(ext["q"])[-1]) / 86.4
    gwf = cb.get_data(text="GWF", totim=cb.get_times()[-1])[0]
    return {"well_level": hw, "cell_head": hc, "gauge_Ls": qg, "sfr_gwf_Ls": float(np.sum(gwf["q"])) / 86.4,
            "ncell": nlay * nrow * ncol}


def evaluate(ws, q, trap=None, base=None, **kw):
    r = run(os.path.join(ws, f"q{q:.4f}"), q, trap=trap, **kw)
    lev = r["cell_head"] if trap == "cell_head" else r["well_level"]
    if trap == "depletion_exchange":
        depl = -r["sfr_gwf_Ls"]          # wrong: net aquifer->stream exchange of the pumped run
    else:
        depl = base - r["gauge_Ls"]
    return lev, depl, r


def optimise(ws, trap=None, **kw):
    """bisection on the rate for the binding constraint"""
    base = run(os.path.join(ws, "baseline"), 0.0, trap=None if trap in ("cell_head", "depletion_exchange", "thiem", "skin_only") else trap, **kw)["gauge_Ls"]
    def ok(q):
        try:
            lev, depl, _ = evaluate(ws, q, trap, base, **kw)
        except AssertionError:          # well/aquifer dries out -> infeasible rate
            return False, float("nan"), float("nan")
        return lev >= LEVEL_MIN and depl <= DEPL_MAX, lev, depl
    lo, hi = 1.0, 120.0
    assert ok(lo)[0]
    while ok(hi)[0]:
        hi *= 1.5
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if ok(mid)[0]:
            lo = mid
        else:
            hi = mid
        if hi - lo < 0.02:
            break
    q = lo
    _, lev, depl = ok(q)
    return {"max_rate_L_per_s": q, "depletion_at_max_rate_L_per_s": depl, "_well_level": lev, "_baseline_gauge": base}


if __name__ == "__main__":
    d = os.path.dirname(os.path.abspath(__file__))
    ans = optimise(os.path.join(d, "run"))
    # depletion at the optimum re-evaluated on a converged grid (5 m cells everywhere; see conv_study.py)
    b = run(os.path.join(d, "run_fine", "base"), 0.0, dmax=5.0)["gauge_Ls"]
    r = run(os.path.join(d, "run_fine", "q"), round(ans["max_rate_L_per_s"], 1), dmax=5.0)
    ans["depletion_at_max_rate_L_per_s"] = b - r["gauge_Ls"]
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(d, "answer.json"), "w"), indent=1)
