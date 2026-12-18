"""MSC01 reference: alluvial valley, stream (SFR), three wells; average year, 3-year drought, drought + emergency pumping.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Writes answer.json next to this file. `run(**variant)` is reused by traps/run_traps.py and verify.py.
"""
from __future__ import annotations
import json, shutil, sys, tempfile, time
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LS = 86.4            # 1 L/s in m3/d
YEAR = 365.0
RHK = 0.30          # streambed K, m/d
GHBC = 30.0         # GHB conductance per 200 m of valley width, m2/d


def build(ws, scenario, refine=1, nstp=24, ls=LS, confined_l1=False, steady_drought=False,
          time_conv=86400.0, tight=True, drop_p1=False, k33_default=False, newton=False):
    """scenario: 'base' (steady only), 'drought', 'emergency'."""
    nlay, nrow, ncol = 2, 30 * refine, 20 * refine
    d = 200.0 / refine
    top, botm = 60.0, [30.0, 5.0]
    assert abs(nrow * d - 6000.0) < 1e-9 and abs(ncol * d - 4000.0) < 1e-9
    sim = flopy.mf6.MFSimulation(sim_name="msc01", sim_ws=str(ws), exe_name=MF6)
    if scenario == "base":
        perioddata = [(1.0, 1, 1.0)]
    else:
        perioddata = [(1.0, 1, 1.0)] + [(YEAR, nstp, 1.0)] * 2
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=len(perioddata), perioddata=perioddata)
    if tight:
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-4, "strict"],
                             outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    else:
        flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions=("NEWTON" if newton else None))
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    # K: channel belt = columns 8-13 (1-based) of the 200 m grid -> x from 1400 to 2600 m
    xc = (np.arange(ncol) + 0.5) * d
    belt = (xc > 1400.0) & (xc < 2600.0)
    assert belt.sum() == 6 * refine
    k1 = np.where(belt, 60.0, 10.0)[None, :].repeat(nrow, 0)
    k = np.stack([k1, np.full((nrow, ncol), 4.0)])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[0, 0] if confined_l1 else [1, 0], k=k, k33=(k if k33_default else k / 10.0), save_specific_discharge=False)
    flopy.mf6.ModflowGwfic(gwf, strt=46.0)
    if scenario != "base":
        if steady_drought:
            flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=1e-5, sy=0.20, steady_state={0: True})
        else:
            flopy.mf6.ModflowGwfsto(gwf, iconvert=[0, 0] if confined_l1 else [1, 0], ss=1e-5, sy=0.20,
                                    steady_state={0: True}, transient={1: True})
    # recharge
    r_avg = 180.0 / 1000.0 / YEAR
    r_dry = 63.0 / 1000.0 / YEAR
    rch = {0: r_avg}
    if scenario != "base":
        rch[1] = r_dry
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    # underflow: GHB in every cell of the south row of layer 2, head 38 m, 150 m2/d per 200 m of valley width
    ghb = [[(1, nrow - 1, j), 38.0, GHBC / refine] for j in range(ncol)]
    assert abs(sum(g[2] for g in ghb) - 20 * GHBC) < 1e-9
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    # wells, layer 2: (row, col) 1-based on the 200 m grid -> coordinates of the cell centres
    wells_rc = {"P1": (8, 13), "P2": (16, 4), "P3": (23, 17)}

    def cell(rc):
        r, c = rc
        x, y = (c - 0.5) * 200.0, (r - 0.5) * 200.0       # y from the north edge
        return int(y // d), int(x // d)
    q0 = 12.0 * ls
    q1 = 25.0 * ls
    wel = {0: [[(1, *cell(rc)), -q0] for rc in wells_rc.values()]}
    if scenario == "emergency":
        wel[2] = [[(1, *cell(rc)), -(q0 if nm == "P1" else q1)] for nm, rc in wells_rc.items() if not (drop_p1 and nm == "P1")]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    # stream: column 10, rows 1-30, layer 1; reach length = cell size
    jst = int(((10 - 0.5) * 200.0) // d)
    nreach = nrow
    pk, cn = [], []
    for i in range(nreach):
        ymid = (i + 0.5) * d
        rtp = 48.0 - 0.001 * ymid            # 47.9 m at the centre of the first 200 m reach, slope 0.001
        pk.append([i, (0, i, jst), d, 6.0, 0.001, rtp, 0.5, RHK, 0.035, (1 if i in (0, nreach - 1) else 2), 1.0, 0])
        c = [i]
        if i > 0:
            c.append(i - 1)
        if i < nreach - 1:
            c.append(-(i + 1))
        cn.append(c)
    assert abs(sum(p[2] for p in pk) - 6000.0) < 1e-9
    if refine == 1:
        assert abs(pk[0][5] - 47.9) < 1e-9 and abs(pk[-1][5] - 42.1) < 1e-9
    inflow = {0: [[0, "inflow", 250.0 * ls]]}
    if scenario != "base":
        inflow[1] = [[0, "inflow", 90.0 * ls]]
    kw = {}
    if time_conv is not None:
        kw["time_conversion"] = time_conv
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=nreach, packagedata=pk, connectiondata=cn, perioddata=inflow,
                            budget_filerecord="gwf.sfr.bud", save_flows=True, length_conversion=1.0, **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    return sim, gwf, dict(obs=(0, *cell((12, 15))), nreach=nreach)


def results(ws, info):
    ws = Path(ws)
    hds = flopy.utils.HeadFile(ws / "gwf.hds")
    bud = flopy.utils.CellBudgetFile(ws / "gwf.sfr.bud", precision="double")
    t = bud.get_times()[-1]
    ext = bud.get_data(text="EXT-OUTFLOW", totim=t)[0]
    gwfq = bud.get_data(text="GWF", totim=t)[0]
    outflow = -ext["q"].sum() / LS                 # leaves the last reach
    gain = gwfq["q"].sum() / LS                    # SFR budget: q > 0 is groundwater entering the reach
    head = hds.get_data(totim=hds.get_times()[-1])[info["obs"]]
    lst = (ws / "gwf.lst").read_text()
    pd = [float(x.split()[-1]) for x in lst.splitlines() if "PERCENT DISCREPANCY" in x]
    hall = hds.get_alldata()
    cbc = flopy.utils.CellBudgetFile(ws / "gwf.cbc", precision="double")
    tt = cbc.get_times()[-1]
    terms = {}
    for txt in ("RCHA", "WEL", "GHB", "SFR", "STO-SS", "STO-SY"):
        try:
            q = cbc.get_data(text=txt, totim=tt)[0]
            terms[txt] = float(np.sum(q["q"] if q.dtype.names else q)) / LS
        except Exception:
            pass
    for f in (hds, bud, cbc):
        f.close()
    return dict(outflow=outflow, gain=gain, head=head, maxdisc=max(abs(p) for p in pd), hmax=float(hall[hall < 1e20].max()),
                hmin_l1=float(hall[:, 0].min()), budget_Ls=terms)


def run_scn(scenario, keep=False, **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"msc01_{scenario}_", dir=str(HERE)))
    try:
        sim, gwf, info = build(ws, scenario, **kw)
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        if not ok:
            raise RuntimeError("MF6 failed: " + scenario)
        return results(ws, info)
    finally:
        if not keep:
            shutil.rmtree(ws, ignore_errors=True)


def run(**kw):
    b = run_scn("base", **kw)
    d = run_scn("drought", **kw)
    e = run_scn("emergency", **kw)
    ans = {
        "outflow_base_Ls": b["outflow"],
        "gain_change_drought_Ls": d["gain"] - b["gain"],
        "depletion_emergency_Ls": d["outflow"] - e["outflow"],
        "drawdown_obs_m": b["head"] - e["head"],
    }
    extra = dict(base=b, drought=d, emergency=e)
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    print(json.dumps(extra, indent=1))
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: round(v, 4) for k, v in ans.items()}, indent=1))
