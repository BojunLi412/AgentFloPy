"""XSA01 reference: TBM-shaft depressurization with a daily VFD feedback rule (MF6 API, 6.8.1 libmf6) and a
sedimentation pond excavated through the clay cap on day 31 (TVK).

Runs with raw xmipy so the timing of every API change is explicit.  Trap variants are switched by keywords.
"""
import json, os, shutil
import numpy as np
import pandas as pd
import flopy
from xmipy import XmiWrapper

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA01"))
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
GPM = 192.5            # ft3/d per gpm (1 US gal = 0.13368 ft3; 1440 min/d)

P = dict(nrow=60, ncol=60, cell=50.0, top=100.0, bots=[80.0, 55.0, 0.0],
         kh=[8.0, 0.05, 180.0], kv=[0.8, 0.005, 18.0], sy1=0.15, ss=[1e-5, 2e-4, 4e-6],
         rech_in_yr=3.0, riv_cond=20000.0, riv_rbot=70.0, ghb3_head=99.0, ghb3_cond=2000.0,
         ghb1_head_w=96.0, ghb1_head_e=99.0, ghb1_cond=200.0,
         wells=[(1375.0, 1575.0), (1625.0, 1575.0), (1375.0, 1425.0), (1625.0, 1425.0)],
         pz1=(1475.0, 1525.0),
         pond=[(1975.0, 1525.0), (2025.0, 1525.0), (1975.0, 1475.0), (2025.0, 1475.0)], pond_stage=96.0,
         pond_k=150.0, q0=1000.0, gain=80.0, qmax=4000.0, target1=83.0, target2=74.0, ndays=120, day_pond=31,
         day_deep=61)


REF = dict(refine=1)


def cell_of(x, y):
    cs = P["cell"] / REF["refine"]
    return (int((P["nrow"] * P["cell"] - y) // cs), int(x // cs))


def pond_cells():
    cs = P["cell"] / REF["refine"]
    xs = [x for x, _ in P["pond"]]; ys = [y for _, y in P["pond"]]
    x0, x1 = min(xs) - P["cell"] / 2, max(xs) + P["cell"] / 2
    y0, y1 = min(ys) - P["cell"] / 2, max(ys) + P["cell"] / 2
    out = []
    nr, nc = P["nrow"] * REF["refine"], P["ncol"] * REF["refine"]
    for i in range(nr):
        yc = P["nrow"] * P["cell"] - (i + 0.5) * cs
        for j in range(nc):
            xc = (j + 0.5) * cs
            if x0 < xc < x1 and y0 < yc < y1:
                out.append((i, j))
    return out


def build(ws, tvk_k33=True, pond=True, nstp_scale=1, steady_ic=True, wel_sp3_block=False, refine=1, wel_ts=None):
    REF["refine"] = refine
    rf = refine
    nrow, ncol, cs = P["nrow"] * rf, P["ncol"] * rf, P["cell"] / rf
    if os.path.exists(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="shaft", sim_ws=ws, exe_name="mf6")
    n1 = P["day_pond"] - 1
    n2 = P["ndays"] - n1
    flopy.mf6.ModflowTdis(sim, nper=3, time_units="days",
                          perioddata=[(1.0, 1, 1.0), (float(n1), n1 * nstp_scale, 1.0), (float(n2), n2 * nstp_scale, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-5, outer_maximum=200,
                         inner_dvclose=1e-7, rcloserecord=[1e-2, "strict"], linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=cs, delc=cs,
                            top=P["top"], botm=P["bots"])
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=P["kh"], k33=P["kv"])
    if pond:
        rows = []
        for (i, j) in pond_cells():
            for lay in (0, 1):
                rows.append([(lay, i, j), "K", P["pond_k"]])
                if tvk_k33:
                    rows.append([(lay, i, j), "K33", P["pond_k"]])
        flopy.mf6.ModflowUtltvk(npf, perioddata={2: rows}, filename="gwf.tvk")
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], sy=[P["sy1"], 0.0, 0.0], ss=P["ss"],
                            steady_state={0: True} if steady_ic else None,
                            transient={1: True} if steady_ic else {0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=97.0)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=P["rech_in_yr"] / 12.0 / 365.25)
    # river (west edge, layer 3) with a daily stage time series
    df = pd.read_csv(os.path.join(INP, "river_stage_daily.csv"))
    st = df["stage_ft"].values
    ts = [(float(d), float(st[d])) for d in range(len(st))] + [(float(len(st)), float(st[-1]))]
    riv = flopy.mf6.ModflowGwfriv(gwf, stress_period_data={0: [[(2, i, 0), "stage", P["riv_cond"] / rf, P["riv_rbot"]] for i in range(nrow)]},
                                  pname="RIV")
    riv.ts.initialize(filename="riv_stage.ts", timeseries=ts, time_series_namerecord="stage",
                      interpolation_methodrecord="stepwise")
    ghb = [[(2, i, ncol - 1), P["ghb3_head"], P["ghb3_cond"] / rf] for i in range(nrow)]
    ghb += [[(0, i, 0), P["ghb1_head_w"], P["ghb1_cond"] / rf] for i in range(nrow)]
    ghb += [[(0, i, ncol - 1), P["ghb1_head_e"], P["ghb1_cond"] / rf] for i in range(nrow)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb}, pname="GHB")
    wl = [[(2,) + cell_of(x, y), -P["q0"] / 4.0 * GPM] for (x, y) in P["wells"]]
    spd = {0: [[c[0], 0.0] for c in wl], 1: wl}
    if wel_sp3_block:          # wells listed again in the period block of stress period 3 (day 31)
        spd[2] = wl
    if wel_ts is None:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname="WEL")
    else:   # replay of logged daily rates as a STEPWISE time series (no API)
        wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[c[0], 0.0] for c in wl], 1: [[c[0], "qw"] for c in wl]}, pname="WEL")
        wel.ts.initialize(filename="wel_q.ts", timeseries=wel_ts, time_series_namerecord="qw", interpolation_methodrecord="stepwise")
    if pond:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [], 2: [[(0, i, j), P["pond_stage"]] for (i, j) in pond_cells()]},
                                pname="POND")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)


def run_controlled(ws, var="Q", when="post_prepare_solve", gain_units=GPM, start_day=1, deep_rule="day",
                   nstp_scale=1, verbose=False):
    """Daily feedback rule driven through the MF6 API (raw xmipy).

    var: WEL array written ('Q' correct; 'BOUND' is silently ignored by MF6 6.8.1).
    when: 'post_prepare_solve' (correct: rate for day d written after prepare_solve of day d) or
          'next_day_after_solve' (trap: rate for day d+1 written right after the solve of day d).
    deep_rule: 'day' (correct) or 'one_day_early' (trap).  nstp_scale: MF6 steps per day (decisions stay daily)."""
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory=".")
    mf6.initialize()
    rf = REF["refine"]
    nrow, ncol = P["nrow"] * rf, P["ncol"] * rf
    pz = cell_of(*P["pz1"])
    ipz = 2 * nrow * ncol + pz[0] * ncol + pz[1]
    addr = mf6.get_var_address(var, "GWF", "WEL")
    xaddr = mf6.get_var_address("X", "GWF")
    q = P["q0"]; qn_prev = P["q0"]; hprev = None
    istep = 0                                  # 0 = steady-state step; then nstp_scale steps per day
    log = []
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        mf6.prepare_solve(1)
        day = 0 if istep == 0 else (istep - 1) // nstp_scale + 1
        first_step_of_day = istep == 0 or (istep - 1) % nstp_scale == 0
        if day >= 1 and first_step_of_day and when == "post_prepare_solve":
            if deep_rule == "day":
                target = P["target1"] if day < P["day_deep"] else P["target2"]
            else:
                target = P["target1"] if day < P["day_deep"] - 1 else P["target2"]
            if day >= start_day:
                q = float(np.clip(q + P["gain"] * GPM / gain_units * (hprev - target), 0.0, P["qmax"]))
            v = mf6.get_value_ptr(addr)
            if v.ndim == 2:
                v[:4, 0] = -q / 4.0 * GPM
            else:
                v[:4] = -q / 4.0 * GPM
        for k in range(200):
            if mf6.solve(1):
                break
        else:
            raise RuntimeError("no convergence at step %d" % istep)
        mf6.finalize_solve(1)
        last_step_of_day = istep == 0 or (istep - 1) % nstp_scale == nstp_scale - 1
        if last_step_of_day:
            hprev = float(mf6.get_value_ptr(xaddr)[ipz])
            applied = -float(np.sum(mf6.get_value_ptr(addr).ravel()[:4])) / GPM if var == "Q" else q
            if day >= 1:
                log.append((day, applied, hprev))
            if when == "next_day_after_solve":
                target = P["target1"] if day + 1 < P["day_deep"] else P["target2"]
                qn = float(np.clip(qn_prev + P["gain"] * (hprev - target), 0.0, P["qmax"]))
                qn_prev = qn
                mf6.get_value_ptr(addr).ravel()[:4] = -qn / 4.0 * GPM
        mf6.finalize_time_step()
        istep += 1
    mf6.finalize()
    os.chdir(cwd)
    return log


def results(ws, log):
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    times = np.array(cbc.get_times())
    wel = np.array([-float(r["q"].sum()) for r in cbc.get_data(text="WEL")]) / GPM      # gpm actually pumped
    pond = cbc.get_data(text="CHD")
    pondq = np.array([float(r["q"].sum()) for r in pond]) / GPM if len(pond) else np.zeros(1)
    dt = np.diff(np.concatenate([[0.0], times]))
    tr = times > 1.0 + 1e-9
    vol_mgal = float(np.sum(wel[tr] * dt[tr] * 1440.0) / 1e6)
    day_of = np.ceil(times - 1.0 - 1e-9).astype(int)          # pumping day of each step (0 = steady)
    hds = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    pz = cell_of(*P["pz1"])
    hts = hds.get_ts((2, pz[0], pz[1]))
    th, h = hts[:, 0], hts[:, 1]
    endday = np.isclose(th, np.round(th)) & (th > 1.0 + 1e-9)          # heads at the end of each pumping day
    hd = {int(round(t)) - 1: v for t, v in zip(th[endday], h[endday])}
    hmax = max(v for d, v in hd.items() if P["day_pond"] <= d < P["day_deep"])
    q61 = float(wel[(day_of == P["day_deep"])].mean())
    return dict(total_pumped_mgal=vol_mgal, q_day61_gpm=q61, q_day120_gpm=float(wel[-1]),
                max_h_pz1_days31_60_ft=float(hmax), pond_seepage_day120_gpm=float(pondq[-1]))


def compute_answer(ws, build_kw=None, run_kw=None):
    build_kw = dict(build_kw or {}); run_kw = dict(run_kw or {})
    if "nstp_scale" in build_kw:
        run_kw["nstp_scale"] = build_kw["nstp_scale"]
    build(ws, **build_kw)
    log = run_controlled(ws, **run_kw)
    return results(ws, log), log


if __name__ == "__main__":
    ans, log = compute_answer(os.path.join(HERE, "run"))
    print(json.dumps(ans, indent=1))
    for d, q, h in log[::10] + [log[-1]]:
        print(d, round(q, 1), round(h, 3))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
