"""XSA03 reference: spring-flow protection plan with a weekly curtailment rule for a three-well field
(MF6 API, 6.8.1 libmf6, raw xmipy).  Planned monthly volumes come from a CSV that contains one record keyed
in US gallons.  Trap variants are switched by keywords."""
import json, os, shutil, datetime as dt
import numpy as np
import pandas as pd
import flopy
from xmipy import XmiWrapper

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA03"))
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
ACFT = 43560.0
GAL_PER_ACFT = 325851.43
GPM = 192.5
P = dict(nrow=32, ncol=42, cell=500.0, top=900.0, bots=[820.0, 600.0], kh=[20.0, 120.0], kv=[2.0, 12.0],
         sy=0.06, ss=[1e-5, 2e-6],
         rch_in_month=[1.0, 1.1, 1.2, 0.9, 0.5, 0.2, 0.05, 0.05, 0.1, 0.3, 0.7, 0.9], rch_ic_in_yr=9.0,
         ghbw_l1=(880.0, 500.0), ghbw_l2=(869.0, 4000.0), ghbe_l2=(835.0, 1000.0),
         spring_box=(12000.0, 13500.0, 7500.0, 9000.0), spring_elev=849.0, spring_leak=0.05,
         wells={"PW-1": (9750.0, 6250.0), "PW-2": (10750.0, 9750.0), "PW-3": (14250.0, 7750.0)},
         ic_gpm={"PW-1": 520.0, "PW-2": 700.0, "PW-3": 400.0},
         s_full=2.0, s_min=1.4, f_min=0.6, ndays=365)
DAYS = [dt.date(2025, 1, 1) + dt.timedelta(days=i) for i in range(365)]
MLEN = [(dt.date(2025 + (m == 12), m % 12 + 1, 1) - dt.date(2025, m, 1)).days for m in range(1, 13)]
GRID = dict(refine=1)


def cs():
    return P["cell"] / GRID["refine"]


def cell_of(x, y):
    return (int((P["nrow"] * P["cell"] - y) // cs()), int(x // cs()))


def spring_cells():
    x0, x1, y0, y1 = P["spring_box"]
    out = []
    n = GRID["refine"]
    for i in range(P["nrow"] * n):
        yc = P["nrow"] * P["cell"] - (i + 0.5) * cs()
        for j in range(P["ncol"] * n):
            xc = (j + 0.5) * cs()
            if x0 < xc < x1 and y0 < yc < y1:
                out.append((i, j))
    return out


def factor_of(s):
    """Weekly curtailment factor: 1 at S >= 2.0 cfs, 0.6 at S <= 1.4 cfs, linear in between."""
    f = 1.0 - (1.0 - P["f_min"]) * (P["s_full"] - s) / (P["s_full"] - P["s_min"])
    return float(min(1.0, max(P["f_min"], f)))


def planned(fix=True):
    df = pd.read_csv(os.path.join(INP, "planned_monthly_2025.csv"))
    v = df["planned_acft"].astype(float).to_numpy().copy()
    if fix:
        bad = v > 10000.0                       # record keyed in US gallons
        v[bad] = v[bad] / GAL_PER_ACFT
    df["acft"] = v
    rates = {}                                   # well -> daily planned rate (ft3/d)
    for w in P["wells"]:
        r = np.zeros(365)
        for i, d in enumerate(DAYS):
            vol = float(df[(df.month == f"{d.year}-{d.month:02d}") & (df.well_id == w)]["acft"].iloc[0])
            r[i] = vol * ACFT / MLEN[d.month - 1]
        rates[w] = r
    return rates, float(df["acft"].sum())


def build(ws, wel_mode="api", rates=None, nstp_scale=1, refine=1):
    """wel_mode: 'api' (reference; the API sets Q every day), 'ts' (planned rates as a STEPWISE WEL time series),
    'monthly_blocks' (planned rates as one WEL period block per month)."""
    GRID["refine"] = refine
    if os.path.exists(ws):
        shutil.rmtree(ws)
    nrow, ncol = P["nrow"] * refine, P["ncol"] * refine
    sim = flopy.mf6.MFSimulation(sim_name="springs", sim_ws=ws, exe_name="mf6")
    pdata = [(1.0, 1, 1.0)] + [(float(n), n * nstp_scale, 1.0) for n in MLEN]
    flopy.mf6.ModflowTdis(sim, nper=13, time_units="days", perioddata=pdata)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-5, outer_maximum=100, inner_dvclose=1e-7,
                         rcloserecord=[1e-1, "strict"], linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="aq", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=cs(), delc=cs(), top=P["top"], botm=P["bots"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=P["kh"], k33=P["kv"])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], sy=[P["sy"], 0.0], ss=P["ss"], steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=870.0)
    rch = {0: P["rch_ic_in_yr"] / 12.0 / 365.25}
    for m in range(12):
        rch[m + 1] = P["rch_in_month"][m] / 12.0 / MLEN[m]
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    f = 1.0 / refine
    ghb = [[(0, i, 0), P["ghbw_l1"][0], P["ghbw_l1"][1] * f] for i in range(nrow)] \
        + [[(1, i, 0), P["ghbw_l2"][0], P["ghbw_l2"][1] * f] for i in range(nrow)] \
        + [[(1, i, ncol - 1), P["ghbe_l2"][0], P["ghbe_l2"][1] * f] for i in range(nrow)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb}, pname="GHB")
    sc = spring_cells()
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: [[(1, i, j), P["spring_elev"], P["spring_leak"] * cs() ** 2] for i, j in sc]},
                            pname="SPRING")
    cells = {w: (1,) + cell_of(*xy) for w, xy in P["wells"].items()}
    ic = [[cells[w], -P["ic_gpm"][w] * GPM] for w in P["wells"]]
    if wel_mode == "api":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: ic, 1: [[cells[w], -rates[w][0]] for w in P["wells"]]}, pname="WEL")
    elif wel_mode == "monthly_blocks":
        spd = {0: ic}
        for m in range(12):
            d0 = sum(MLEN[:m])
            spd[m + 1] = [[cells[w], -rates[w][d0]] for w in P["wells"]]
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname="WEL")
    elif wel_mode == "ts":
        wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: ic, 1: [[cells[w], f"q{k}"] for k, w in enumerate(P["wells"])]},
                                      pname="WEL")
        names = list(P["wells"])
        times = [0.0] + [1.0 + i for i in range(365)] + [366.0]
        data = []
        for t in times:
            i = min(max(int(t) - 1, 0), 364)
            data.append((t,) + tuple(-(rates[w][i] if t >= 1.0 else P["ic_gpm"][w] * GPM) for w in names))
        wel.ts.initialize(filename="wel.ts", timeseries=data, time_series_namerecord=["q0", "q1", "q2"],
                          interpolation_methodrecord=["stepwise"] * 3)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="aq.cbc", head_filerecord="aq.hds", saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    return len(sc)


def run_plan(ws, rates, var="Q", mode="set_daily", eval_rule="calendar", spring_sign=1.0, spring_units="cfs",
             nstp_scale=1):
    """mode: 'set_daily' (reference: Q = planned(d) x factor written every day after prepare_solve)
             'scale_on_mondays' (trap: the Q currently in MF6 multiplied by the new factor only on Mondays)
    eval_rule: 'calendar' (Mondays from 6 Jan) or 'current_time' (trap: weekday taken from get_current_time(),
             which is the END of the step being solved)."""
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory=".")
    mf6.initialize()
    addr = mf6.get_var_address(var, "AQ", "WEL")
    saddr = mf6.get_var_address("SIMVALS", "AQ", "SPRING")
    names = list(P["wells"])
    factor = 1.0; k = 0; spring_eod = None
    log = []
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        mf6.prepare_solve(1)
        tend = mf6.get_current_time()
        day = 0 if k == 0 else (k - 1) // nstp_scale + 1           # 1 = 1 Jan 2025
        first = k >= 1 and (k - 1) % nstp_scale == 0
        if first:
            if eval_rule == "calendar":
                dd = day
            else:   # trap: model time at the end of the step (= day + 1) used as if it were the start of the day
                dd = int(round(tend))
            is_monday = 6 <= dd <= 365 and DAYS[dd - 1].weekday() == 0
            if is_monday:
                newf = factor_of(spring_eod)
            v = mf6.get_value_ptr(addr)
            flat = v.ravel() if v.ndim == 1 else v[:, 0]
            if mode == "set_daily":
                if is_monday:
                    factor = newf
                for i, w in enumerate(names):
                    flat[i] = -rates[w][day - 1] * factor
            elif mode == "scale_on_mondays" and is_monday:
                factor = newf
                for i in range(3):
                    flat[i] = flat[i] * factor
        for it in range(100):
            if mf6.solve(1):
                break
        else:
            raise RuntimeError("no convergence")
        mf6.finalize_solve(1)
        if k == 0 or (k - 1) % nstp_scale == nstp_scale - 1:
            q = spring_sign * (-float(np.sum(mf6.get_value_ptr(saddr))))          # ft3/d, + = discharge
            spring_eod = q / 86400.0 if spring_units == "cfs" else q
            if k >= 1:
                log.append(dict(day=day, factor=factor, spring_cfs=-float(np.sum(mf6.get_value_ptr(saddr))) / 86400.0))
        mf6.finalize_time_step()
        k += 1
    mf6.finalize(); os.chdir(cwd)
    return log


def results(ws, log):
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "aq.cbc"))
    times = np.array(cbc.get_times())
    dtv = np.diff(np.concatenate([[0.0], times]))
    wel = np.array([-float(r["q"].sum()) for r in cbc.get_data(text="WEL")])
    tr = times > 1.0 + 1e-9
    vol = float(np.sum(wel[tr] * dtv[tr]) / ACFT)
    sp = np.array([e["spring_cfs"] for e in log])
    fac = {DAYS[e["day"] - 1]: e["factor"] for e in log}
    return dict(total_pumped_acft=vol, min_spring_cfs=float(sp.min()), spring_jul31_cfs=float(sp[211]),
                factor_week_aug04=float(fac[dt.date(2025, 8, 4)]), spring_dec31_cfs=float(sp[-1]))


def compute_answer(ws, fix=True, build_kw=None, run_kw=None):
    rates, total = planned(fix=fix)
    build_kw = dict(build_kw or {}); run_kw = dict(run_kw or {})
    if "nstp_scale" in build_kw:
        run_kw["nstp_scale"] = build_kw["nstp_scale"]
    build(ws, rates=rates, **build_kw)
    log = run_plan(ws, rates, **run_kw)
    return results(ws, log), log


if __name__ == "__main__":
    ans, log = compute_answer(os.path.join(HERE, "run"))
    print(json.dumps(ans, indent=1))
    print("planned total", planned()[1])
    for e in log[5::28]:
        print(DAYS[e["day"] - 1], round(e["factor"], 3), round(e["spring_cfs"], 3))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
