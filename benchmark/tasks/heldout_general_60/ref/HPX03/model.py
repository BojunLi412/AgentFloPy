"""HPX03 reference: stormwater infiltration pond coupled to an unconfined aquifer through the MODFLOW 6 API.

The pond is a Python volume balance (vertical walls, 80 m x 80 m, floor 48.0 m); MF6 computes the seepage
through the liner with RIV cells under the pond (stage = pond level, RBOT = floor, COND = leakance x cell area).
Explicit coupling with fixed 0.05-d steps: the RIV stage for a step is set after prepare_time_step from the
pond level at the start of the step; the inflow for a step is the hydrograph value at the START of the step;
after the solve, the RIV flows of that step (positive = pond -> aquifer, negative = groundwater into the pond)
update the pond volume. Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

L, D = 1000.0, 20.0
TOP, BOT = 50.0, 20.0
K, SY, SS = 20.0, 0.20, 1.0e-5
H0 = 45.0
POND = (460.0, 540.0, 460.0, 540.0)
FLOOR = 48.0
APOND = 80.0 * 80.0
K_LINER, B_LINER = 4.0e-6, 0.30          # m/s, m (thickness given as 30 cm in the request)
LEAK = K_LINER * 86400.0 / B_LINER       # 1/d
HYD = [(0.0, 0.30), (0.4, 0.12), (1.0, 0.0)]   # (start time d, inflow m3/s), stepwise
DT, TEND = 0.05, 6.0


def inflow(t):
    q = 0.0
    for t0, v in HYD:
        if t >= t0 - 1e-9:
            q = v
    return q * 86400.0


def write_model(ws, iconvert=1, dt=DT):
    n = int(L / D)
    xc = (np.arange(n) + 0.5) * D; yc = L - (np.arange(n) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    inp = (X > POND[0]) & (X < POND[1]) & (Y > POND[2]) & (Y < POND[3])
    cells = list(zip(*np.where(inp)))
    sim = flopy.mf6.MFSimulation(sim_name="hpx03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200,
                         inner_maximum=300, linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K)
    flopy.mf6.ModflowGwfsto(g, iconvert=iconvert, sy=SY, ss=SS, transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    edge = [(i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, j), H0] for i, j in edge])
    flopy.mf6.ModflowGwfriv(g, stress_period_data=[[(0, i, j), FLOOR, LEAK * D * D, FLOOR] for i, j in cells],
                            pname="pond")
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return n, cells


def run(ws, iconvert=1, inflow_at_step_end=False, cond_pond_area=False, clip_negative=False, dt=DT,
        liner_cm_as_m=False):
    n, cells = write_model(ws, iconvert=iconvert, dt=dt)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    stage = mf6.get_value_ptr(mf6.get_var_address("STAGE", "GWF", "POND"))
    cond = mf6.get_value_ptr(mf6.get_var_address("COND", "GWF", "POND"))
    simv = mf6.get_value_ptr(mf6.get_var_address("SIMVALS", "GWF", "POND"))
    V = 0.0
    hist = []
    t_empty = None
    while mf6.get_current_time() < TEND - 1e-9:
        t0 = mf6.get_current_time()
        mf6.prepare_time_step(mf6.get_time_step())
        t1 = mf6.get_current_time()
        h = t1 - t0
        stage[:] = FLOOR + V / APOND
        if cond_pond_area:
            cond[:] = LEAK * APOND
        if liner_cm_as_m:
            cond[:] = K_LINER * 86400.0 / (B_LINER * 100.0) * D * D
        qin = inflow(t1 if inflow_at_step_end else t0)
        mf6.do_time_step()
        mf6.finalize_time_step()
        seep = float(simv.sum())                 # + pond -> aquifer
        if clip_negative:
            seep = max(seep, 0.0)
        V = max(V + (qin - seep) * h, 0.0)
        if t_empty is None and t1 > 1.0 and V <= 0.0:
            t_empty = t1
        hist.append((t1, V / APOND, seep, qin))
    mf6.finalize()
    hist = np.array(hist)
    d = lambda t: float(np.interp(t, hist[:, 0], hist[:, 1]))
    tt = np.r_[0.0, hist[:, 0]]; dd = np.r_[0.0, hist[:, 1]]
    k = [i for i in range(1, len(tt)) if tt[i] > 1.0 and dd[i] < 0.10]
    t01 = None
    if k:
        i = k[0]
        t01 = float(tt[i - 1] + (dd[i - 1] - 0.10) / (dd[i - 1] - dd[i]) * (tt[i] - tt[i - 1]))
    return {"pond_depth_day1_m": d(1.0), "time_depth_below_0p10m_d": t01, "pond_depth_day3_m": d(3.0),
            "pond_empty_time_d": t_empty,
            "max_depth_m": float(hist[:, 1].max()), "pond_depth_day6_m": d(6.0),
            "gw_return_m3": float(-hist[hist[:, 2] < 0, 2].sum() * DT)}, hist


KEYS = ("pond_depth_day1_m", "time_depth_below_0p10m_d")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": run(os.path.join(WORK, "primary"))[0],
               "dt_0.025": run(os.path.join(WORK, "dt0025"), dt=0.025)[0],
               "dt_0.0125": run(os.path.join(WORK, "dt00125"), dt=0.0125)[0]}
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("inflow_looked_up_at_step_end_time", run(os.path.join(WORK, "t1"), inflow_at_step_end=True)[0])
        trap_out("riv_cond_pond_area_per_cell", run(os.path.join(WORK, "t2"), cond_pond_area=True)[0])
        trap_out("sto_iconvert0_sy_ignored", run(os.path.join(WORK, "t3"), iconvert=0)[0])
        trap_out("liner_thickness_cm_used_as_m", run(os.path.join(WORK, "t4"), liner_cm_as_m=True)[0])
    else:
        r, hist = run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
