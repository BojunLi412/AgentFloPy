"""HPK03 reference: hillslope storm response.  UZF rejected infiltration and groundwater seepage
(DRN with discharge scaling) are routed by MVR to an SFR creek; peak outlet flow and seepage volume."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
IN = 0.0254
NROW, NCOL, D = 20, 30, 25.0
K = 3.0                         # m/d
SY = 0.30                       # = thts - thtr
VKS = 0.15 * IN * 24            # 0.15 in/h -> m/d
THTR, THTS, THTI, EPS = 0.05, 0.35, 0.12, 4.0
SURFDEP = 0.2
LTR = 0.300 / 365.25            # 300 mm/yr
STORM = 0.12 * IN * 24          # 0.12 in/h
STORM_DAYS, REC_DAYS = 3.0, 12.0
QIN = 0.05 * 86400.0            # 0.05 m3/s upstream inflow
CREEK_TOP0 = 9.0                # streambed top at the centre of reach 1 (north)
DDRN = 0.25                     # seepage scaling depth (m)
IMS = dict(print_option="summary", complexity="simple", outer_dvclose=1e-5, inner_dvclose=1e-7,
           outer_maximum=500, linear_acceleration="bicgstab", inner_maximum=300)


def creek_bed(y):
    return CREEK_TOP0 - 0.003 * (y - 12.5)


LOFF, LRISE, LEXP = 0.8, 14.0, 1.5


def land(x, y):
    return creek_bed(y) + LOFF + LRISE * (max(x, 0.0) / 737.5) ** LEXP


def run(ws, trap=None, dt_hours=2.0, nwavesets=400):
    refine = 1
    os.makedirs(ws, exist_ok=True)
    nrow, ncol, d = NROW * refine, NCOL * refine, D / refine
    per = [(1.0, 1, 1.0), (STORM_DAYS, int(round(STORM_DAYS * 24 / dt_hours)), 1.0),
           (REC_DAYS, int(round(REC_DAYS * 24 / dt_hours)), 1.0)]
    first = 1
    if trap == "no_steady_start":
        per = per[1:]
        first = 0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=len(per), perioddata=per)
    flopy.mf6.ModflowIms(sim, **IMS)
    g = flopy.mf6.ModflowGwf(sim, modelname="hs", newtonoptions="NEWTON")
    xc = (np.arange(ncol) + 0.5) * d - 12.5
    yc = (np.arange(nrow) + 0.5) * d
    top = np.array([[land(x, y) for x in xc] for y in yc])
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K)
    ss = {"steady_state": {0: True}, "transient": {1: True}} if first == 1 else {"transient": {0: True}}
    iconv = 0 if trap == "sto_confined" else 1
    flopy.mf6.ModflowGwfsto(g, iconvert=iconv, sy=SY, ss=1e-5, **ss)
    flopy.mf6.ModflowGwfic(g, strt=top - 1.0)
    land_cells = [(i, j) for i in range(nrow) for j in range(refine, ncol)]
    # --- UZF on all land cells (not the creek column)
    uz = [(k, (0, i, j), 1, -1, SURFDEP, VKS, THTR, THTS, THTI, EPS) for k, (i, j) in enumerate(land_cells)]
    n = len(uz)
    storm = STORM
    if trap == "storm_in_per_day":
        storm = 0.12 * IN
    rows = [(k, LTR, 0, 1, THTR, 0, 0, 0) for k in range(n)]
    srows = [(k, storm, 0, 1, THTR, 0, 0, 0) for k in range(n)]
    pd = {0: rows, 1: srows, 2: rows} if first == 1 else {0: srows, 1: rows}
    flopy.mf6.ModflowGwfuzf(g, pname="uzf", mover=True, nuzfcells=n, ntrailwaves=7, nwavesets=nwavesets,
                            packagedata=uz, perioddata=pd, save_flows=True, budget_filerecord="hs.uzf.cbc")
    # --- seepage drains with discharge scaling: start 0.25 m below land surface, full conductance at land surface
    cond = K * d * d / DDRN
    drn = []
    for (i, j) in land_cells:
        if trap == "drn_scaling_sign":
            drn.append(((0, i, j), top[i, j], cond, DDRN))           # starts at land surface instead
        else:
            drn.append(((0, i, j), top[i, j] - DDRN, cond, DDRN))
    flopy.mf6.ModflowGwfdrn(g, pname="drn", mover=True, auxiliary=["ddrn"], auxdepthname="ddrn",
                            stress_period_data={0: drn}, save_flows=True)
    # --- SFR creek: one reach per 25-m row, north to south
    rd, cd = [], []
    for r in range(NROW):
        cells = (0, r * refine, 0)
        rd.append((r, cells, D, 4.0, 0.003, creek_bed((r + 0.5) * D), 0.5, 0.5, 0.04,
                   (1 if r in (0, NROW - 1) else 2), 1.0, 0))
        c = [r]
        if r > 0:
            c.append(r - 1)
        if r < NROW - 1:
            c.append(-(r + 1))
        cd.append(c)
    sfr_kw = {} if trap == "no_time_conversion" else dict(time_conversion=86400.0)
    flopy.mf6.ModflowGwfsfr(g, pname="sfr", mover=True, nreaches=NROW, packagedata=rd, connectiondata=cd,
                            perioddata={0: [(0, "INFLOW", QIN)]}, budget_filerecord="hs.sfr.cbc",
                            stage_filerecord="hs.stg", save_flows=True, **sfr_kw)
    mv = []
    for k, (i, j) in enumerate(land_cells):
        mv.append(("uzf", k, "sfr", i // refine, "FACTOR", 1.0))
        mv.append(("drn", k, "sfr", i // refine, "FACTOR", 1.0))
    flopy.mf6.ModflowGwfmvr(g, maxmvr=len(mv), maxpackages=3, packages=[("uzf",), ("drn",), ("sfr",)],
                            perioddata={0: mv}, budget_filerecord="hs.mvr.cbc")
    flopy.mf6.ModflowGwfoc(g, head_filerecord="hs.hds", budget_filerecord="hs.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "mf6 failed"
    sb = flopy.utils.CellBudgetFile(os.path.join(ws, "hs.sfr.cbc"))
    gb = flopy.utils.CellBudgetFile(os.path.join(ws, "hs.cbc"))
    kk = sb.get_kstpkper()
    dts = np.array([per[kp][0] / per[kp][1] for (_, kp) in kk])
    event = np.array([kp >= first for (_, kp) in kk])
    qout = np.array([-float(np.sum(x["q"])) for x in sb.get_data(text="EXT-OUTFLOW")]) / 86400.0
    seep = np.array([-float(np.sum(x["q"])) for x in gb.get_data(text="DRN")])
    if b"      DRN-TO-MVR" in gb.get_unique_record_names():
        seep = seep + np.array([-float(np.sum(x["q"])) for x in gb.get_data(text="DRN-TO-MVR")])
    assert len(seep) == len(kk)
    if trap == "seepage_drn_term_only":     # forgets the DRN-TO-MVR part of the drain budget
        seep = np.array([-float(np.sum(x["q"])) for x in gb.get_data(text="DRN")])
    # daily mean flows over the event (days 1..N after the steady period)
    tt = np.cumsum(dts)[event] - (1.0 if first == 1 else 0.0)
    qd = []
    for day in range(int(round(STORM_DAYS + REC_DAYS))):
        m = (tt > day + 1e-9) & (tt <= day + 1 + 1e-9)
        qd.append(float(np.sum(qout[event][m] * dts[event][m])))
    return {"max_daily_mean_flow_m3s": max(qd), "_peak_step_flow_m3s": float(np.max(qout[event])),
            "seepage_volume_m3": float(np.sum(seep[event] * dts[event])),
            "_q_end": float(qout[-1]), "_q_pre": float(qout[0]), "_seep_pre": float(seep[0])}


def answer(r):
    return {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    r = run(os.path.join(here, "run"))
    print(r)
    json.dump(answer(r), open(os.path.join(here, "answer.json"), "w"), indent=2)
