"""HPT03 reference for the fixed request text (text fix 2026-11-16).

Seasonal irrigation pumping (April-September only) in an unconfined aquifer; batches of nine particles released
every 30 days for 3 years from a septic field; 6-year transient GWF + PRT simulation.
Outputs: fraction of the 333 particles captured by the well and their mean travel time from release to capture.

What the fixed text settles: what "captured" means. The fixed text says: a particle is captured if it is in the
well cell at any time while the well is pumping (one that entered during an off-season and is still in the cell
when pumping resumes is captured at that moment), and a particle that is still being tracked at the end of year 6
is not captured. The original reference counted every particle whose LAST record was in the well cell, whatever
its status; that included 3 particles that drifted into the cell during the last October-December (well off) and
were simply cut off by the end of the simulation.

How it is counted here: while the well pumps its cell is a strong sink, so MODFLOW 6 terminates a particle there
(istatus 5) at the first moment it is in the cell with the well on; that moment is the capture time. Particles that
end in the well cell because the simulation ended (istatus 10) are not captured. The script checks that every
capture time lies inside a pumping season.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; under 1 min)
"""
import json
import os
import time

import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
ACFT = 1233.48183754752                  # m3 per acre-foot
K, SY, SS, POR = 15.0, 0.15, 1e-5, 0.25
HW, HE = 40.0, 36.0
TOP, BOT = 50.0, 10.0
ACFT_SEASON, XW, YW = 150.0, 1010.0, 510.0
Lx, Ly, DX = 1600.0, 1000.0, 20.0
SEASONS = [(90.0, 9, False), (183.0, 18, True), (92.0, 9, False)]      # length (d), time steps, well on
NYEARS = 6
RELEASE_TIMES = [30.0 * i for i in range(37)]                           # day 0 ... day 1080: 37 batches


def build_run(ws, step_mult=1, newton=True, zrel=1.0, dvclose=1e-7):
    """Defaults = the reference. Check options: step_mult (finer time steps), newton=False (standard formulation),
    zrel (release height as a fraction of the saturated thickness; 1.0 = the water table), dvclose."""
    ncol, nrow = int(Lx / DX), int(Ly / DX)
    cell = lambda x, y: (0, int((Ly - y) // DX), int(x // DX))
    perioddata, pumping = [], []
    for _ in range(NYEARS):
        for length, n, on in SEASONS:
            perioddata.append((length, n * step_mult, 1.0))             # steps of about 10 days
            pumping.append(on)
    t_edges = np.concatenate([[0.0], np.cumsum([p[0] for p in perioddata])])
    windows = [(t_edges[k], t_edges[k + 1]) for k, on in enumerate(pumping) if on]
    t_end = float(t_edges[-1])                                          # 2190 d

    sim = flopy.mf6.MFSimulation(sim_name="hpt03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=1)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=SY, ss=SS, transient={0: True})
    # initial condition: steady flow without pumping = Dupuit profile between the boundary-cell centres (no recharge)
    xc = (np.arange(ncol) + 0.5) * DX
    f = (xc - DX / 2) / (Lx - DX)
    h0 = BOT + np.sqrt((HW - BOT) ** 2 + ((HE - BOT) ** 2 - (HW - BOT) ** 2) * f)
    flopy.mf6.ModflowGwfic(gwf, strt=np.tile(h0, (nrow, 1)))
    chd = [((0, i, 0), HW) for i in range(nrow)] + [((0, i, ncol - 1), HE) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wc = cell(XW, YW)
    q = ACFT_SEASON * ACFT / SEASONS[1][0]                              # 150 acre-ft over 183 d = 1011.05 m3/d
    wspd = {}
    for k, on in enumerate(pumping):
        if on:
            wspd[k] = [(wc, -q)]
        elif k > 0:
            wspd[k] = []                                                # empty block: the well is off
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wspd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0,
                               linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300)
    sim.register_solution_package(ims, ["gwf"])

    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR)
    xs = 600.0 + 20.0 * np.arange(3) + 10.0                             # 610, 630, 650
    ys = 480.0 + 20.0 * np.arange(3) + 10.0                             # 490, 510, 530
    pts = [(n, cell(x, y), x, y, zrel) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, local_z=True, exit_solve_tolerance=1e-6,
                            stop_at_weak_sink=True, nreleasetimes=len(RELEASE_TIMES),
                            releasetimes=[(t,) for t in RELEASE_TIMES])
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=True, track_terminate=True,
                           track_exit=True, track_timestep=False)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    df["pid"] = list(zip(df.irpt, df.trelease))
    wnode = wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("pid", keep="last").set_index("pid")
    n_released = len(term)
    in_well = term.icell == wnode
    timed_out = term.istatus == 10                                      # still being tracked at the end of year 6
    captured = in_well & ~timed_out                                     # removed by the pumping well
    tcap = term.t[captured]
    in_window = lambda t: any(a - 1e-6 <= t <= b + 1e-6 for a, b in windows)
    assert all(in_window(t) for t in tcap), "a capture time lies outside the pumping seasons"
    assert not (term.t[in_well & timed_out] < t_end - 1e-6).any()
    tt = tcap - term.trelease[captured]
    ans = {"frac_captured": float(captured.sum() / n_released), "mean_travel_time_d": float(tt.mean())}

    # other counting rules, for the record
    first_in = df[df.icell == wnode].groupby("pid").t.min()             # first record located in the well cell
    prev_exit = {}                                                      # entry time = exit time from the previous cell
    for pid, g in df.sort_values("t", kind="stable").groupby("pid"):
        idx = np.nonzero(g.icell.values == wnode)[0]
        if len(idx):
            prev_exit[pid] = float(g.t.values[max(idx[0] - 1, 0)])
    literal = [pid for pid in term.index[captured] if in_window(prev_exit[pid]) and prev_exit[pid] > 0]
    info = {"n_released": int(n_released), "n_captured": int(captured.sum()), "q_m3_per_d": q,
            "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
            "n_last_record_in_well_cell_any_status_original_count": int(in_well.sum()),
            "mean_time_original_count_d": float((term.t[in_well] - term.trelease[in_well]).mean()),
            "n_timed_out_in_well_cell": int((in_well & timed_out).sum()),
            "n_first_entry_while_pumping_literal": int(len(literal)),
            "mean_time_literal_d": float(np.mean([term.t[p] - term.trelease[p] for p in literal])),
            "n_ever_in_well_cell": int(len(first_in)),
            "n_captured_at_the_moment_pumping_resumes": int(sum(any(abs(t - a) < 1e-6 for a, _ in windows) for t in tcap))}
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = build_run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    assert info["n_released"] == 333
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
