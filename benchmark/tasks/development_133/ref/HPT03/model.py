"""HPT03 reference: seasonal irrigation pumping (Apr-Sep only) in an unconfined aquifer, particle batches
released every 30 days for 3 years from a septic field, 6-year transient GWF-PRT simulation.
Captured = particle enters the well cell while the well is pumping (STOP_AT_WEAK_SINK; off-season the cell is
not a sink)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
ACFT = 1233.48183754752
P = dict(k=15.0, sy=0.15, ss=1e-5, por=0.25, hw=40.0, he=36.0, acft=150.0, xw=1010.0, yw=510.0,
         top=50.0, bot=10.0, xs0=600.0)
Lx, Ly, DX = 1600.0, 1000.0, 20.0
SEASONS = [(90.0, 9, False), (183.0, 18, True), (92.0, 9, False)]


def build_run(ws, nyears=6, step_mult=1, iconvert=1, acft=ACFT, release="schedule", tt_from="release",
              well_off=True, capture="pumping", vol_days=None, **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / DX), int(Ly / DX)
    cell = lambda x, y: (0, int((Ly - y) // DX), int(x // DX))
    perioddata, pumping = [], []
    for _ in range(nyears):
        for L, n, on in SEASONS:
            perioddata.append((L, n * step_mult, 1.0))
            pumping.append(on)
    nper = len(perioddata)
    sim = flopy.mf6.MFSimulation(sim_name="hpt03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], icelltype=1)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, sy=p["sy"], ss=p["ss"], transient={0: True})
    # initial condition: steady regional flow without pumping (linear between the boundary heads)
    xc = (np.arange(ncol) + 0.5) * DX
    f = (xc - DX / 2) / (Lx - DX)  # Dupuit steady profile between the boundary-cell centres (no recharge)
    h0 = p["bot"] + np.sqrt((p["hw"] - p["bot"]) ** 2 + ((p["he"] - p["bot"]) ** 2 - (p["hw"] - p["bot"]) ** 2) * f)
    flopy.mf6.ModflowGwfic(gwf, strt=np.tile(h0, (nrow, 1)))
    chd = [((0, i, 0), p["hw"]) for i in range(nrow)] + [((0, i, ncol - 1), p["he"]) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wc = cell(p["xw"], p["yw"])
    q = p["acft"] * acft / (vol_days or SEASONS[1][0])
    wspd = {}
    for k, on in enumerate(pumping):
        if on:
            wspd[k] = [(wc, -q)]
        elif well_off and k > 0:
            wspd[k] = []
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wspd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-7, inner_dvclose=1e-8,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    xs = p["xs0"] + 20.0 * np.arange(3) + 10.0
    ys = 480.0 + 20.0 * np.arange(3) + 10.0
    pts = [(n, cell(x, y), x, y, 0.5) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    common = dict(nreleasepts=len(pts), packagedata=pts, local_z=True, exit_solve_tolerance=1e-6,
                  stop_at_weak_sink=(capture == "pumping"))
    if release == "schedule":
        times = [30.0 * i for i in range(37)]  # day 0 ... day 1080
        flopy.mf6.ModflowPrtprp(prt, nreleasetimes=len(times), releasetimes=[(t,) for t in times], **common)
    elif release == "frequency_whole_run":
        flopy.mf6.ModflowPrtprp(prt, release_time_frequency=30.0, **common)
    elif release == "single":
        flopy.mf6.ModflowPrtprp(prt, perioddata={0: ["FIRST"]}, **common)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=True, track_terminate=True,
                           track_exit=True, track_timestep=False)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    df["pid"] = list(zip(df.irpt, df.trelease))
    wnode = wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("pid", keep="last").set_index("pid")
    if capture == "pumping":
        cap = term.icell == wnode
        tcap = term.t[cap]
    else:  # trap: any entry into the well cell, pumping or not
        first = df[df.icell == wnode].groupby("pid").t.min()
        cap = term.index.isin(first.index)
        tcap = first
    t0 = term.trelease.reindex(tcap.index) if tt_from == "release" else 0.0
    tt = tcap - t0
    ans = {"frac_captured": float(np.mean(cap)), "mean_travel_time_d": float(tt.mean())}
    info = {"n_particles": int(len(term)), "q_m3d": q,
            "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()}}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
