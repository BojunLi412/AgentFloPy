"""HFL07 reference: time for a spring (DRN seep zone) to lose half its flow after a well field starts
pumping from an underlying confined gravel (2 layers, transient).

run(ws, ...) -> dict with t50_days and spring flow after 1 year
Traps: sp1_transient, iconvert0, drn_cond_trap (leakance used as cell conductance), coarse_time
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
D = 25.0
LX, LY = 3000.0, 2000.0
TOPS = [45.0, 15.0, -5.0]
KH, KV = [6.0, 35.0], [0.06, 3.5]
SY, SS = [0.12, 0.02], [5e-5, 2e-6]
RCH = 0.250 / 365.0
H_WEST = 34.0
SEEP = (1800.0, 2100.0, 950.0, 1050.0)     # x0, x1, y0, y1 (m) of the seep zone
Z_SEEP = 32.0
LEAK = 0.5                                  # seep leakance (1/d) per unit plan area
WELL = (2212.5, 512.5)
Q = 40.0 * 86.4
T_END = 730.0


def run(ws, nstp=730, tsmult=1.0, sp1_transient=False, iconvert0=False, drn_cond_trap=False,
        interpolate=True, d=D):
    ncol, nrow = int(round(LX / d)), int(round(LY / d))
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    sim = flopy.mf6.MFSimulation(sim_name="hfl07", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(1.0, 1, 1.0), (T_END, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=KH, k33=KV)
    sto_kw = dict(transient={0: True}) if sp1_transient else dict(steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[0 if iconvert0 else 1, 0], sy=SY, ss=SS, **sto_kw)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i, 0), H_WEST] for k in range(2) for i in range(nrow)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    x0, x1, y0, y1 = SEEP
    drn = []
    for i in range(nrow):
        for j in range(ncol):
            if x0 < xc[j] < x1 and y0 < yc[i] < y1:
                drn.append([(0, i, j), Z_SEEP, LEAK if drn_cond_trap else LEAK * d * d])
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, pname="SEEP")
    wi, wj = int((LY - WELL[1]) // d), int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(1, wi, wj), -Q]]})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cbc = gwf.output.budget()
    times = np.array(cbc.get_times())
    qs = np.array([-cbc.get_data(text="DRN", totim=t)[0]["q"].sum() for t in times])
    q0 = qs[0]
    t = times[1:] - 1.0
    q = qs[1:]
    ratio = q / q0
    k = int(np.argmax(ratio < 0.5))
    if ratio[k] >= 0.5:
        t50 = float("nan")
    elif not interpolate:
        t50 = float(t[k])
    else:
        tp, rp = (0.0, 1.0) if k == 0 else (t[k - 1], ratio[k - 1])
        t50 = float(tp + (0.5 - rp) / (ratio[k] - rp) * (t[k] - tp))
    q365 = float(np.interp(365.0, t, q))
    return {"t50_days": t50, "q_spring_365d_m3_per_d": q365, "_q0": float(q0)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
