"""HFL02 reference: estimate the hydraulic conductivity of a fault gouge (HFB) from the drawdown observed
across the fault at the end of a 2-day pumping test (transient, confined, regional gradient).

forward(ws, kf, ...) -> drawdown (m) at OBS-W after 2 d of pumping
calibrate(ws, ...)   -> kf (m/d)
Traps: hydchr_trap (Kf used as HYDCHR), full_length (barrier along the whole column line),
       sp1_transient (static period not flagged steady-state -> baseline = initial head 50 m),
       ss_trap (storativity used as Ss)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
D = 20.0
NCOL, NROW = 100, 75                   # 2000 m x 1500 m
K, B, S = 15.0, 25.0, 4.0e-4
WF = 0.30                              # gouge width (m)
FAULT_X, FAULT_Y0, FAULT_Y1 = 1000.0, 300.0, 1200.0
HW, HE = 52.0, 48.0
Q = 400.0 * 3.785411784e-3 * 1440.0    # US gpm -> m3/d
WELL = (1310.0, 750.0)
OBSW = (690.0, 750.0)
S_OBS = 0.721                          # observed drawdown at OBS-W after 2 days (m)


def rc(x, y):
    return int((NROW * D - y) // D), int(x // D)


def forward(ws, kf, hydchr_trap=False, full_length=False, sp1_transient=False, ss_trap=False, nstp=30):
    sim = flopy.mf6.MFSimulation(sim_name="hfl02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(1.0, 1, 1.0), (2.0, nstp, 1.2)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    sto_kw = dict(transient={0: True}) if sp1_transient else dict(steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=(S if ss_trap else S / B), **sto_kw)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    chd = [[(0, i, 0), HW] for i in range(NROW)] + [[(0, i, NCOL - 1), HE] for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    jf = int(FAULT_X // D)             # barrier between columns jf-1 and jf
    hc = kf if hydchr_trap else kf / WF
    rows = range(NROW) if full_length else [i for i in range(NROW)
                                             if FAULT_Y0 < NROW * D - (i + 0.5) * D < FAULT_Y1]
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, i, jf - 1), (0, i, jf), hc] for i in rows])
    wi, wj = rc(*WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(0, wi, wj), -Q]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = gwf.output.head()
    oi, oj = rc(*OBSW)
    h0 = hds.get_data(kstpkper=(0, 0))[0, oi, oj]
    h1 = hds.get_data(kstpkper=(nstp - 1, 1))[0, oi, oj]
    return float(h0 - h1)


def calibrate(ws, lo=1e-4, hi=1.0, tol=1e-4, **kw):
    flo, fhi = forward(ws, lo, **kw) - S_OBS, forward(ws, hi, **kw) - S_OBS
    if flo * fhi > 0:
        raise AssertionError(f"no root in [{lo}, {hi}]: s-s_obs = {flo:.4f}, {fhi:.4f}")
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        fm = forward(ws, mid, **kw) - S_OBS
        if fm * flo > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
        if hi / lo - 1 < tol:
            break
    return float(np.sqrt(lo * hi))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    kf = calibrate(os.path.join(here, "ws"))
    json.dump({"K_gouge_m_per_d": kf}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(kf)
