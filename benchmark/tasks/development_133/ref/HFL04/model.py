"""HFL04 reference: largest pumping rate from a confined aquifer that keeps the 180-day water-table
drawdown at a protected wetland <= 0.25 m (3 layers: unconfined sand / aquitard / confined gravel).

drawdown(ws, q_lps, ...) -> water-table drawdown at the wetland after 180 d (m)
optimise(ws, ...)        -> max Q (L/s)
Traps: sp1_transient, iconvert0, leak_trap (Kv taken = leakance), ghb_as_chd (distant regional head put on the edge)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, LY = 4000.0, 3000.0
TOPS = [20.0, 5.0, 0.0, -30.0]
KH = [8.0, 0.01, 40.0]
LEAK = 2.0e-4                    # aquitard leakance Kv/b (1/d)
KV = [0.8, LEAK * (TOPS[1] - TOPS[2]), 4.0]
SY, SS = [0.20, 0.05, 0.05], [1e-4, 5e-4, 5e-6]
RCH = 0.150 / 365.0
H_RIV = 12.0
H_REG, L_REG = 14.0, 2000.0
WELL = (2525.0, 1525.0)
WET = (2525.0, 2125.0)           # 600 m north of the well
LIMIT = 0.25
T_END = 180.0


def drawdown(ws, q_lps, d=50.0, nstp=25, sp1_transient=False, iconvert0=False, leak_trap=False,
             ghb_as_chd=False):
    ncol, nrow = int(round(LX / d)), int(round(LY / d))
    kv = list(KV)
    if leak_trap:
        kv[1] = LEAK
    sim = flopy.mf6.MFSimulation(sim_name="hfl04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(1.0, 1, 1.0), (T_END, nstp, 1.15)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=kv)
    sto_kw = dict(transient={0: True}) if sp1_transient else dict(steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[0 if iconvert0 else 1, 0, 0], sy=SY, ss=SS, **sto_kw)
    flopy.mf6.ModflowGwfic(gwf, strt=H_RIV)
    chd = [[(0, i, 0), H_RIV] for i in range(nrow)]
    if ghb_as_chd:      # trap: regional gravel head fixed directly on the model's east edge
        chd += [[(2, i, ncol - 1), H_REG] for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if not ghb_as_chd:  # gravel continues L_REG beyond the east edge to a fixed head H_REG
        cond = KH[2] * (TOPS[2] - TOPS[3]) * d / (L_REG + d / 2)
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(2, i, ncol - 1), H_REG, cond] for i in range(nrow)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    wi, wj = int((LY - WELL[1]) // d), int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(2, wi, wj), -q_lps * 86.4]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = gwf.output.head()
    oi, oj = int((LY - WET[1]) // d), int(WET[0] // d)
    h0 = hds.get_data(kstpkper=(0, 0))[0, oi, oj]
    h1 = hds.get_data(kstpkper=(nstp - 1, 1))[0, oi, oj]
    return float(h0 - h1)


def optimise(ws, lo=0.0, hi=200.0, tol=1e-4, **kw):
    """bisection on Q (L/s): drawdown increases monotonically with Q."""
    if drawdown(ws, hi, **kw) < LIMIT:
        raise AssertionError(f"limit not reached at Q = {hi} L/s")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if drawdown(ws, mid, **kw) > LIMIT:
            hi = mid
        else:
            lo = mid
        if hi - lo < tol * max(mid, 1.0):
            break
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    q = optimise(os.path.join(here, "ws"))
    json.dump({"Q_max_L_per_s": q}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(q)
