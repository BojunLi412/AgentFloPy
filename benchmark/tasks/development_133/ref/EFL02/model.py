"""EFL02 reference: Theis drawdown at an observation well (confined aquifer, mixed units).

run(ws, d0=2.0, fac=1.12, nstp=(60, 120), ss_trap=False)
ss_trap=True: storativity entered directly as specific storage (S used as Ss).
"""
import json, os
import flopy
import numpy as np
from scipy.special import exp1

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
K = 60.0 * 0.3048              # ft/d -> m/d
B = 25.0                       # m
S = 3.0e-4
Q = 350.0 * 3.785411784e-3 * 1440.0   # US gpm -> m3/d
R_OBS = 85.0
EXT = 20000.0                  # half-width of model domain (m)


def spacing(d0, fac):
    d, x, out = d0, d0 / 2, []
    while x < EXT:
        out.append(d)
        x += d
        d *= fac
    return np.array(out)


def run(ws, d0=2.0, fac=1.12, nstp=(60, 120), ss_trap=False):
    half = spacing(d0, fac)
    dl = np.concatenate([half[::-1], [d0], half])       # symmetric, well cell in middle
    n = dl.size
    ic = n // 2
    sim = flopy.mf6.MFSimulation(sim_name="efl02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days",
                          perioddata=[(1.0, nstp[0], 1.08), (9.0, nstp[1], 1.03)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         linear_acceleration="cg")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=dl, delc=dl, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=(S if ss_trap else S / B), sy=0.0, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    bnd = [[(0, i, j), 30.0] for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, ic, ic), -Q]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    xc = np.cumsum(dl) - dl / 2
    xc = xc - xc[ic]
    hds = gwf.output.head()
    out = {}
    for kper, key in ((0, "s_obs_1d_m"), (1, "s_obs_10d_m")):
        h = hds.get_data(kstpkper=(nstp[kper] - 1, kper))[0, ic, :]
        s = 30.0 - h
        # interpolate in ln(r) between nodes on the well row (east side)
        r, sr = xc[ic + 1:], s[ic + 1:]
        out[key] = float(np.interp(np.log(R_OBS), np.log(r), sr))
    return out


def theis(t):
    T = K * B
    u = R_OBS**2 * S / (4 * T * t)
    return Q / (4 * np.pi * T) * exp1(u)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, theis(1.0), theis(10.0))
