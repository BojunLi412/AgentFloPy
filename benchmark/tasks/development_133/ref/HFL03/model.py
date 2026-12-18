"""HFL03 reference: estimate specific yield from a water-table piezometer during a pumping test in an
unconfined aquifer with delayed drainage (6 layers, partially penetrating well).

forward(ws, sy, ...) -> drawdown at the water-table piezometer (layer 1, r = 40 m) at t = 0.5 d
calibrate(ws, ...)   -> Sy
Traps: iconvert0, screen ('bottom3' ref, 'all' trap), isotropic (k33 omitted), obs_layer (-1 = layer average)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HALF = 3000.0
NL, BTOT = 6, 30.0
KH, KV, SS = 20.0, 2.0, 1.0e-5
Q = 300.0 * 3.785411784e-3 * 1440.0     # US gpm -> m3/d
R_OBS = 40.0
T_OBS = 0.5
S_OBS = 0.242


def axis(d0, fac, dmax):
    out, x, d = [], d0 / 2, d0
    while x < HALF:
        out.append(d); x += d; d = min(d * fac, dmax)
    out = np.array(out)
    out[-1] -= (out.sum() + d0 / 2) - HALF
    if out[-1] < 0.3 * out[-2]:
        out[-2] += out[-1]; out = out[:-1]
    return np.concatenate([out[::-1], [d0], out])


def forward(ws, sy, d0=1.0, fac=1.15, dmax=200.0, nstp=40, iconvert0=False, confined=False,
            screen="bottom3", isotropic=False, nlay=NL, obs_layer=0):
    dl = axis(d0, fac, dmax)
    n = dl.size
    c = n // 2
    botm = list(np.linspace(BTOT, 0.0, nlay + 1)[1:])
    sim = flopy.mf6.MFSimulation(sim_name="hfl03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, time_units="days", perioddata=[(T_OBS, nstp, 1.15)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=n, ncol=n, delr=dl, delc=dl, top=BTOT, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=KH, k33=(KH if isotropic else KV))
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0 if iconvert0 else 1, ss=SS, sy=sy, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=BTOT)
    zc = 0.5 * (np.array([BTOT] + botm[:-1]) + np.array(botm))
    if screen == "bottom3":
        lays = [k for k in range(nlay) if zc[k] < 15.0]
    elif screen == "all":
        lays = list(range(nlay))
    else:
        lays = [nlay - 1]
    wel = [[(k, c, c), -Q / len(lays)] for k in lays]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    chd = [[(k, i, j), BTOT] for k in range(nlay) for i in range(n) for j in range(n)
           if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hh = gwf.output.head().get_data()
    h = hh[obs_layer, c, :] if obs_layer >= 0 else hh[:, c, :].mean(axis=0)
    xc = np.cumsum(dl) - dl / 2
    xc = xc - xc[c]
    s = BTOT - h
    return float(np.interp(np.log(R_OBS), np.log(xc[c + 1:]), s[c + 1:]))


def calibrate(ws, lo=0.02, hi=0.40, tol=1e-4, **kw):
    flo, fhi = forward(ws, lo, **kw) - S_OBS, forward(ws, hi, **kw) - S_OBS
    if flo * fhi > 0:
        raise AssertionError(f"no root in [{lo}, {hi}]: s - s_obs = {flo:.4f}, {fhi:.4f}")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        fm = forward(ws, mid, **kw) - S_OBS
        if fm * flo > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
        if hi - lo < tol:
            break
    return float(0.5 * (lo + hi))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    sy = calibrate(os.path.join(here, "ws"))
    json.dump({"Sy": sy}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(sy)
