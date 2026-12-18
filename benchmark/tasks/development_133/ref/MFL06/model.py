"""MFL06 reference: groundwater mound beneath a stormwater infiltration basin (transient, unconfined).

run(ws, d0=5.0, fac=1.1, dmax=100.0, nstp=(30, 30), confined=False, iconvert=1)
"""
import json, os
import flopy
import numpy as np
from scipy.interpolate import RegularGridInterpolator

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HALF = 2500.0
BX, BY = 100.0, 200.0          # basin footprint (m), centred at origin, long side north-south
K = 40.0 * 0.3048              # ft/d -> m/d
SY, SS = 0.15, 2.0e-5
H0, BOT, TOP = 10.0, 0.0, 30.0
ACREFT = 1233.48184            # m3
VOL = 1.5 * ACREFT             # m3/d delivered to the basin
OBS = {"rise_center_30d_m": ((0.0, 0.0), 0), "rise_center_45d_m": ((0.0, 0.0), 1),
       "rise_obs_45d_m": ((200.0, 0.0), 1)}


def axis(core, d0, fac, dmax):
    """cells of d0 across [-core, core], then growing to HALF."""
    nc = int(round(2 * core / d0))
    mid = np.full(nc, d0)
    out, x, d = [], core, d0 * fac
    while x < HALF:
        out.append(d); x += d; d = min(d * fac, dmax)
    out = np.array(out)
    out[-1] -= (core + out.sum()) - HALF
    if out[-1] < 0.3 * out[-2]:
        out[-2] += out[-1]; out = out[:-1]
    return np.concatenate([out[::-1], mid, out])


def run(ws, d0=5.0, fac=1.1, dmax=100.0, nstp=(30, 30), confined=False, iconvert=1):
    delr = axis(250.0, d0, fac, dmax)
    delc = axis(250.0, d0, fac, dmax)
    xe = np.concatenate([[0], np.cumsum(delr)]) - HALF
    ye = HALF - np.concatenate([[0], np.cumsum(delc)])
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    nrow, ncol = delc.size, delr.size
    rate = VOL / (BX * BY)
    inb = (np.abs(xc)[None, :] < BX / 2) & (np.abs(yc)[:, None] < BY / 2)
    sim = flopy.mf6.MFSimulation(sim_name="mfl06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(30.0, nstp[0], 1.1), (15.0, nstp[1], 1.1)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, sy=SY, ss=SS, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    bnd = [[(0, i, j), H0] for i in range(nrow) for j in range(ncol) if i in (0, nrow - 1) or j in (0, ncol - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    r = np.where(inb, rate, 0.0)
    flopy.mf6.ModflowGwfrcha(gwf, recharge={0: r, 1: 0.0})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = gwf.output.head()
    out = {}
    for key, ((x, y), per) in OBS.items():
        h = hds.get_data(kstpkper=(nstp[per] - 1, per))[0]
        f = RegularGridInterpolator((yc[::-1], xc), h[::-1, :])
        out[key] = float(f((y, x)) - H0)
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
