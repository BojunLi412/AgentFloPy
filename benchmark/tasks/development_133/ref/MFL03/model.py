"""MFL03 reference: 3-day pumping test in a leaky gravel aquifer below an unconfined sand (3 layers).

run(ws, dmin=2.0, fac=1.15, nstp=40, iconvert1=1, transient=True, steady_start=True)
Traps: iconvert1=0 (flopy default), transient=False (no STEADY-STATE flag for period 1: MF6 STO then
       treats period 1 as transient, so the pre-pumping state is not the equilibrium mound).
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX = LY = 3000.0
WELL = (1800.0, 1500.0)
OBS = 50.0
Q = 15.0 * 86.4                 # L/s -> m3/d
RCH = 0.150 / 365.0
TOPS = [25.0, 10.0, 6.0, -14.0]
KH = [15.0, 0.05, 60.0]
KV = [1.5, 0.05, 6.0]
SS = [5.0e-5, 5.0e-4, 1.0e-5]
SY = [0.18, 0.05, 0.10]
H_RIVER = 20.0


def axis(lo, hi, c, dmin, fac, dmax=100.0):
    def side(L):
        out, x, d = [], dmin / 2, dmin
        while x < L:
            out.append(d)
            x += d
            d = min(d * fac, dmax)
        out = np.array(out)
        out[-1] -= (out.sum() + dmin / 2) - L      # trim last cell to fit exactly
        return out
    left, right = side(c - lo), side(hi - c)
    if left[-1] < 0.3 * left[-2]:
        left[-2] += left[-1]; left = left[:-1]
    if right[-1] < 0.3 * right[-2]:
        right[-2] += right[-1]; right = right[:-1]
    return np.concatenate([left[::-1], [dmin], right]), len(left)


def run(ws, dmin=2.0, fac=1.15, nstp=40, iconvert1=1, transient=True, steady_start=True, wchd=1.0):
    delr, jc = axis(wchd, LX, WELL[0], dmin, fac)
    delr = np.concatenate([[wchd], delr])        # thin fixed-head column at the river bank x = 0
    jc += 1
    delc, ic = axis(0.0, LY, LY - WELL[1], dmin, fac)
    nrow, ncol = delc.size, delr.size
    sim = flopy.mf6.MFSimulation(sim_name="mfl03", sim_ws=ws, exe_name=MF6)
    pd = [(1.0, 1, 1.0), (3.0, nstp, 1.15)] if steady_start else [(3.0, nstp, 1.15)]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=KV)
    if steady_start:
        sto_kw = dict(steady_state={0: True}, transient={1: True}) if transient else dict(transient={0: True})
    else:
        sto_kw = dict(transient={0: True}) if transient else {}
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[iconvert1, 0, 0], ss=SS, sy=SY, **sto_kw)
    flopy.mf6.ModflowGwfic(gwf, strt=H_RIVER)
    chd = [[(k, i, 0), H_RIVER] for k in range(3) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    wper = 1 if steady_start else 0
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={wper: [[(2, ic, jc), -Q]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = gwf.output.head()
    xc = np.cumsum(delr) - delr / 2
    if steady_start:
        h0 = hds.get_data(kstpkper=(0, 0))
    else:
        h0 = np.full((3, nrow, ncol), H_RIVER)
    h1 = hds.get_data(kstpkper=(nstp - 1, wper))
    out = {}
    out["h_sand_3d_m"] = float(np.interp(WELL[0] + OBS, xc, h1[0, ic, :]))
    out["dd_gravel_3d_m"] = float(np.interp(WELL[0] + OBS, xc, h0[2, ic, :] - h1[2, ic, :]))
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
