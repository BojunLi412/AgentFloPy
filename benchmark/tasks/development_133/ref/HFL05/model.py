"""HFL05 reference: minimum total dewatering rate (4 equal wells) that keeps the water table at least
0.5 m below the floor of an excavation everywhere in its footprint (steady, unconfined, river nearby).

maxhead(ws, qtot_gpm, ...) -> max head over the footprint cells (m)
optimise(ws, ...)          -> minimum total rate (US gpm)
Traps: confined (icelltype 0), riv_as_ghb, center_only (criterion checked only at the footprint centre),
       cond_per_cell (riverbed conductance per metre used per cell); gpm_trap (imperial gallons, info only)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
D = 10.0
LX, LY = 1200.0, 800.0
RIV_X = 905.0                               # river channel along the column centred at x = 905 m
TOP, BOT = 20.0, -4.0
K = 25.0
RCH = 0.250 / 365.0
H_WEST, H_EAST = 11.0, 9.0
STAGE, RBOT, RCOND = 10.0, 9.0, 1.5        # river stage, bed bottom (m), conductance per m of channel (m2/d per m)
PIT = (700.0, 780.0, 370.0, 430.0)          # x0, x1, y0, y1
FLOOR = 6.0
TARGET = FLOOR - 0.5
WELLS = [(685.0, 385.0), (685.0, 415.0), (745.0, 355.0), (745.0, 445.0)]
GPM = 3.785411784e-3 * 1440.0


def maxhead(ws, qtot_gpm, confined=False, riv_as_ghb=False, center_only=False, gpm_trap=False, cond_per_cell=False, full=False):
    ncol, nrow = int(round(LX / D)), int(round(LY / D))
    xc = (np.arange(ncol) + 0.5) * D
    yc = LY - (np.arange(nrow) + 0.5) * D
    sim = flopy.mf6.MFSimulation(sim_name="hfl05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7,
                         linear_acceleration="bicgstab", outer_maximum=500, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), H_WEST] for i in range(nrow)] +
                            [[(0, i, ncol - 1), H_EAST] for i in range(nrow)])
    jr = int(RIV_X // D)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    cr = RCOND if cond_per_cell else RCOND * D
    if riv_as_ghb:
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, i, jr), STAGE, cr] for i in range(nrow)])
    else:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, jr), STAGE, cr, RBOT] for i in range(nrow)])
    conv = 3.785411784e-3 * 60 * 24 if not gpm_trap else 4.54609e-3 * 1440.0
    q = qtot_gpm * conv / 4.0
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, int((LY - y) // D), int(x // D)), -q] for x, y in WELLS])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0]
    x0, x1, y0, y1 = PIT
    inside = (xc[None, :] > x0) & (xc[None, :] < x1) & (yc[:, None] > y0) & (yc[:, None] < y1)
    if full:
        return h, inside
    if center_only:
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        jj = np.argsort(np.abs(xc - cx))[:2]; ii = np.argsort(np.abs(yc - cy))[:2]
        return float(h[np.ix_(ii, jj)].mean())
    return float(h[inside].max())


def optimise(ws, lo=0.0, hi=750.0, tol=1e-4, **kw):
    if maxhead(ws, hi, **kw) > TARGET:
        raise AssertionError(f"target not reached at {hi} gpm")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if maxhead(ws, mid, **kw) > TARGET:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol * mid:
            break
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    q = optimise(os.path.join(here, "ws"))
    json.dump({"Q_total_gpm": q}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(q)
