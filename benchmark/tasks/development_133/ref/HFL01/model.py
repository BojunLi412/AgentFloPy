"""HFL01 reference: calibrate aquifer K to one observed steady head (unconfined valley aquifer with
mountain-front inflow, recharge, EVT and a river that disconnects beside an irrigation well field).

forward(ws, K, d=50.0, **traps) -> head at the monitoring well
calibrate(ws, **traps) -> K (m/d) such that the simulated head matches H_OBS
Traps: confined (icelltype 0), riv_as_ghb, ext_ft_as_m (extinction depth 6 ft used as 6 m),
       mf_per_cell (mountain-front flux per km applied per boundary cell instead of per cell length)
"""
import json, os
import flopy
import numpy as np
from scipy.interpolate import RegularGridInterpolator

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, LY = 3000.0, 2000.0
MF_Q = 3.5e-3 * 86400.0 / 1000.0      # 3.5 L/s per km of front -> m3/d per m
RCH = 0.120 / 365.0
ET_MAX = 1.2e-3                        # m/d
EXT = 6.0 * 0.3048                     # 6 ft -> m
ZTOP0, ZTOP1 = 60.0, 32.0              # land surface at x = 0 and x = 3000
STAGE, RBOT, RCOND_PER_M = 30.0, 27.5, 0.5   # river stage, bed bottom, conductance per m of channel (m2/d per m)
WELLS = [((2812.5, 812.5), 20.0), ((2812.5, 1187.5), 20.0)]   # irrigation wells (cell centres), L/s each
OBS = (2212.5, 1012.5)
H_OBS = 33.18


def forward(ws, K, d=25.0, confined=False, riv_as_ghb=False, ext_ft_as_m=False, mf_per_cell=False, full=False):
    ncol, nrow = int(round(LX / d)), int(round(LY / d))
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    top = ZTOP0 + (ZTOP1 - ZTOP0) * xc / LX
    top2d = np.tile(top, (nrow, 1))
    sim = flopy.mf6.MFSimulation(sim_name="hfl01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top2d, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=35.0)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    flopy.mf6.ModflowGwfevta(gwf, surface=top2d, rate=ET_MAX, depth=(6.0 if ext_ft_as_m else EXT))
    # mountain front: specified inflow along x = 0 (first column), per unit length of front
    qcell = MF_Q if mf_per_cell else MF_Q * d
    wel = [[(0, i, 0), qcell] for i in range(nrow)]
    for (x, y), q in WELLS:
        wel.append([(0, int((LY - y) // d), int(x // d)), -q * 86.4])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    # river along the east edge: last column, one reach per cell of length d
    if riv_as_ghb:
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, i, ncol - 1), STAGE, RCOND_PER_M * d] for i in range(nrow)])
    else:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, ncol - 1), STAGE, RCOND_PER_M * d, RBOT] for i in range(nrow)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0]
    f = RegularGridInterpolator((yc[::-1], xc), h[::-1, :])
    ho = float(f(OBS[::-1]))
    if full:
        return ho, h
    return ho


def calibrate(ws, lo=2.5, hi=60.0, tol=1e-4, **kw):
    flo, fhi = forward(ws, lo, **kw) - H_OBS, forward(ws, hi, **kw) - H_OBS
    assert flo * fhi < 0, (lo, hi, flo, fhi)
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        fm = forward(ws, mid, **kw) - H_OBS
        if fm * flo > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
        if hi / lo - 1 < tol:
            break
    return float(np.sqrt(lo * hi))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    K = calibrate(os.path.join(here, "ws"))
    json.dump({"K_m_per_d": K}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(K)
