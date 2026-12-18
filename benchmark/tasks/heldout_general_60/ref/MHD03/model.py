"""MHD03 reference: seawater intrusion into a confined coastal aquifer whose offshore end crops out on the
sea floor (GWF + GWT + BUY), vertical cross-section, 200 years from an initially fresh aquifer.
The outcrop is connected to the sea through a 5-m band of silty sediment, represented by a GHB on every
layer of the last column (stage = sea level 0 m, seawater density via the CONCENTRATION aux).

Units: m, days, kg/m3 (= g/L) for TDS.  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "MHD03")

YR = 365.25
L = 1500.0                     # inland boundary (x=0) to the outcrop face (x=L)
ZTOP, ZBOT = -20.0, -50.0
QIN = 0.30                     # m3/d per m of coastline, fresh
CSEA, RHOSEA, RHOF = 35.0, 1025.0, 1000.0
KH_UP, KH_LO, ANIS = 30.0, 15.0, 10.0
K_OUT, B_OUT = 0.5, 5.0        # silty band at the outcrop: K (m/d) and width (m)
POR = 0.30
ALH, ATH, ATV_ = 2.0, 0.2, 0.005   # longitudinal, horizontal-transverse, vertical-transverse dispersivity
DMOL = 1.0e-9 * 86400.0
XOBS, ZOBS = 1300.0, -44.0    # monitoring point 200 m landward of the outcrop


def run(ws, dx=10.0, dz=1.0, years=200.0, dt=30.0, ghb_density=True, ghb_ssm=True, ath2=ATV_, quiet=True):
    os.makedirs(ws, exist_ok=True)
    ncol = int(round(L / dx))
    nlay = int(round((ZTOP - ZBOT) / dz))
    botm = ZTOP - dz * (np.arange(nlay) + 1)
    xc = (np.arange(ncol) + 0.5) * dx
    zc = ZTOP - dz * (np.arange(nlay) + 0.5)
    k = np.where(zc > (ZTOP + ZBOT) / 2, KH_UP, KH_LO)[:, None, None] * np.ones((nlay, 1, ncol))
    sim = flopy.mf6.MFSimulation(sim_name="mhd03", sim_ws=ws, exe_name=MF6)
    nstp = int(round(years * YR / dt))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                               outer_maximum=100, linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, k33=k / ANIS, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfbuy(gwf, denseref=RHOF, nrhospecies=1,
                            packagedata=[(0, (RHOSEA - RHOF) / CSEA, 0.0, "gwt", "CONCENTRATION")])
    wel = [[(kk, 0, 0), QIN * dz / (ZTOP - ZBOT), 0.0] for kk in range(nlay)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL")
    aux = ["CONCENTRATION" if ghb_density else "SALINITY"]
    ghb = [[(kk, 0, ncol - 1), 0.0, K_OUT * dz * 1.0 / B_OUT, CSEA] for kk in range(nlay)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=aux, pname="GHB")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="BICGSTAB", filename="gwt.ims")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALH, alv=ALH, ath1=ATH, ath2=ath2, atv=ATH, diffc=DMOL)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [["WEL", "AUX", "CONCENTRATION"]]
    if ghb_ssm:
        src.append(["GHB", "AUX", aux[0]])
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    c = gwt.output.concentration().get_data()[:, 0, :]
    cb = c[-1]
    # toe: most inland x where the bottom-layer concentration reaches 0.5*CSEA
    idx = np.where(cb >= 0.5 * CSEA)[0]
    if len(idx) == 0:
        toe_x = np.nan
    else:
        j = idx[0]
        if j == 0:
            toe_x = xc[0]
        else:
            toe_x = float(np.interp(0.5 * CSEA, [cb[j - 1], cb[j]], [xc[j - 1], xc[j]]))
    # concentration at the monitoring point (bilinear interpolation of cell-centre values)
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((zc[::-1], xc), c[::-1, :])
    cobs = float(f([[ZOBS, XOBS]])[0])
    return {"toe_distance_from_outcrop_m": float(L - toe_x), "tds_obs_g_per_L": cobs}


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    json.dump({k: round(v, 3) for k, v in r.items()}, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    print(r)
