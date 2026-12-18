"""HHT06 reference: 3x3 borehole-heat-exchanger (BHE) field extracting heat for 25 years from a layered
subsurface with a cross-flowing aquifer, starting from the undisturbed geothermal state.
GWF-GWE, multilayer, ESL (BHEs, basal heat flux) + CTP (surface). Units: m, days, J, degC.

Steps: (1) spin-up: steady flow and the undisturbed temperature field (surface CTP 9.5 degC in layer 1,
basal flux 65 mW/m2 as ESL in the bottom layer, west-boundary inflow at the undisturbed temperature of its
layer) run 100000 d to steady state; (2) BHE run: 25 yr of -25 W/m per BHE over -10..-100 m (= -25*10 m*86400 J/d per cell)
from the spin-up field.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, DX = 400.0, 300.0, 10.0
NL, DZ = 16, 10.0
AQ = [2, 3, 4, 5]                 # zero-based aquifer layers (-20 to -60 m)
K_AQ, K_TILL = 1.5e-4 * 86400.0, 5.0e-8 * 86400.0
H_W, H_E = 30.0, 29.2
POR_AQ, POR_TILL = 0.25, 0.20
KB_AQ, KB_TILL = 2.6, 2.1         # bulk W/m/K -> ktw = kts = bulk
RHOS, CS = 2650.0, 850.0
T_SURF = 9.5
QB = 0.065                        # W/m2
Q_BHE = 25.0                      # W per m of borehole (extraction)
BHE_LAYERS = range(1, 10)         # -10..-100 m (top 10 m is an insulated header)
BX = (145.0, 165.0, 185.0)
BY = (135.0, 155.0, 175.0)
MW = (235.0, 155.0, 3)            # x, y, zero-based layer (layer 4, -30..-40 m)
YEARS = 25


def z_centres():
    return -DZ * (np.arange(NL) + 0.5)


def geotherm_linear():
    """1-D conductive profile through the layered column below the CTP node in layer 1."""
    zc = z_centres()
    kb = np.array([KB_AQ if l in AQ else KB_TILL for l in range(NL)])
    T = np.empty(NL)
    T[0] = T_SURF
    for l in range(1, NL):
        kh = 2 / (1 / kb[l - 1] + 1 / kb[l])
        T[l] = T[l - 1] + QB * DZ / kh
    return T


def build(ws, strt, tend, nstp, tsmult, bhe=True, bhe_rate_cell=None, qb_cell=None, chd_temp=None,
          ctp=True):
    ncol, nrow = int(round(LX / DX)), int(round(LY / DX))
    xc = DX * (np.arange(ncol) + 0.5)
    yc = LY - DX * (np.arange(nrow) + 0.5)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(tend, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=NL, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=0.0, botm=-DZ * np.arange(1, NL + 1))
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    k = np.array([K_AQ if l in AQ else K_TILL for l in range(NL)])
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, k33=k / 10, icelltype=0)
    if chd_temp is None:
        chd_temp = geotherm_linear()
    chd = [((l, i, 0), H_W, chd_temp[l]) for l in AQ for i in range(nrow)] + \
          [((l, i, ncol - 1), H_E, chd_temp[l]) for l in AQ for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-6,
                                outer_dvclose=1e-5, outer_maximum=200, inner_maximum=500)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=strt)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    por = np.array([POR_AQ if l in AQ else POR_TILL for l in range(NL)])[:, None, None] * np.ones((NL, nrow, ncol))
    kb = np.array([KB_AQ if l in AQ else KB_TILL for l in range(NL)])[:, None, None] * np.ones((NL, nrow, ncol))
    flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=2.0, ath1=0.2, atv=0.02, ktw=kb * 86400, kts=kb * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    if ctp:
        flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, i, j), T_SURF) for i in range(nrow) for j in range(ncol)],
                                pname="CTP")
    if qb_cell is None:
        qb_cell = QB * DX * DX * 86400.0
    esl = [((NL - 1, i, j), qb_cell) for i in range(nrow) for j in range(ncol)]
    if bhe:
        if bhe_rate_cell is None:
            bhe_rate_cell = -Q_BHE * DZ * 86400.0
        ib = [int(np.argmin(abs(yc - y))) for y in BY]
        jb = [int(np.argmin(abs(xc - x))) for x in BX]
        esl += [((l, i, j), bhe_rate_cell) for l in BHE_LAYERS for i in ib for j in jb]
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=esl, pname="ESL")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    return gwe.output.temperature().get_data(), xc, yc


def run(ws, nstp=300, ic="spinup", bhe_rate_cell=None, qb_cell=None, chd_temp=None, report="bhe_mean"):
    """ic: 'spinup' (correct), 'uniform' (9.5 degC everywhere), 'linear' (1-D conductive profile)."""
    os.makedirs(ws, exist_ok=True)
    ncol, nrow = int(round(LX / DX)), int(round(LY / DX))
    if ic == "spinup":
        strt0 = geotherm_linear()[:, None, None] * np.ones((NL, nrow, ncol))
        strt, _, _ = build(os.path.join(ws, "spinup"), strt0, 1.0e5, 60, 1.2, bhe=False, qb_cell=qb_cell,
                           chd_temp=chd_temp)
    elif ic == "uniform":
        strt = T_SURF
    else:
        strt = geotherm_linear()[:, None, None] * np.ones((NL, nrow, ncol))
    T, xc, yc = build(os.path.join(ws, "bhe"), strt, YEARS * 365.0, nstp, 1.0, bhe=True,
                      bhe_rate_cell=bhe_rate_cell, qb_cell=qb_cell, chd_temp=chd_temp)
    ib = [int(np.argmin(abs(yc - y))) for y in BY]
    jb = [int(np.argmin(abs(xc - x))) for x in BX]
    tb = np.mean([T[l, i, j] for l in BHE_LAYERS for i in ib for j in jb])
    im, jm = int(np.argmin(abs(yc - MW[1]))), int(np.argmin(abs(xc - MW[0])))
    return {"bhe_mean_temp_25yr_C": float(tb), "temp_mw_layer4_25yr_C": float(T[MW[2], im, jm])}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
