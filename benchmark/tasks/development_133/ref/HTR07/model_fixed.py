"""HTR07 reference for the fixed request text (text fix 2026-11-16).

Nitrate beneath farmland with a zero-order denitrification zone (peat-rich sediments) and a two-well wellfield.
Outputs after 25 years: flow-weighted wellfield nitrate in mg/L as NO3, and the mass of nitrate-N removed by
denitrification during the 25th year, kg N/yr.

The fixed text states the nitrate of the water that enters through BOTH constant-head columns (3.0 mg/L nitrate-N).
With the wells pumping 4906 m3/d the whole east column is an inflow boundary (1972 m3/d, 40 % of the wellfield
water); the original reference gave that water 0 mg/L. The only change from the original reference is C_EAST = 3.0.

Units: m, days, g/m3 as N internally. The zero-order rate is given per m3 of AQUIFER per year; MF6 zero-order DECAY
is per volume of water (it is multiplied by porosity in the cell), so DECAY = rate / porosity / 365.25.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; about 2 min)
"""
import json
import os
import time

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YEAR = 365.25
GPM = 3.785411784e-3 * 1440.0          # m3/d per US gpm

LX, LY, D, B = 1500.0, 1000.0, 20.0, 25.0
H_W, H_E = 42.0, 39.0
POR = 0.30
RCH_MM = 280.0
C_FARM, C_FOREST, C_WEST, C_EAST, C_INIT = 22.0, 1.0, 3.0, 3.0, 3.0      # mg/L nitrate-N
FARM_YMIN = 500.0
ZONE = (600.0, 900.0, 300.0, 740.0)    # peat-rich zone (cell centres strictly inside)
DENIT_G_M3AQ_YR = 0.6
W1 = (1110.0, 610.0, 350.0)            # x, y of the cell centre, US gpm
W2 = (1150.0, 370.0, 550.0)
N_TO_NO3 = 62.0049 / 14.0067
AL, AT = 15.0, 1.5
T_KEY = 25.0


def run(ws, c_east=C_EAST, dt=10.0, refine=1, tight=False, inclusive=False):
    """c_east: nitrate-N of water entering through the east constant-head column (3.0 = fixed text, 0.0 = original).
    refine: 1 = the 20 m grid of the request. For refine > 1 (grid check only) the cells are split refine x refine,
    except that the two constant-head columns keep their 20 m width (so boundary position and recharge area stay
    the same); every fine cell inherits the K, peat and recharge zone of its 20 m parent cell, because the request
    defines the zones by the centres of the 20 m cells. tight: tighter solver closure (check only).
    inclusive: zone limits taken as <= instead of the request's < (sensitivity check only: four zone limits fall
    exactly on cell centres: x = 650 m, x = 950 m and y = 250 m of the 12 m/d zone, y = 750 m of the peat zone)."""
    d = D / refine
    delr = np.array([D] + [d] * int(round((LX - 2 * D) / d)) + [D])
    ncol, nrow = len(delr), int(round(LY / d))
    xe = np.concatenate([[0.0], np.cumsum(delr)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = LY - (np.arange(nrow) + 0.5) * d
    # zone tests use the centre of the 20 m (parent) cell; for refine = 1 that is the cell centre itself
    X, Y = np.meshgrid((np.floor(xc / D) + 0.5) * D, (np.floor(yc / D) + 0.5) * D)
    k = np.full(X.shape, 25.0)
    gt, lt = (np.greater_equal, np.less_equal) if inclusive else (np.greater, np.less)
    k[gt(X, 300) & lt(X, 700) & gt(Y, 600)] = 60.0
    k[gt(X, 660) & lt(X, 940) & gt(Y, 260) & lt(Y, 800)] = 12.0
    x0, x1, y0, y1 = ZONE
    zone = gt(X, x0) & lt(X, x1) & gt(Y, y0) & lt(Y, y1)
    rate = DENIT_G_M3AQ_YR / POR / YEAR                     # g N per m3 of water per day
    nyr = int(round(YEAR / dt))
    nstp = int(round(T_KEY * YEAR / dt))

    sim = flopy.mf6.MFSimulation(sim_name="denit", sim_ws=ws, exe_name=MF6)
    # the 25th year is its own stress period so that its decay budget can be summed
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[((T_KEY - 1) * YEAR, nstp - nyr, 1.0), (YEAR, nyr, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="MODERATE", inner_maximum=500,
                               outer_maximum=200, inner_dvclose=1e-10 if tight else 1e-8,
                               outer_dvclose=1e-9 if tight else 1e-7,
                               rcloserecord=[1e-6 if tight else 1e-3, "STRICT"], linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)          # confined
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, C_WEST) for r in range(nrow)] + [((0, r, ncol - 1), H_E, c_east) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    rch = [((0, r, c), RCH_MM / 1000 / YEAR, C_FARM if Y[r, c] > FARM_YMIN else C_FOREST)
           for r in range(nrow) for c in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    wells, wgroups = [], []
    for x, y, g in (W1, W2):
        cells = [(0, r, c) for r in np.where(np.abs(yc - y) < 0.5 * d + 1e-6)[0]
                 for c in np.where(np.abs(xc - x) < 0.5 * d + 1e-6)[0]]
        assert len(cells) in (1, 4)                         # the cell centred on the well (4 cells if refine is even)
        wells += [(cid, -g * GPM / len(cells)) for cid in cells]
        wgroups.append((cells, g * GPM))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wells, pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="MODERATE", inner_maximum=1000,
                                outer_maximum=200, inner_dvclose=1e-9 if tight else 1e-7,
                                outer_dvclose=1e-8 if tight else 1e-6,
                                preconditioner_levels=4, preconditioner_drop_tolerance=1e-5,
                                rcloserecord=[1e-6 if tight else 1e-3, "STRICT"], linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C_INIT)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, zero_order_decay=True, decay=np.where(zone, rate, 0.0))
    # both constant-head columns and the recharge carry their concentration (auxiliary column) into GWT
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION"), ("RCH-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    c = gwt.output.concentration().get_data()               # end of year 25
    cw = [float(np.mean([c[cid] for cid in cells])) for cells, _ in wgroups]
    q = [qq for _, qq in wgroups]
    blend_n = float(np.dot(q, cw) / np.sum(q))               # flow-weighted, mg/L as N
    # denitrification during year 25: DECAY-AQUEOUS (g/d, negative = loss) x step length over stress period 2
    cbf = flopy.utils.CellBudgetFile(os.path.join(ws, "gwt.cbc"))
    tot, tprev = 0.0, (T_KEY - 1) * YEAR
    for kk, t in zip(cbf.get_kstpkper(), cbf.get_times()):
        if kk[1] != 1:
            continue
        tot += -float(np.sum(cbf.get_data(kstpkper=kk, text="DECAY-AQUEOUS")[0])) * (t - tprev)
        tprev = t
    # water balance of the two constant-head columns (m3/d, steady flow)
    fq = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc")).get_data(text="CHD")[0]
    lay_n = nrow * ncol
    col = (fq["node"] - 1) % ncol
    ans = {"wellfield_nitrate_25yr_mg_per_L_as_NO3": blend_n * N_TO_NO3,
           "denitrification_year25_kgN_per_yr": float(tot / 1000.0)}
    info = {"well_conc_mgN_per_L": cw, "wellfield_mgN_per_L": blend_n,
            "east_chd_inflow_m3_per_d": float(fq["q"][(col == ncol - 1) & (fq["q"] > 0)].sum()),
            "east_chd_outflow_m3_per_d": float(-fq["q"][(col == ncol - 1) & (fq["q"] < 0)].sum()),
            "west_chd_inflow_m3_per_d": float(fq["q"][(col == 0) & (fq["q"] > 0)].sum()),
            "wells_m3_per_d": float(np.sum(q)), "nominal_unlimited_removal_kgN_per_yr":
            float(DENIT_G_M3AQ_YR * zone.sum() * d * d * B / 1000.0), "ncells": int(lay_n)}
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
