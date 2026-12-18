"""HHT02 reference: open-loop heat-pump doublet with run-time control through the MF6 API (modflowapi).

The heat pump removes a constant 200 kW from the produced water, so the reinjection temperature on each
day is T_prod(previous day) - P/(rho_w c_w Q) = T_prod - 2.656 K. T_prod is the flow-weighted temperature of
the two production cells (rates split by layer transmissivity). GWF-GWE in one simulation.
Units: m, days, J, degC. 18 L/s = 1555.2 m3/d; 200 kW = 1.728e10 J/d.

API detail: the GWE SSM uses its own copy of the WEL auxiliary values (GWE/FMI-FTn/AUXVAR). Changing the GWF
WEL AUXVAR within a stress period does not reach GWE, so the reference writes the FMI copy after
prepare_time_step and before the solves.
"""
import json, os
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, DX = 800.0, 500.0, 10.0
TOP, BOTM = 0.0, [-8.0, -20.0]
KH = [1.2e-4 * 86400.0, 5.2e-4 * 86400.0]       # 10.368, 44.928 m/d
H_W, H_E = 10.0, 8.0
POR, RHOS, CS = 0.28, 2650.0, 840.0
KTS_W, KTW_W = 2.5, 0.6
ALH, ATH = 2.0, 0.2
Q = 18.0e-3 * 86400.0
P_W = 200.0e3
T0 = 12.0
XP, XI, YW = 355.0, 475.0, 255.0                 # production / injection well cell centres
NYEARS = 10
TTHR = 11.5


def frac():
    t = np.array(KH) * -np.diff([TOP] + BOTM)
    return t / t.sum()


def build(ws, dt=1.0, chd_in_ssm=True):
    ncol, nrow = int(round(LX / DX)), int(round(LY / DX))
    xc = DX * (np.arange(ncol) + 0.5)
    yc = LY - DX * (np.arange(nrow) + 0.5)
    i = int(np.argmin(abs(yc - YW)))
    jp, ji = int(np.argmin(abs(xc - XP))), int(np.argmin(abs(xc - XI)))
    f = frac()
    tend = NYEARS * 365.0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6, memory_print_option="none")
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=[k / 5 for k in KH], icelltype=0)
    chd = [((k, r, 0), H_W, T0) for k in range(2) for r in range(nrow)] + \
          [((k, r, ncol - 1), H_E, T0) for k in range(2) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", pname="WPROD",
                            stress_period_data=[((k, i, jp), -Q * f[k], T0) for k in range(2)])
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", pname="WINJ", filename="gwf.winj",
                            stress_period_data=[((k, i, ji), Q * f[k], T0) for k in range(2)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-6,
                                outer_dvclose=1e-5, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, atv=0.02, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    src = [("WPROD", "AUX", "TEMP"), ("WINJ", "AUX", "TEMP")] + ([("CHD", "AUX", "TEMP")] if chd_in_ssm else [])
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGweoc(gwe, budget_filerecord="gwe.cbc", saverecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    return (i, jp, ji, nrow, ncol)


def run(ws, dt=1.0, chd_in_ssm=True, p_w=P_W, q_for_dt=Q, weighting="flow", api_target="fmi", lag_days=None):
    """api_target: 'fmi' (correct: GWE copy of the WEL aux) or 'gwf' (GWF WEL AUXVAR only).
    q_for_dt: flow (m3/d) used to compute the temperature drop (unit-trap hook)."""
    i, jp, ji, nrow, ncol = build(ws, dt=dt, chd_in_ssm=chd_in_ssm)
    f = frac()
    w = f if weighting == "flow" else np.array([0.5, 0.5])
    dT = p_w * 86400.0 / (1000.0 * 4184.0 * q_for_dt)      # K
    nodes = [k * nrow * ncol + i * ncol + jp for k in range(2)]
    mf = ModflowApi(LIB, working_directory=ws)
    mf.initialize()
    try:
        # find the GWE-side (FMI) flow term that mirrors the GWF injection package
        ft = [v.split("/")[1] for v in mf.get_input_var_names()
              if v.startswith("GWE/FMI-FT") and v.endswith("/NAME") and mf.get_value(v)[0].strip() == "WINJ"][0]
        avar = f"GWE/{ft}/AUXVAR" if api_target == "fmi" else "GWF/WINJ/AUXVAR"
        X = mf.get_value_ptr("GWE/X")
        tprod = [T0]
        times = [0.0]
        tend = mf.get_end_time()
        while mf.get_current_time() < tend - 1e-9:
            mf.prepare_time_step(mf.get_time_step())
            aux = mf.get_value_ptr(avar)          # re-fetch: arrays can be reallocated at period start
            aux[:] = tprod[-1] - dT                 # one aux variable (TEMP) for both layer entries
            for isol in (1, 2):
                mf.prepare_solve(isol)
                for _ in range(300):
                    if mf.solve(isol):
                        break
                else:
                    raise RuntimeError("no convergence")
                mf.finalize_solve(isol)
            mf.finalize_time_step()
            tprod.append(float(np.dot(w, X[nodes])))
            times.append(mf.get_current_time())
    finally:
        mf.finalize()
    times, tprod = np.array(times), np.array(tprod)
    np.savetxt(os.path.join(ws, "tprod.csv"), np.c_[times, tprod], delimiter=",", header="time_d,tprod_C")
    k = np.argmax(tprod < TTHR)
    if tprod[k] >= TTHR:
        tt = float("nan")
    else:
        tt = times[k - 1] + (TTHR - tprod[k - 1]) / (tprod[k] - tprod[k - 1]) * (times[k] - times[k - 1])
    return {"produced_temp_10yr_C": float(tprod[-1]), "time_below_11p5C_d": float(tt)}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
