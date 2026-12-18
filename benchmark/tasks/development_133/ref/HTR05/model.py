"""HTR05 reference: calibrate Kd and the degradation half-life of desethylatrazine (DEA) to monitoring-well
data downgradient of an infiltration pond, then predict when the supply well first exceeds 0.5 ug/L.

Units: m, days, ug/L (any consistent mass unit works for a linear problem; Kd in m3/kg with rho_b in kg/m3).
Pond infiltration 0.6 in/d over the pond footprint; pond water 40 ug/L DEA since 2016-04-01 (t = 0).
Degradation acts on dissolved and sorbed DEA. Fit: least squares on concentrations at the sample dates
(t in days after 2016-04-01), parameters log(Kd) and log(half-life).
The synthetic "field data" were generated once (make_obs) with a 2-day time step and rounded to
3 significant figures; they are listed verbatim in the task text and in obs.json.
"""
import json
from datetime import date
from pathlib import Path

import numpy as np
import flopy
from scipy.optimize import least_squares
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, LY, B = 700.0, 300.0, 15.0
H_W, H_E = 30.0, 27.2
POR = 0.32
RHOB = 1700.0
POND = (80.0, 120.0, 130.0, 170.0)
INFIL_IN_D = 0.6
C_POND = 40.0
T0 = date(2016, 4, 1)
SAMPLE_DATES = [date(2017, 10, 12), date(2018, 9, 20), date(2019, 4, 3), date(2019, 10, 16), date(2020, 6, 9),
                date(2021, 3, 30), date(2022, 5, 18), date(2023, 8, 22), date(2024, 10, 2)]
MW2 = (230.0, 155.0)
SW = (430.0, 150.0, 30.0)
THR = 0.5
TEND = 15.0
AL, AT = 6.0, 0.6
KD_TRUE, THALF_TRUE_YR = 0.35, 2.2          # used only by make_obs()


def sample_days(dates=None):
    return np.array([(d - T0).days for d in (dates or SAMPLE_DATES)], float)


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 22.0)
    k[(X > 150) & (X < 330) & (Y > 185)] = 7.0
    k[(X > 300) & (X < 520) & (Y < 175) & (Y > 115)] = 45.0
    return k


def sim_run(ws, kd_l_kg, thalf_yr, d=10.0, dt=10.0, infil_m_d=None, sorbed=True, tend=TEND, pond_cnc=False):
    ws = Path(ws)
    infil_m_d = INFIL_IN_D * 0.0254 if infil_m_d is None else infil_m_d
    lam = np.log(2) / (thalf_yr * YEAR)
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    sim = flopy.mf6.MFSimulation(sim_name="dea", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(tend * YEAR, int(round(tend * YEAR / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kfield(xc, yc), icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, 0.0) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    x0, x1, y0, y1 = POND
    cells = [(r, c) for r in range(nrow) for c in range(ncol) if x0 < xc[c] < x1 and y0 < yc[r] < y1]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, r, c), infil_m_d, C_POND) for r, c in cells],
                            auxiliary=["CONCENTRATION"], pname="POND")
    rs, cs = int((LY - SW[1]) // d), int(SW[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, rs, cs), -SW[2] * GPM)], pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd_l_kg * 1e-3,
                            first_order_decay=True, decay=lam, decay_sorbed=lam if sorbed else 0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("POND", "AUX", "CONCENTRATION"), ("CHD-1", "AUX", "CONCENTRATION")])
    if pond_cnc:  # trap: pond treated as fixed-concentration cells
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, r, c), C_POND) for r, c in cells])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    rm, cm = int((LY - MW2[1]) // d), int(MW2[0] // d)
    tm = ucn.get_ts((0, rm, cm))
    tsw = ucn.get_ts((0, rs, cs))
    return tm[:, 0], tm[:, 1], tsw[:, 1]


def make_obs():
    t, cm, _ = sim_run(HERE / "obs_truth", KD_TRUE, THALF_TRUE_YR, d=10.0, dt=2.0, tend=9.0)
    vals = np.interp(sample_days(), t, cm)
    obs = [{"date": d.isoformat(), "dea_ug_per_L": float(f"{v:.3g}")} for d, v in zip(SAMPLE_DATES, vals)]
    (HERE / "obs.json").write_text(json.dumps(obs, indent=1))
    return obs


def load_obs():
    obs = json.loads((HERE / "obs.json").read_text())
    days = np.array([(date.fromisoformat(o["date"]) - T0).days for o in obs], float)
    return days, np.array([o["dea_ug_per_L"] for o in obs])


def run(ws, day_offset=0.0, x0=(np.log(0.2), np.log(1.5)), **kw):
    ws = Path(ws)
    days, cobs = load_obs()
    days = days + day_offset
    cache = {}

    def resid(p):
        kd, th = float(np.exp(p[0])), float(np.exp(p[1]))
        t, cm, _ = sim_run(ws / "fit", kd, th, tend=9.0, **kw)
        r = np.interp(days, t, cm) - cobs
        cache[tuple(p)] = r
        return r

    sol = least_squares(resid, np.array(x0), diff_step=0.01, xtol=1e-5, ftol=1e-10, max_nfev=80)
    kd, th = float(np.exp(sol.x[0])), float(np.exp(sol.x[1]))
    t, _, csw = sim_run(ws / "predict", kd, th, **kw)
    tc = first_crossing(t, csw, THR) / YEAR
    rec = {"kd_fitted_L_per_kg": kd, "half_life_fitted_yr": th, "supply_well_exceeds_0p5ug_yr": tc}
    (ws / "fit_report.json").write_text(json.dumps({**rec, "rms_resid": float(np.sqrt(np.mean(sol.fun ** 2))),
                                                    "nfev": int(sol.nfev)}, indent=2))
    return rec


if __name__ == "__main__":
    import sys
    if "--make-obs" in sys.argv:
        print(make_obs())
    else:
        ans = run(HERE / "sim")
        (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
        print(ans)
