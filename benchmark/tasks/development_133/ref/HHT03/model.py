"""HHT03 reference: largest cooling-doublet flow rate that keeps a neighbour's supply well within +1.5 K of
background after 5 years (iterative: bisection on Q). GWF-GWE, 2 layers. Units: m, days, J, degC.

The neighbour's water temperature is the flow-weighted temperature of its two screened cells (rates split
by layer transmissivity). Conversions: L/s x 86.4 = m3/d; K in m/s x 86400; W/m/K x 86400;
0.88 kJ/kg/K = 880 J/kg/K.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, DX = 1200.0, 800.0, 10.0
TOP, BOTM = 0.0, [-10.0, -25.0]
KH = [6.0e-5 * 86400.0, 3.0e-4 * 86400.0]       # 5.184, 25.92 m/d
H_W, H_E = 20.0, 18.2
POR, RHOS, CS = 0.27, 2650.0, 880.0
KTS_W, KTW_W = 2.9, 0.6
ALH, ATH = 3.0, 0.3
T0, TINJ = 12.0, 20.0
XE, XR, YD = 405.0, 555.0, 405.0          # company's extraction / reinjection wells
XN, YN = 805.0, 555.0                     # neighbour's supply well
QN = 3.0 * 86.4
DT_MAX = 1.5
TEND = 1825.0


def frac():
    t = np.array(KH) * -np.diff([TOP] + BOTM)
    return t / t.sum()


def run(ws, q_lps, dt=20.0, chd_in_ssm=True, wpk=86400.0, cs=CS, weighting="flow", scheme="tvd", dx=DX, kfac=1.0, qn=QN):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)
    f = frac()
    q = q_lps * 86.4
    cell = lambda x, y: (int(np.argmin(abs(yc - y))), int(np.argmin(abs(xc - x))))
    (ie, je), (ir, jr), (iN, jN) = cell(XE, YD), cell(XR, YD), cell(XN, YN)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=[k * kfac for k in KH], k33=[k * kfac / 10 for k in KH], icelltype=0)
    chd = [((k, r, 0), H_W, T0) for k in range(2) for r in range(nrow)] + \
          [((k, r, ncol - 1), H_E, T0) for k in range(2) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    wel = [((k, ie, je), -q * f[k], T0) for k in range(2)] + [((k, ir, jr), q * f[k], TINJ) for k in range(2)] + \
          [((k, iN, jN), -qn * f[k], T0) for k in range(2)]
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", stress_period_data=wel, pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-6,
                                outer_dvclose=1e-5, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, ath2=0.03, atv=0.03,  # ath2 fix 2026-10-01
                           ktw=KTW_W * wpk, kts=KTS_W * wpk)
    flopy.mf6.ModflowGwessm(gwe, sources=[("WEL", "AUX", "TEMP")] + ([("CHD", "AUX", "TEMP")] if chd_in_ssm else []))
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    T = gwe.output.temperature().get_data()
    w = f if weighting == "flow" else np.array([1.0, 0.0])      # alt: upper-layer cell only
    tn = float(np.dot(w, T[:, iN, jN]))
    te = float(np.dot(f, T[:, ie, je]))
    return tn, te


def solve(ws, lo=0.5, hi=60.0, tol=0.02, **kw):
    """bisection on Q (L/s) for T_neighbour(5 yr) - T0 = DT_MAX."""
    os.makedirs(ws, exist_ok=True)
    log = []
    g = lambda q: run(os.path.join(ws, "run"), q, **kw)
    tn_hi, _ = g(hi)
    log.append((hi, tn_hi))
    if tn_hi - T0 < DT_MAX:
        return {"max_rate_L_per_s": float("inf"), "log": log}
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        tn, te = g(mid)
        log.append((mid, tn))
        if tn - T0 > DT_MAX:
            hi = mid
        else:
            lo = mid
    qopt = 0.5 * (lo + hi)
    tn, te = g(qopt)
    log.append((qopt, tn))
    json.dump(log, open(os.path.join(ws, "bisection_log.json"), "w"))
    return {"max_rate_L_per_s": qopt, "extraction_temp_5yr_C": te, "neighbour_temp_5yr_C": tn}


if __name__ == "__main__":
    res = solve(os.path.join(HERE, "model"))
    ans = {k: res[k] for k in ("max_rate_L_per_s", "extraction_temp_5yr_C")}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(res)
