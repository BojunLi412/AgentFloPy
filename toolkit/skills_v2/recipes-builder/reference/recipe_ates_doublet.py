"""Recipe: seasonal ATES doublet (GWF + MAW x 2 + GWE + MWE), three years of operation.
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: a warm and a cold well 100 m apart in a 20 m aquifer (2 layers) with a weak regional gradient.
Summer: pump 500 m3/d from the cold well and inject it at 18 C into the warm well. Winter: the reverse,
injecting at 6 C into the cold well. Ambient 11 C. Answers: the extracted temperature of each well over
time, the energy stored in the aquifer (relative to 11 C) at the end of every season, and the thermal
recovery of the warm well.

Combines: gwf-builder (aquifer, CHD), maw-builder (two multi-layer MAW wells, rates by period P13, radius
P3), gwe-builder (units P1, IC P3, TVD P9, EST P4), gwe-adv-builder (MWE strt P3, injection temperature
P2, ktf units P1, feature T not in gwe.ucn P5). Combination pitfalls: recipes SKILL.md P9, P10.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. energy balance: the change of the energy stored in the aquifer, from gwe.ucn (sum V (rho c)_bulk dT),
     = the energy the wells add (MAW RATE x well temperature x rho_w c_w: injection at the set T, extraction
     at the MWE temperature) + the CHD exchange (GWE budget), over the whole run, <= 1 %
  2. the extracted temperature lies between the cold and warm injection temperatures and the warm well
     returns less energy than was injected into it (recovery < 1) - a physical bound
Check: python skills_v2/tools/check_all.py WS --pass "gwe:--tmin 6 --tmax 18" --pass "gwe_adv:--tmin 6 --tmax 18"

Units: m, d, J, C. Energy rates are J/d: J/d / 86400 = W (recipes P10). Run: python recipe_ates_doublet.py --ws WS --exe MF6
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import flopy
import numpy as np


def _tools() -> Path:
    env = os.environ.get("MF6_READ_DIR")
    cands = ([Path(env)] if env else []) + [p / "skills_v2" / "tools" for b in (Path(__file__).resolve(), Path.cwd())
                                            for p in (b, *b.parents)] + [Path(__file__).resolve().parents[2] / "tools"]
    for c in cands:
        if (c / "mf6_read.py").is_file():
            return c
    raise SystemExit("mf6_read.py not found: set MF6_READ_DIR=<repo>/skills_v2/tools")


sys.path.insert(0, str(_tools()))
from mf6_read import budget_term, feature_temperature, maw_flows  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d, J, C)
SPD = 86400.0
TOP, BOTM = 20.0, [10.0, 0.0]                  # 20 m aquifer in 2 layers (adiabatic top and base)
K, POROSITY = 20.0, 0.3
GRAD = 5.0e-4                                  # regional gradient (CHD west/east)
RHO_W, C_W, RHO_S, C_S = 1000.0, 4184.0, 2650.0, 880.0      # gwe P4: grain density, J/kg/C
KTW, KTS = 0.58 * SPD, 2.5 * SPD               # gwe P1: W/m/C x 86400 = J/d/m/C
KTF, FTHK = 1.5 * SPD, 0.1                     # gwe-adv P1/P7: well-bore grout conduction
ALPHA_L, ALPHA_T = 1.0, 0.1
T0, T_WARM, T_COLD = 11.0, 18.0, 6.0
Q, RW = 500.0, 0.1                             # m3/d per well, well RADIUS m
WELLS = {"warm": (-50.0, 0.0), "cold": (50.0, 0.0)}           # offsets from the grid centre
SEASON, NSTP, NYEARS = 182.5, 30, 3
SIM, GWF, GWE = "sim", "gwf", "gwe"
CHECK_ALL_ARGS = ["--pass", f"gwe:--tmin {T_COLD:g} --tmax {T_WARM:g}",
                  "--pass", f"gwe_adv:--tmin {T_COLD:g} --tmax {T_WARM:g}"]


def graded(d0=10.0, ncore=21, grow=1.3, nout=12):
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)            # 45 cells, ~1.5 km each side


def schedule():
    """[(season, warm rate, cold rate)] per stress period. PITFALL (maw P13): + = injection, - = pumping."""
    out = []
    for _ in range(NYEARS):
        out += [("summer", +Q, -Q), ("winter", -Q, +Q)]
    return out


def well_cells():
    d = graded()
    xc = np.cumsum(d) - d / 2
    c = d.size // 2
    out = {}
    for name, (dx, dy) in WELLS.items():
        j = int(np.argmin(np.abs(xc - (xc[c] + dx))))
        out[name] = (c, j)
    return out


def build(ws, exe, mwe_rate_temps="every"):
    """mwe_rate_temps: "every" (the injecting well's temperature in every period), or "first" (only in
    period 1; selftest negative control, recipes P9)."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    sch = schedule()
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(sch), perioddata=[(SEASON, NSTP, 1.0)] * len(sch))
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="MODERATE", outer_maximum=200,
                               outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    d = graded()
    n = d.size
    dis = dict(nlay=2, nrow=n, ncol=n, delr=d, delc=d, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    L = d.sum()
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, sy=0.2, transient={0: True})
    chd = [[(k, i, j), 30.0 + GRAD * L * (0.5 if j == 0 else -0.5), T0] for k in range(2) for i in range(n)
           for j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
    wc = well_cells()
    pkd, cd = [], []
    for w, name in enumerate(("warm", "cold")):
        i, j = wc[name]
        pkd.append((w, RW, BOTM[-1], 30.0, "THIEM", 2))
        cd += [(w, k, (k, i, j), TOP if k == 0 else BOTM[k - 1], BOTM[k], 0.0, 0.0) for k in range(2)]
    per = {kp: [(0, "rate", qw), (1, "rate", qc)] for kp, (_, qw, qc) in enumerate(sch)}
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", nmawwells=2, packagedata=pkd, connectiondata=cd, perioddata=per,
                            save_flows=True, print_flows=True,
                            head_filerecord=f"{GWF}.maw.hds", budget_filerecord=f"{GWF}.maw.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])

    # ---------------------------------------------------------- GWE + MWE
    imt = flopy.mf6.ModflowIms(sim, filename=f"{GWE}.ims", complexity="MODERATE", outer_maximum=200,
                               outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    gwe = flopy.mf6.ModflowGwe(sim, modelname=GWE, save_flows=True)
    sim.register_ims_package(imt, [GWE])               # after the GWF IMS (gwe P13)
    flopy.mf6.ModflowGwedis(gwe, **dis)                 # gwe P8: same DIS
    flopy.mf6.ModflowGweic(gwe, strt=T0)                # gwe P3: explicit ambient
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_T, ktw=KTW, kts=KTS)   # 2D: keep XT3D (gwe P11)
    flopy.mf6.ModflowGweest(gwe, porosity=POROSITY, density_water=RHO_W, heat_capacity_water=C_W,
                            density_solid=RHO_S, heat_capacity_solid=C_S)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD-1", "AUX", "TEMPERATURE")])
    # PITFALL (gwe-adv P2, recipes P9): an injecting MAW well enters at its MWE "rate" temperature; unset = 0 C.
    # The injecting well changes every season: set the temperature of each well in the period it injects.
    mper = {}
    for kp, (_, qw, qc) in enumerate(sch):
        if mwe_rate_temps == "first" and kp > 0:
            continue
        mper[kp] = [(0, "rate", T_WARM)] if qw > 0 else [(1, "rate", T_COLD)]
    # PITFALL (gwe-adv P3): MWE strt is the well's own IC (GWE ic never reaches it).
    flopy.mf6.ModflowGwemwe(gwe, pname="MWE-1", flow_package_name="MAW-1",
                            packagedata=[(0, T0, KTF, FTHK), (1, T0, KTF, FTHK)], mweperioddata=mper,
                            save_flows=True, print_flows=True, print_temperature=True,
                            temperature_filerecord=f"{GWE}.mwe.bin", budget_filerecord=f"{GWE}.mwe.cbc")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"{GWE}.ucn", budget_filerecord=f"{GWE}.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=GWF, exgmnameb=GWE)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def bulk_heat_capacity():
    return POROSITY * RHO_W * C_W + (1 - POROSITY) * RHO_S * C_S           # J/m3/C


def stored_energy(ws, t):
    """Energy in the aquifer relative to T0 (J) from gwe.ucn: sum V (rho c)_bulk (T - T0)."""
    d = graded()
    vol = np.outer(d, d)[None] * np.array([TOP - BOTM[0], BOTM[0] - BOTM[1]])[:, None, None]
    T = flopy.utils.HeadFile(str(Path(ws) / f"{GWE}.ucn"), text="TEMPERATURE", precision="double").get_data(totim=t)
    return float((vol * bulk_heat_capacity() * (T - T0)).sum())


def well_energy(ws):
    """Per saved step: (t, dt, energy rate added by the wells relative to T0, J/d), from MAW rates and MWE T."""
    times = np.array(maw_flows(ws, well=1, time="all")["time"])
    dt = np.diff(np.r_[0.0, times])
    rates = [np.asarray(maw_flows(ws, well=w, time="all")["rate"]) for w in (1, 2)]
    tw = [np.asarray(feature_temperature(ws, feature=w, time="all", package="MWE-1")[1]) for w in (1, 2)]
    e = np.zeros(times.size)
    for k in range(times.size):
        for w in (0, 1):
            q = rates[w][k]
            if q > 0:                      # injection at the set temperature
                tin = T_WARM if w == 0 else T_COLD
                e[k] += RHO_W * C_W * q * (tin - T0)
            else:                          # extraction at the well temperature (MWE)
                e[k] += RHO_W * C_W * q * (tw[w][k] - T0)
    return times, dt, e


def answer(ws):
    ws = Path(ws)
    sch = schedule()
    ans = {"season_end": [], "extracted_T_C": {}, "stored_energy_GJ": {}}
    t = 0.0
    for kp, (season, qw, qc) in enumerate(sch):
        t += SEASON
        lab = f"y{kp // 2 + 1}_{season}"
        ans["season_end"].append(lab)
        w = 2 if qw > 0 else 1                         # the extracting well this season (1-based)
        ans["extracted_T_C"][lab] = round(float(feature_temperature(ws, feature=w, time=t, package="MWE-1")), 3)
        ans["stored_energy_GJ"][lab] = round(stored_energy(ws, t) / 1e9, 3)
    # recovery of the warm well in the last year: energy extracted in winter / injected in summer (rel. T0)
    times, dt, _ = well_energy(ws)
    rate1 = np.asarray(maw_flows(ws, well=1, time="all")["rate"])
    tw1 = np.asarray(feature_temperature(ws, feature=1, time="all", package="MWE-1")[1])
    yr0 = (NYEARS - 1) * 2 * SEASON
    m_in = (times > yr0) & (times <= yr0 + SEASON)
    m_out = times > yr0 + SEASON
    e_in = float((RHO_W * C_W * rate1[m_in] * (T_WARM - T0) * dt[m_in]).sum())
    e_out = float((-RHO_W * C_W * rate1[m_out] * (tw1[m_out] - T0) * dt[m_out]).sum())
    ans["warm_well_recovery_last_year"] = round(e_out / e_in, 4)
    # PITFALL (recipes P10): report power in W (J/d / 86400), not J/d
    ans["mean_heating_power_last_winter_kW"] = round(e_out / SEASON / SPD / 1e3, 2)
    return ans


def cross_check(ws, ans):
    ws = Path(ws)
    res = []
    times, dt, e = well_energy(ws)
    t1 = times[-1]
    e_wells = float((e * dt).sum())
    # CHD exchange relative to T0: the GWE budget CHD term minus rho c Q T0 of the same water
    gwe_lst = ws / f"{GWE}.lst"
    e_chd = budget_term(gwe_lst, "CHD", 0.0, t1, package="SSM_CHD-1")
    q_chd = budget_term(ws / f"{GWF}.cbc", "CHD", 0.0, t1)
    e_chd_rel = e_chd - RHO_W * C_W * q_chd * T0
    de = stored_energy(ws, t1)
    resid = de - e_wells - e_chd_rel
    scale = float(np.abs(e * dt).sum())
    res.append(("energy balance: stored (gwe.ucn) = wells (MAW rate x T) + CHD", abs(resid) <= 0.01 * scale,
                f"stored {de / 1e9:.3f} GJ = wells {e_wells / 1e9:.3f} + CHD {e_chd_rel / 1e9:.3f} GJ; residual "
                f"{resid / 1e9:.4f} GJ ({resid / scale:.2%} of the {scale / 1e9:.1f} GJ moved)"))
    temps = list(ans["extracted_T_C"].values())
    ok = all(T_COLD - 1e-6 <= v <= T_WARM + 1e-6 for v in temps) and 0 < ans["warm_well_recovery_last_year"] < 1
    res.append(("bounds: extracted T in [T_cold, T_warm], 0 < recovery < 1", ok,
                f"T {min(temps):.2f}..{max(temps):.2f} C, recovery {ans['warm_well_recovery_last_year']:.3f}"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_ates")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    run(build(ws, a.exe))
    ans = answer(ws)
    cc = cross_check(ws, ans)
    ans["cross_checks"] = [{"name": n, "pass": bool(ok), "info": i} for n, ok, i in cc]
    (ws / "answer.json").write_text(json.dumps(ans, indent=2))
    print(json.dumps(ans, indent=2))
    for n, ok, i in cc:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {i}")
    sys.exit(0 if all(ok for _, ok, _ in cc) else 1)


if __name__ == "__main__":
    main()
