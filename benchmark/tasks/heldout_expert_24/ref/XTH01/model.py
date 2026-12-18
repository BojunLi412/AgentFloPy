"""XTH01 reference: Calloway Works TCE pump-and-treat in a dual-domain (sand + silt-lens) aquifer.

GWF (steady regional flow + monthly WEL schedule) + GWT with MST + IST (linear sorption, first-order decay in all
phases and both domains), 2026-01-01 .. 2035-12-31.
Run:  python model.py   -> answer.json next to this file.  `build_run(ws, v)` takes variant switches.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import os
import shutil
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH01"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY, D0 = 800.0, 500.0, 10.0
TOP, BOT = 20.0, 8.0                       # aquifer 12 m thick, confined
K = 15.0
H_WEST, H_EAST = 30.0, 29.2
GPM = 3.785411784e-3 * 1440.0              # m3/d per US gpm (5.451)
# dual-domain data (tracer-test report, per unit volume of aquifer)
THETA_M, THETA_IM, F_IM = 0.18, 0.15, 0.35
RHO_S = 2.65                               # kg/L grain density
KD_M, KD_IM = 0.12, 0.45                   # L/kg (per mass of solids of that domain)
ZETA = 1.0e-3                              # 1/d, exchange per unit aquifer volume
HALF_LIFE_YR = 8.0
LAM = np.log(2.0) / (HALF_LIFE_YR * 365.25)
ALPHA_L, ALPHA_T = 5.0, 0.5
START = dt.date(2026, 1, 1)
NYEARS = 10
THRESH = 100.0

KEYS = ["influent_tce_end2026_ug_per_L", "influent_tce_end2030_ug_per_L", "tce_removed_2026_2030_kg",
        "days_to_influent_below_100_ug_per_L", "tce_remaining_end2030_kg"]


def domain_params(v: dict) -> dict:
    if v.get("per_aquifer_porosity"):
        # MT3DMS convention typed straight into MF6: porosities per aquifer volume, aquifer bulk density
        rb = (1.0 - THETA_M - THETA_IM) * RHO_S
        return dict(por_m=THETA_M, por_im=THETA_IM, rb_m=rb, rb_im=rb)
    por_m = THETA_M / (1.0 - F_IM)
    por_im = THETA_IM / F_IM
    if v.get("rb_aquifer_both"):
        rb = (1.0 - THETA_M - THETA_IM) * RHO_S          # aquifer dry bulk density used in both domains
        return dict(por_m=por_m, por_im=por_im, rb_m=rb, rb_im=rb)
    return dict(por_m=por_m, por_im=por_im, rb_m=(1.0 - por_m) * RHO_S, rb_im=(1.0 - por_im) * RHO_S)


def read_inputs():
    c0 = np.loadtxt(INP / "tce_mobile_dec2025_ugL.txt", comments="#")
    wells = {r["well"]: (float(r["x_m"]), float(r["y_m"])) for r in csv.DictReader(open(INP / "extraction_wells.csv"))}
    sched = [(dt.date.fromisoformat(r["start_date"]), dt.date.fromisoformat(r["end_date"]),
              float(r["EW-1_gpm"]), float(r["EW-2_gpm"])) for r in csv.DictReader(open(INP / "extraction_schedule.csv"))]
    return c0, wells, sched


def months():
    out = []
    for y in range(START.year, START.year + NYEARS):
        for m in range(1, 13):
            a = dt.date(y, m, 1)
            b = dt.date(y + (m == 12), m % 12 + 1, 1)
            out.append((a, b))
    return out


def rate_on(sched, day: dt.date):
    for a, b, q1, q2 in sched:
        if a <= day <= b:
            return q1, q2
    raise ValueError(day)


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    c0, wells, sched = read_inputs()
    ref = int(v.get("refine", 1))
    d = D0 / ref
    ncol, nrow = int(LX / d), int(LY / d)
    c0 = np.kron(c0, np.ones((ref, ref)))
    nstp = int(v.get("nstp", 3))
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    per = months()
    pdata = [(float((b - a).days), nstp, 1.0) for a, b in per]
    sim = flopy.mf6.MFSimulation(sim_name="cw", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(pdata), perioddata=pdata, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="cg")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=29.6)
    chd = [((0, i, 0), H_WEST) for i in range(nrow)] + [((0, i, ncol - 1), H_EAST) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: chd})
    wcell = {w: (0, int((LY - y) // d), int(x // d)) for w, (x, y) in wells.items()}
    wel = {}
    for ip, (a, b) in enumerate(per):
        q1, q2 = rate_on(sched, a)
        wel[ip] = [(wcell["EW-1"], -q1 * GPM), (wcell["EW-2"], -q2 * GPM)]
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL-1", stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])

    p = domain_params(v)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-5,
                                inner_dvclose=1e-7, rcloserecord=[1e-2, "strict"], outer_maximum=300,
                                inner_maximum=500)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=BOT)
    sorb = None if v.get("no_sorption_kw") else "linear"
    mst = dict(porosity=p["por_m"], bulk_density=p["rb_m"], distcoef=KD_M, first_order_decay=True,
               decay=LAM, decay_sorbed=LAM)
    if sorb:
        mst["sorption"] = sorb
    flopy.mf6.ModflowGwtmst(gwt, sorbate_filerecord="gwt.sorbate", **mst)
    ist = dict(porosity=p["por_im"], volfrac=F_IM, zetaim=ZETA, bulk_density=p["rb_im"], distcoef=KD_IM,
               first_order_decay=True, decay=LAM, decay_sorbed=LAM, cim_filerecord="gwt.cim",
               budgetcsv_filerecord="gwt.ist.csv",
               sorbate_filerecord="gwt.ist.sorbate")
    if sorb:
        ist["sorption"] = sorb
    if not v.get("cim_default"):
        ist["cim"] = c0
    flopy.mf6.ModflowGwtist(gwt, **ist)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "tvd"))
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_T)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           budgetcsv_filerecord="gwt.bud.csv",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed: " + " | ".join(buf[-6:]))
    return post(ws, gwf, gwt, wcell, p, d, v)


def post(ws, gwf, gwt, wcell, p, d, v) -> dict:
    ucn = gwt.output.concentration()
    cbc = gwf.output.budget()
    times = np.array(ucn.get_times())
    kk = ucn.get_kstpkper()
    cim_f = flopy.utils.HeadFile(str(ws / "gwt.cim"), text="CIM")
    infl, mass_rem_t = [], None
    removed = np.zeros(len(times))
    tprev = 0.0
    t2030 = float((dt.date(2031, 1, 1) - START).days)
    t2026 = float((dt.date(2027, 1, 1) - START).days)
    for it, (ks, kp) in enumerate(kk):
        t = times[it]
        dtt = t - tprev
        tprev = t
        c = ucn.get_data(kstpkper=(ks, kp))[0]
        q = cbc.get_data(kstpkper=(ks, kp), text="WEL")[0]
        qq = {}
        for r in q:
            n = r["node"] - 1
            qq[(int(n // c.shape[1]), int(n % c.shape[1]))] = -r["q"]
        q1, q2 = qq.get(wcell["EW-1"][1:], 0.0), qq.get(wcell["EW-2"][1:], 0.0)
        c1, c2 = c[wcell["EW-1"][1:]], c[wcell["EW-2"][1:]]
        if v.get("arith_mean"):
            cin = 0.5 * (c1 + c2) if (q1 > 0 and q2 > 0) else (c1 if q1 > 0 else c2)
        else:
            cin = (q1 * c1 + q2 * c2) / (q1 + q2)
        infl.append(cin)
        removed[it] = (q1 * max(c1, 0.0) + q2 * max(c2, 0.0)) * dtt     # ug/L * m3 = mg
    infl = np.array(infl)
    res = {}
    res["influent_tce_end2026_ug_per_L"] = float(np.interp(t2026, times, infl))
    res["influent_tce_end2030_ug_per_L"] = float(np.interp(t2030, times, infl))
    res["tce_removed_2026_2030_kg"] = float(removed[times <= t2030 + 1e-6].sum() / 1e6)
    if v.get("mass_as_ug"):
        res["tce_removed_2026_2030_kg"] /= 1000.0         # ug/L * m3 taken as ug instead of mg
    below = np.where(infl < THRESH)[0]
    if below.size and below[0] > 0:
        i = below[0]
        t0, t1, y0, y1 = times[i - 1], times[i], infl[i - 1], infl[i]
        res["days_to_influent_below_100_ug_per_L"] = float(t0 + (y0 - THRESH) * (t1 - t0) / (y0 - y1))
    else:
        res["days_to_influent_below_100_ug_per_L"] = float("nan")
    # mass remaining at end of 2030: mobile + immobile, dissolved + sorbed  (ug/L * m3 = mg)
    i30 = int(np.argmin(np.abs(times - t2030)))
    cm = ucn.get_data(kstpkper=kk[i30])[0]
    ci = cim_f.get_data(kstpkper=kk[i30])[0]
    vcell = d * d * (TOP - BOT)
    f = F_IM
    kd_m = 0.0 if v.get("no_sorption_kw") else KD_M
    kd_im = 0.0 if v.get("no_sorption_kw") else KD_IM
    m_mob = vcell * cm * ((1 - f) * p["por_m"] + (1 - f) * p["rb_m"] * kd_m)
    m_imm = vcell * ci * (f * p["por_im"] + f * p["rb_im"] * kd_im)
    if v.get("mass_mobile_dissolved_only"):
        res["tce_remaining_end2030_kg"] = float(np.sum(vcell * cm * (1 - f) * p["por_m"]) / 1e6)
    else:
        res["tce_remaining_end2030_kg"] = float((m_mob.sum() + m_imm.sum()) / 1e6)
    if v.get("mass_as_ug"):
        res["tce_remaining_end2030_kg"] /= 1000.0
    res["_influent"] = infl.tolist()
    res["_times"] = times.tolist()
    res["_cmin"] = float(ucn.get_alldata().min())
    return res


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 3) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2), "cmin", r["_cmin"])
    return r


if __name__ == "__main__":
    main()
