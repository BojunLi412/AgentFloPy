"""Verified time-varying-input template: TS, TAS, ATS, SPC/SPCA (MF6 6.8.1, flopy 3.11.0). Copy and edit.

Units: meters and DAYS (rates m3/d, recharge m/d, K m/d, concentrations g/m3 = mg/L).
TS / TAS times are SIMULATION times (0 = start of period 1), never period-relative (details.md P3).

Modes (see SKILL.md decision table):
  "wel"  2 wells; well 2 pumps a DAILY schedule given as a TS (STEPWISE / LINEAR / LINEAREND via --method),
         2 stress periods whose time steps (2.4 d, 2.571 d) do not line up with the daily series times
         -> pumped volume from the budget = exact integral of the series (not for LINEAREND, P1)
  "rch"  seasonal recharge in two zones as a TAS (RCHA READASARRAYS) over 360 d; a twin with 12 monthly
         stress periods is written to WS/ref -> same heads and volume (STEPWISE); LINEAR: trapezoid volume
  "chd"  1D strip, CHD head hydrograph (TS) at the west end and a RIV stage hydrograph (TS) at the east end
         -> the CHD cell head equals the series at the END of each step with LINEAREND (P2)
  "ats"  transient Theis well (10 d) with ATS in both periods (1 d + 9 d, so t = 1 d is a saved time);
         a fixed fine-step twin in WS/ref -> same drawdown with far fewer steps (P6)
  "spc"  1D GWF+GWT column, 2 injection wells; well 1 inflow concentration varies in time (TS in an SPC file
         read by SSM FILEINPUT), well 2 constant -> injected mass = integral of Q*C (P10, P11).
         --ats runs it with ATS + ADV ats_percel (P8)
Variants (negative controls and pitfall demos, --variant): "missing-spc-row" (spc: SPC row of well 2 left out),
  "no-percel" (spc --ats: ATS without ADV ats_percel), "coarse-ats" (ats: dtadj 2, dtmax 2).

Run:  python timeseries_template.py --mode wel --method LINEAR --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[1] / "tools"))             # skills_v2/tools: mf6_read
sys.path.insert(0, str(HERE.parent))                           # timeseries-builder: tools_timeseries
import mf6_read as R                                          # noqa: E402
import tools_timeseries as TS                                 # noqa: E402

SIM, GWF, GWT = "sim", "gwf", "gwt"

# ---------------------------------------------------------------- wel mode (m, d)
DAYS = 30
# PITFALL: TS values are given at SIMULATION times; with STEPWISE the value at t_i holds on [t_i, t_i+1)
# (the value at the last time is never used, P1), so give each day's rate at the START of the day.
WEL_T = np.arange(DAYS + 1, dtype=float)
WEL_Q = np.array([-100.0 if (d % 7) in (5, 6) else -400.0 for d in range(DAYS + 1)])   # weekday/weekend
WEL_Q[20:] *= 1.25                                                                   # +25 % from day 20
WEL_PER = [(12.0, 5, 1.0), (18.0, 7, 1.0)]       # dt 2.4 d and 2.571 d: not aligned with the daily series
WEL_CONST = -50.0
# ---------------------------------------------------------------- rch mode
RCH_MONTHLY_MM = np.array([90, 80, 60, 30, 10, 0, 0, 0, 10, 40, 70, 90], float)   # mm per 30-d month
RCH_ZONE_FACTOR = 2.0                                       # irrigated zone (east half) gets 2 x rain recharge
# ---------------------------------------------------------------- chd mode
CHD_T = [0.0, 5.0, 10.0, 20.0, 30.0]
CHD_H = [10.0, 12.0, 15.0, 11.0, 10.0]           # m, flood wave at the west boundary
RIV_T = [0.0, 10.0, 30.0]
RIV_H = [9.0, 9.5, 8.5]                          # m, river stage at the east end
# ---------------------------------------------------------------- ats mode (Theis)
T_AQ, S_AQ, Q_TH, H0 = 100.0, 1e-4, -500.0, 20.0
ATS_PER = [(1.0, 1, 1.0), (9.0, 1, 1.0)]         # PITFALL: nstp / tsmult are IGNORED in ATS periods (P5)
# (iperats 0-based in flopy, dt0, dtmin, dtmax, dtadj, dtfailadj)
ATS_ROWS = [(0, 1e-3, 1e-5, 0.25, 1.2, 5.0), (1, 1e-3, 1e-5, 0.25, 1.2, 5.0)]
ATS_ROWS_COARSE = [(0, 1e-3, 1e-5, 2.0, 2.0, 5.0), (1, 1e-3, 1e-5, 2.0, 2.0, 5.0)]
REF_PER = [(1.0, 100, 1.05), (9.0, 300, 1.0)]    # fixed fine steps (first dt 3.8e-4 d, last 0.03 d)
# ---------------------------------------------------------------- spc mode (1D column)
NCOL_C, POR, Q_INJ, PER_C = 50, 0.3, 0.3, 20.0
C_T, C_V = [0.0, 10.0, 20.0], [0.0, 10.0, 4.0]   # g/m3, inflow concentration of well 1 (LINEAR)
C_WELL2 = 2.0


def ims(sim, name="ims", **kw):
    a = dict(complexity="SIMPLE", outer_maximum=100, outer_dvclose=1e-8, inner_dvclose=1e-10,
             linear_acceleration="BICGSTAB", filename=f"{name}.ims")
    a.update(kw)
    return flopy.mf6.ModflowIms(sim, **a)


def oc_gwf(g):
    # PITFALL: save and print EVERY step: budget_term integrates step rates, and under ATS the saved times
    # are irregular (P7); FREQUENCY / LAST would leave steps out.
    flopy.mf6.ModflowGwfoc(g, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])


def square_model(sim, n=11, d=10.0, sto=True):
    g = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=20.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0, save_specific_discharge=True)
    if sto:
        flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=1e-5, sy=0.2, transient={0: True})
    edge = [(0, i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[e, 20.0] for e in edge], pname="CHD-1")
    return g


# ================================================================================ modes
def build_wel(ws, exe, method):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(WEL_PER), perioddata=WEL_PER)
    ims(sim)
    g = square_model(sim)
    # PITFALL: the TS name replaces the number in the row (a string). Names are case-insensitive
    # ("Pump_A" in the file, "PUMP_a" in the row ran); a misspelt name is a loud read error (P14).
    # Rows are given once (period 1) and carried forward: the TS link stays active in period 2.
    wel = flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, 5, 2), WEL_CONST], [(0, 5, 8), "pump"]]},
                                  pname="WEL-1", save_flows=True)
    # PITFALL: STEPWISE and LINEAR apply the time AVERAGE of the series over each step (volume exact);
    # LINEAREND applies the END-of-step value (volume +0.30 % over 0-30 d, -8.6 % over 2.4-19.7 d here, P1).
    # PITFALL: the series must cover [0, end of simulation]: a series that stops early or starts after 0
    # stops MF6 (P13). sfac multiplies every value (one per name: P15).
    wel.ts.initialize(filename="wel.ts", timeseries=list(zip(WEL_T, WEL_Q)),
                      time_series_namerecord="pump", interpolation_methodrecord=method)
    oc_gwf(g)
    return sim


def build_rch(ws, exe, method, twin=False):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    months = len(RCH_MONTHLY_MM)
    per = [(30.0, 3, 1.0)] * months if twin else [(30.0 * months, 3 * months, 1.0)]
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    ims(sim)
    g = square_model(sim)
    n = 11
    zone = np.ones((n, n))
    zone[:, n // 2:] = RCH_ZONE_FACTOR
    rate = RCH_MONTHLY_MM / 1000.0 / 30.0                       # mm per month -> m/d
    if twin:
        flopy.mf6.ModflowGwfrcha(g, recharge={k: zone * rate[k] for k in range(months)}, pname="RCH-1")
    else:
        # PITFALL: TAS needs READASARRAYS (ModflowGwfrcha); flopy warns "Time array series name ... not found"
        # until tas.initialize() runs: harmless. TAS allows STEPWISE and LINEAR only (LINEAREND stops MF6, P16).
        rch = flopy.mf6.ModflowGwfrcha(g, recharge="TIMEARRAYSERIES rchseries", pname="RCH-1")
        t = [30.0 * k for k in range(months + 1)]
        v = list(rate) + [rate[-1]]          # STEPWISE: month k holds on [30k, 30k+30); a last time at 360 d is needed
        rch.tas.initialize(filename="rch.tas", tas_array={tk: zone * vk for tk, vk in zip(t, v)},
                           time_series_namerecord="rchseries", interpolation_methodrecord=method)
    oc_gwf(g)
    return sim


def build_chd(ws, exe, method):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(30.0, 15, 1.0)])
    ims(sim)
    g = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    nc = 21
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=nc, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=1e-4, transient={0: True})
    # PITFALL: a head or stage is a STATE: LINEAREND gives the series value at the end of each step (what
    # the implicit solution represents); LINEAR gives the step AVERAGE, lagging a rising limb by half a step (P2).
    chd = flopy.mf6.ModflowGwfchd(g, stress_period_data={0: [[(0, 0, 0), "hwest"]]}, pname="CHD-1")
    chd.ts.initialize(filename="chd.ts", timeseries=list(zip(CHD_T, CHD_H)), time_series_namerecord="hwest",
                      interpolation_methodrecord=method)
    riv = flopy.mf6.ModflowGwfriv(g, stress_period_data={0: [[(0, 0, nc - 1), "stage", 50.0, 5.0]]}, pname="RIV-1")
    riv.ts.initialize(filename="riv.ts", timeseries=list(zip(RIV_T, RIV_H)), time_series_namerecord="stage",
                      interpolation_methodrecord=method)
    oc_gwf(g)
    return sim


def graded(d0=10.0, ncore=11, grow=1.3, nout=18):
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)


def build_ats(ws, exe, variant, ref=False):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    per = REF_PER if ref else ATS_PER
    tdis = flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    if not ref:
        rows = ATS_ROWS_COARSE if variant == "coarse-ats" else ATS_ROWS
        # PITFALL: one ATS row PER PERIOD; a period without a row runs its fixed nstp (P5). flopy iperats is
        # 0-based (written +1): iperats=1 puts the row on period 2 (P5).
        # PITFALL: dtadj must be 0 or >= 1 (0 = no growth: dt0 for the whole period); dt grows by dtadj only
        # while the solver converges in few outer iterations relative to outer_maximum (P6).
        flopy.mf6.ModflowUtlats(tdis, maxats=len(rows), perioddata=rows)
    ims(sim)
    d = graded()
    n, c = d.size, d.size // 2
    g = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=H0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=T_AQ / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=S_AQ / 10.0, transient={0: True})
    edge = [(0, i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[e, H0] for e in edge], pname="CHD-1")
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, c, c), Q_TH]], pname="WEL-1")
    oc_gwf(g)
    return sim


def build_spc(ws, exe, variant, use_ats):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    per = [(PER_C, 1 if use_ats else 20, 1.0)]
    tdis = flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=per)
    if use_ats:
        flopy.mf6.ModflowUtlats(tdis, maxats=1, perioddata=[(0, 0.1, 1e-3, 10.0, 2.0, 5.0)])
    ims(sim, "gwf")
    g = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    dis = dict(nlay=1, nrow=2, ncol=NCOL_C, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(g, **dis)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, NCOL_C - 1), 10.0] for i in range(2)], pname="CHD-1")
    # the WEL rows carry no concentration: SSM takes it from the SPC file below (by ROW number, P10)
    flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, 0, 0), Q_INJ], [(0, 1, 0), Q_INJ]]}, pname="WEL-1")
    oc_gwf(g)

    t = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(ims(sim, "gwt"), [GWT])
    flopy.mf6.ModflowGwtdis(t, **dis)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    # PITFALL: ATS ignores the transport Courant number unless ADV sets ats_percel (P8): without it dt grew
    # to 7.3 d (Courant 7.3) here.
    adv = dict(scheme="TVD")
    if use_ats and variant != "no-percel":
        adv["ats_percel"] = 1.0
    flopy.mf6.ModflowGwtadv(t, **adv)
    flopy.mf6.ModflowGwtdsp(t, alh=0.5, ath1=0.05)
    flopy.mf6.ModflowGwtmst(t, porosity=POR)
    # PITFALL: flopy fileinput rows are (pname, spc_filename[, "MIXED"]); writing ("WEL-1", "SPC6", ...) makes
    # flopy write 'SPC6 FILEIN SPC6 MIXED' (P18). A package can be in SOURCES (aux) or FILEINPUT, not both (P18).
    flopy.mf6.ModflowGwtssm(t, fileinput=[("WEL-1", "wel.spc")])
    # PITFALL: SPC rows are numbered by the WEL ROW (0-based bndno in flopy), not by cell; a WEL row with no
    # SPC row enters at C = 0 with no message (P10).
    rows = [(0, "CONCENTRATION", "cin")]
    if variant != "missing-spc-row":
        rows.append((1, "CONCENTRATION", C_WELL2))
    spc = flopy.mf6.ModflowUtlspc(t, filename="wel.spc", maxbound=2, perioddata={0: rows}, print_input=True)
    # PITFALL: a concentration multiplies Q: use LINEAR (step average, mass exact); LINEAREND over-counted
    # the mass by 1.25 % (P11).
    spc.ts.initialize(filename="spc.ts", timeseries=list(zip(C_T, C_V)), time_series_namerecord="cin",
                      interpolation_methodrecord="LINEAR")
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


# ================================================================================ summaries
def summary_wel(ws):
    cbc = ws / f"{GWF}.cbc"
    s = TS.read_ts(ws / "wel.ts")["PUMP"]
    out = []
    # PITFALL: budget rates are step averages: [t0, t1] must be step ENDS (here 2.4 and 19.714 d); an
    # interval that cuts steps ([5, 20]) is off by +2.4 % even though every step is exact (P9).
    for t0, t1 in ((0.0, DAYS), (2.4, 12.0 + 3 * 18.0 / 7), (5.0, 20.0)):
        # budget_term sums every step's rate x dt over [t0, t1] (OC BUDGET ALL), node 2 = well 2 only
        node = 5 * 11 + 8 + 1
        vb = R.budget_term(cbc, "WEL", t0, t1, package="WEL-1", node=node)
        ve = TS.series_integral(s, t0, t1)
        out.append(f"V[{t0:g},{t1:g}] budget={vb:.3f} series={ve:.3f} err={100 * (vb - ve) / ve:+.3f}%")
    return f"method={s.method}  " + "  ".join(out)


def summary_rch(ws):
    v = R.budget_term(ws / f"{GWF}.cbc", "RCHA", 0, 360)
    vr = R.budget_term(ws / "ref" / f"{GWF}.cbc", "RCHA", 0, 360)
    h = flopy.utils.HeadFile(str(ws / f"{GWF}.hds")).get_alldata()
    hr = flopy.utils.HeadFile(str(ws / "ref" / f"{GWF}.hds")).get_alldata()
    return (f"V_rch TAS={v:.3f} stress-periods={vr:.3f} diff={100 * (v - vr) / vr:+.3f}%  "
            f"max|dh| TAS vs SP={np.abs(h - hr).max():.2e} m")


def summary_chd(ws):
    h = flopy.utils.HeadFile(str(ws / f"{GWF}.hds"))
    s = TS.read_ts(ws / "chd.ts")["HWEST"]
    tt = h.get_times()
    hc = np.array([h.get_data(totim=t)[0, 0, 0] for t in tt])
    end = np.array([TS.value_at(s, t) for t in tt])
    i4 = int(np.argmin(np.abs(np.asarray(tt) - 4.0)))
    return (f"method={s.method}  CHD head at t=4 d: {hc[i4]:.4f} (series {TS.value_at(s, 4.0):.4f})  "
            f"max|h_chd - series(t_end of step)|={np.abs(hc - end).max():.4f} m")


def summary_ats(ws):
    import scipy.special as sp
    g = flopy.mf6.utils.MfGrdFile(str(ws / f"{GWF}.dis.grb")).modelgrid
    xc = g.xcellcenters[0]
    c = xc.size // 2
    x50 = xc[c] + 50.0 if abs(xc[c + 5] - xc[c] - 50) > 1e-6 else xc[c + 5]
    yc = g.ycellcenters[c, 0]
    out = {}
    for name, w in (("ats", ws), ("ref", ws / "ref")):
        tt, hh = R.series_at(w / f"{GWF}.hds", w / f"{GWF}.dis.grb", x50, yc)
        out[name] = (np.asarray(tt), H0 - np.asarray(hh))
    (ta, sa), (tr, sr) = out["ats"], out["ref"]
    m = ta >= 0.1
    err = np.abs(sa - np.interp(ta, tr, sr))[m]
    th = -Q_TH / (4 * np.pi * T_AQ) * sp.exp1(50.0**2 * S_AQ / (4 * T_AQ * ta[-1]))
    s1 = sa[np.argmin(np.abs(ta - 1.0))]
    return (f"steps ATS={ta.size} ref={tr.size}  s(50 m, 10 d) ATS={sa[-1]:.4f} ref={sr[-1]:.4f} "
            f"Theis={th:.4f}  max|ATS-ref| t>=0.1 d={err.max():.4f} m ({100 * err.max() / sr.max():.2f}% of s_max)  "
            f"s(50 m, t=1 d exactly saved)={s1:.4f}")


def summary_spc(ws):
    s = TS.read_ts(ws / "spc.ts")["CIN"]
    tend = PER_C
    m_lst = R.budget_term(ws / f"{GWT}.lst", "WEL", 0, tend, package="SSM_WEL-1")
    # PITFALL: the GWT cbc lumps ALL SSM terms (incl. CHD outflow) in one record: select the well nodes
    # (1 and NCOL_C + 1) or use the .lst with package='SSM_WEL-1' (P12)
    m_cbc = R.budget_term(ws / f"{GWT}.cbc", "SSM", 0, tend, node=[1, NCOL_C + 1])
    exact = Q_INJ * TS.series_integral(s, 0, tend) + Q_INJ * C_WELL2 * tend
    tt = TS.saved_times(ws / f"{GWT}.ucn")
    dts = np.diff(np.r_[0.0, tt])
    courant = dts.max() * Q_INJ / POR / 1.0
    return (f"mass in: budget={m_cbc:.4f} (lst {m_lst:.3f}) exact Q*intC={exact:.4f} "
            f"err={100 * (m_cbc - exact) / exact:+.3f}%  steps={tt.size} max Courant={courant:.2f}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="wel", choices=["wel", "rch", "chd", "ats", "spc"])
    ap.add_argument("--method", default=None, choices=["STEPWISE", "LINEAR", "LINEAREND"],
                    help="interpolation method (wel default LINEAR, rch STEPWISE, chd LINEAREND)")
    ap.add_argument("--variant", default="none",
                    choices=["none", "missing-spc-row", "no-percel", "coarse-ats"])
    ap.add_argument("--ats", action="store_true", help="spc mode: adaptive time stepping")
    ap.add_argument("--ws", default="ts_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    if a.mode == "wel":
        run(build_wel(ws, a.exe, a.method or "LINEAR"))
        line = summary_wel(ws)
    elif a.mode == "rch":
        run(build_rch(ws, a.exe, a.method or "STEPWISE"))
        run(build_rch(ws / "ref", a.exe, "STEPWISE", twin=True))
        line = summary_rch(ws)
    elif a.mode == "chd":
        run(build_chd(ws, a.exe, a.method or "LINEAREND"))
        line = summary_chd(ws)
    elif a.mode == "ats":
        run(build_ats(ws, a.exe, a.variant))
        run(build_ats(ws / "ref", a.exe, a.variant, ref=True))
        line = summary_ats(ws)
    else:
        run(build_spc(ws, a.exe, a.variant, a.ats))
        line = summary_spc(ws)
    print(f"mode={a.mode} variant={a.variant}  {line}")


if __name__ == "__main__":
    main()
