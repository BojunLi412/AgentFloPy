"""HTR06 reference: aquifer storage and recovery (ASR) cycle in a brackish confined aquifer.
Inject fresh water (60 mg/L Cl) for 120 d, store 30 d, recover at the same rate; report how long recovery can
continue before the recovered water reaches 250 mg/L Cl and the flow-weighted mean chloride of all water
recovered up to then.

Units: m, days, mg/L. 0.30 MGD = 0.30e6 US gal/d. Well screened in the middle 15 m (layer 2) only.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

L, D = 400.0, 5.0
TOPS = [40.0, 35.0, 20.0, 15.0]
KH, KV = 30.0, 3.0
SS = 1e-5
POR = 0.25
GRAD = 0.001
C_NATIVE, C_INJ = 1200.0, 60.0
Q_MGD = 0.30
MGD = 1e6 * 3.785411784e-3
T_INJ, T_STORE, T_REC = 120.0, 30.0, 240.0
THR = 250.0
FT = 0.3048
AL_FT, ATH_FT, ATV_FT = 6.5, 0.65, 0.065


def run(ws, d=D, dt=1.0, inj_ssm=True, q_m3d=None, screen="mid", time_from_start=False, disp_fac=FT):
    ws = Path(ws)
    q = Q_MGD * MGD if q_m3d is None else q_m3d
    n = int(L / d)
    xc = (np.arange(n) + 0.5) * d
    h0 = 60.0
    sim = flopy.mf6.MFSimulation(sim_name="asr", sim_ws=str(ws), exe_name=MF6)
    pdata = [(T_INJ, int(T_INJ / dt), 1.0), (T_STORE, int(T_STORE / dt), 1.0), (T_REC, int(T_REC / dt), 1.0)]
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=3, perioddata=pdata)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=0)
    flopy.mf6.ModflowGwfsto(gwf, ss=SS, iconvert=0, transient={0: True})
    hx = h0 - GRAD * (xc - xc[0])
    strt = np.broadcast_to(hx[None, None, :], (3, n, n)).copy()
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    chd = [((k, r, 0), hx[0], C_NATIVE) for k in range(3) for r in range(n)]
    chd += [((k, r, n - 1), hx[-1], C_NATIVE) for k in range(3) for r in range(n)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    rc = n // 2
    if screen == "mid":
        lays, frac = [1], [1.0]
    else:  # all three layers, split by transmissivity (= thickness here)
        lays, frac = [0, 1, 2], [5 / 25, 15 / 25, 5 / 25]
    wel = {0: [((k, rc, rc), q * f, C_INJ) for k, f in zip(lays, frac)],
           1: [],
           2: [((k, rc, rc), -q * f, 0.0) for k, f in zip(lays, frac)]}
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="ASR")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C_NATIVE)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    al, ath, atv = AL_FT * disp_fac, ATH_FT * disp_fac, ATV_FT * disp_fac
    flopy.mf6.ModflowGwtdsp(gwt, alh=al, alv=al, ath1=ath, ath2=atv, atv=ath, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("CHD-1", "AUX", "CONCENTRATION")]
    if inj_ssm:
        src.append(("ASR", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    tss = [ucn.get_ts((k, rc, rc)) for k in lays]
    times = tss[0][:, 0]
    crec = sum(f * t[:, 1] for f, t in zip(frac, tss))      # flow-weighted over screened layers
    t0 = T_INJ + T_STORE
    sel = times > t0 + 1e-9
    tr = times[sel] - t0
    cr = crec[sel]
    # value at the start of recovery (end of storage) for interpolation
    c_start = float(np.interp(t0, times, crec))
    tr = np.concatenate([[0.0], tr])
    cr = np.concatenate([[c_start], cr])
    t_thr = first_crossing(tr, cr, THR)
    # flow-weighted mean of recovered water up to t_thr (constant rate; end-of-step concentrations)
    stp = np.diff(tr)
    cs = cr[1:]
    full = tr[1:] <= t_thr
    vol = np.sum(stp[full])
    mass = np.sum(stp[full] * cs[full])
    j = np.argmax(~full)
    part = t_thr - tr[1:][full][-1] if full.any() else t_thr
    mass += part * np.interp(t_thr, tr, cr)
    vol += part
    cmean = mass / vol
    if time_from_start:
        t_thr += t0
    return {"recovery_days_to_250mg_L": float(t_thr), "mean_cl_recovered_mg_per_L": float(cmean)}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)
