"""Verified MAW (multi-aquifer well) template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout (K and hk_skin in m/d, rate in m3/d, radius in m).
The MAW radius is the RADIUS of the bore, not the diameter (details.md P3).
Pass EVERY array explicitly: flopy writes silent defaults for omitted ones (see gwf-builder P11).

Modes (see SKILL.md decision table):
  "thiem"       1 confined layer, one MAW, steady            -> well-bore head vs Thiem at r_w
                (--condeqn CUMULATIVE adds a filter-pack skin -> Thiem + skin loss)
  "multilayer"  aquifer / aquitard / aquifer with an ambient downward gradient, one MAW
                screened in layers 1 and 3; period 1 rate 0 (the idle well is a conduit),
                period 2 pumping                              -> per-layer flows sum to Q
  "headlimit"   unconfined layer, rate larger than the aquifer can give, NEWTON +
                rate_scaling                                  -> reduced rate, reported shortfall
  "transient"   1 confined layer, STO, 1 day of pumping      -> well-bore drawdown vs Theis at r_w

Run:  python maw_template.py --mode thiem --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
K = 10.0                        # m/d  (m/s * 86400)
Q_WELL = -500.0                 # m3/d; PITFALL: pumping is NEGATIVE, injection positive
RW = 0.1                        # m, well RADIUS (a "20 cm well" is RW = 0.1)
HK_SKIN, R_SKIN = 2.0, 0.5      # m/d, m: filter pack / damaged zone (CUMULATIVE, SKIN, MEAN only)
H0 = 20.0                       # m, initial / perimeter head of the 1-layer confined modes
SS = 1.0e-5                     # 1/m  (S = SS * 10 m = 1e-4)
PERLEN, NSTP, TSMULT = 1.0, 30, 1.2   # transient mode: 1 d, geometric steps
# multilayer mode
ML_TOP, ML_BOTM = 30.0, [20.0, 10.0, 0.0]
ML_K = [10.0, 0.001, 20.0]      # aquifer / aquitard / aquifer
ML_CHD = [40.0, 38.0, 36.0]     # far-field head per layer (downward gradient)
# headlimit mode
HL_TOP, HL_H0, HL_Q = 20.0, 10.0, -600.0   # 10 m saturated; 600 m3/d is more than it can give
PUMP_ELEV, SCALING_LEN = 1.0, 1.0          # rate falls to 0 as the well head drops to 1 m

SIM, GWF, MAW = "sim", "gwf", "MAW-1"


def graded(d0: float = 10.0, ncore: int = 11, grow: float = 1.3, nout: int = 15) -> np.ndarray:
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)          # 41 cells, ~2.3 km each side of the well


def build(ws: Path, exe: str, mode: str, condeqn: str = "THIEM") -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    if mode == "transient":
        per = [(PERLEN, NSTP, TSMULT)]
    elif mode == "multilayer":
        per = [(1.0, 1, 1.0), (1.0, 1, 1.0)]
    else:
        per = [(1.0, 1, 1.0)]
    # PITFALL: time_units is a label only; rate, K, hk_skin must already be per day.
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    newton = mode == "headlimit"
    # PITFALL: an over-pumped MAW does not dry quietly like WEL: it fails to converge (loud).
    # rate_scaling needs NEWTON here (Picard + rate_scaling also failed); head_limit works without it.
    flopy.mf6.ModflowIms(sim, complexity="MODERATE" if newton else "SIMPLE",
                         linear_acceleration="BICGSTAB", outer_maximum=200,
                         outer_dvclose=1e-6, inner_dvclose=1e-8)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True,
                               newtonoptions="NEWTON" if newton else None)

    d = graded()
    n = d.size
    c = n // 2
    if mode == "multilayer":
        nlay, top, botm = 3, ML_TOP, ML_BOTM
        k = np.array(ML_K)[:, None, None] * np.ones((nlay, n, n))
        strt, chd_h, icell = ML_CHD[1], ML_CHD, 0
    elif mode == "headlimit":
        nlay, top, botm, k, strt, chd_h, icell = 1, HL_TOP, [0.0], K, HL_H0, [HL_H0], 1
    else:
        nlay, top, botm, k, strt, chd_h, icell = 1, 10.0, [0.0], K, H0, [H0], 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=n, ncol=n, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icell, k=k, save_specific_discharge=True)
    edge = sorted({(L, i, j) for L in range(nlay) for i in range(n) for j in (0, n - 1)} |
                  {(L, i, j) for L in range(nlay) for j in range(n) for i in (0, n - 1)})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[e, chd_h[e[0]]] for e in edge], pname="CHD-1")
    if mode == "transient":
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, sy=0.2, transient={0: True})

    # ------------------------------------------------------------------ MAW
    # PITFALL: THIEM, SKIN and CUMULATIVE ignore scrn_top/scrn_bot (the whole cell is screened)
    # and THIEM ignores hk_skin/radius_skin. Only MEAN honours a partial screen.
    # PITFALL: SKIN is the skin loss ONLY (no cell-to-bore Thiem loss); use CUMULATIVE for
    # "Thiem + filter-pack skin".
    # PITFALL: RW must stay well below r_eq ~ 0.2*dx (here 2.0 m); RW >= r_eq is an error that
    # MF6 words as a skin problem, RW just below r_eq silently removes the well loss.
    if mode == "multilayer":
        layers = [0, 2]                                     # screened aquifers; aquitard not screened
    else:
        layers = [0]
    ce = condeqn if mode == "thiem" else "THIEM"
    # PITFALL: MAW strt must be >= well bottom (loud). In a transient run strt far from the aquifer
    # head makes a first-step pulse of well-bore storage flow; use the ambient head.
    maw_strt = strt
    pkg = [(0, RW, botm[-1], maw_strt, ce, len(layers), "pw1")]   # (ifno 0-based, radius, bottom, strt, condeqn, ngwfnodes, boundname)
    # PITFALL: one connection per cell unless MEAN; icon runs 0..ngwfnodes-1 (flopy adds 1).
    conn = [(0, icon, (L, c, c), top if L == 0 else botm[L - 1], botm[L], HK_SKIN, R_SKIN)
            for icon, L in enumerate(layers)]
    if mode == "multilayer":
        spd = {0: [(0, "rate", 0.0)],                       # idle well: still moves water L1 -> L3
               1: [(0, "rate", Q_WELL)]}
    elif mode == "headlimit":
        # PITFALL: the rate is REDUCED with no warning; compare the RATE budget term with HL_Q.
        spd = {0: [(0, "rate", HL_Q), (0, "rate_scaling", PUMP_ELEV, SCALING_LEN)]}
    else:
        spd = {0: [(0, "rate", Q_WELL)]}
    # PITFALL: flopy MAW obs ids are 0-BASED and flopy adds 1 when writing the file. (1,) observes
    # well 2 (silently wrong if it exists). Boundnames avoid the offset.
    obs = {f"{GWF}.maw.obs.csv": [("pw1_head", "head", "pw1"), ("pw1_rate", "rate", "pw1")] +
           [(f"pw1_c{icon + 1}", "maw", (0, icon)) for icon in range(len(layers))]}
    flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, nmawwells=1, packagedata=pkg, connectiondata=conn,
                            perioddata=spd, observations=obs, pname=MAW,
                            print_input=True, print_head=True, print_flows=True, save_flows=True,
                            # PITFALL: the well-bore head is NOT in gwf.hds (that is the cell head);
                            # it is in this file and in the "head" observation.
                            head_filerecord=f"{GWF}.maw.hds", budget_filerecord=f"{GWF}.maw.cbc",
                            mfrcsv_filerecord=f"{GWF}.maw.reduction.csv")

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])
    return sim


def read_maw(ws: Path, gwf: str = GWF):
    """Well-bore head and per-connection aquifer->well flows at the last saved time."""
    hw = flopy.utils.HeadFile(str(ws / f"{gwf}.maw.hds"), text="HEAD").get_alldata()[-1].ravel()
    cbc = flopy.utils.CellBudgetFile(str(ws / f"{gwf}.maw.cbc"), precision="double")
    g = cbc.get_data(text="GWF")[-1]               # node = well (1-based), node2 = GWF cell (1-based), q > 0 aquifer -> well
    rate = cbc.get_data(text="RATE")[-1]["q"]
    return hw, g, rate


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="thiem", choices=["thiem", "multilayer", "headlimit", "transient"])
    ap.add_argument("--condeqn", default="THIEM", choices=["THIEM", "CUMULATIVE"],
                    help="thiem mode only")
    ap.add_argument("--ws", default="maw_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    sim = build(ws, a.exe, a.mode, a.condeqn)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    hw, g, rate = read_maw(ws)
    shape = sim.get_model(GWF).modelgrid.shape
    lay = [np.unravel_index(int(n2) - 1, shape)[0] + 1 for n2 in g["node2"]]
    flows = ", ".join(f"L{L}: {q:.2f}" for L, q in zip(lay, g["q"]))
    print(f"mode={a.mode}  well-bore head={hw[0]:.4f} m  RATE={rate[0]:.2f} m3/d  "
          f"aquifer->well by layer [{flows}] (sum {g['q'].sum():.2f})")


if __name__ == "__main__":
    main()
