"""Verified GWF template (MF6 6.6.2, flopy 3.9). Copy and edit; do not import.

Units: meters and DAYS throughout (K in m/d, Q in m3/d, recharge in m/d, Ss in 1/m).
TDIS time_units is only a LABEL in MF6: it converts nothing (see details.md P4).
Pass EVERY array explicitly: flopy writes silent defaults for omitted ones
(k=1, strt=1, top=1, delr=delc=1, sy=0.15, ss=1e-5; details.md P11).

Modes (see SKILL.md §1 Choose table):
  "confined"    1D row, CHD left/right, icelltype=0          -> linear head profile
  "recharge"    same + RCH on every cell                      -> parabola h = lin + R x(L-x)/(2T)
  "ghb"         GHB (bhead, cond) left, CHD right             -> series resistance
  "unconfined"  1D row, icelltype=1, RCH (--rch, may be 0)    -> Dupuit: h^2 linear + R x(L-x)/K
  "well"        steady pumping well, CHD perimeter, graded grid -> Thiem between radii
  "theis"       transient pumping well, STO, graded grid      -> Theis drawdown

Run:  python gwf_template.py --mode confined --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
K = 10.0                        # m/d  (m/s * 86400)
# 1D modes: 101 columns of 10 m; CHD cell centres are 1000 m apart.
NCOL_1D, DELR_1D, DELC_1D = 101, 10.0, 1.0
H_LEFT_C, H_RIGHT_C = 15.0, 12.0   # confined heads (above TOP -> truly confined)
H_LEFT_U, H_RIGHT_U = 10.0, 5.0    # unconfined heads, measured from BOTM = 0
GHB_COND = 0.1                  # m2/d = K_bed * A_bed / thickness_bed
RCH = 1.0e-3                    # m/d (mm/d / 1000; mm/yr / 365000)
# Well modes: graded square grid, 10 m core cells, well in the central cell.
Q_WELL = -500.0                 # m3/d; PITFALL: pumping is NEGATIVE in MF6 WEL
H0 = 20.0                       # m, initial / perimeter head for well modes
SS, SY = 1.0e-5, 0.2            # 1/m, -
PERLEN, NSTP, TSMULT = 1.0, 40, 1.15   # theis: 1 d, geometric steps

SIM, GWF = "sim", "gwf"


def graded(d0: float = 10.0, ncore: int = 21, grow: float = 1.2, nout: int = 25) -> np.ndarray:
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)


def build(ws: Path, exe: str, mode: str, rch: float = RCH) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    transient = mode == "theis"
    per = [(PERLEN, NSTP, TSMULT)] if transient else [(1.0, 1, 1.0)]
    # PITFALL: time_units is a label. K, Q, RCH, perlen must already share one time unit.
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=per)
    # PITFALL: tighten inner_dvclose together with outer_dvclose (outer alone -> convergence failure).
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE" if mode != "unconfined" else "MODERATE",
                         outer_dvclose=1e-6, inner_dvclose=1e-8)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)

    if mode in ("well", "theis"):
        d = graded()
        n = d.size
        top, botm = 10.0, 0.0
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=top, botm=botm)
        flopy.mf6.ModflowGwfic(gwf, strt=H0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
        # PITFALL: "boundaries far away at H0" -> CHD on the map-edge perimeter
        # (rows 0/n-1, cols 0/n-1), not on a layer ("top"/"bottom" can mean either).
        edge = sorted({(0, i, j) for i in range(n) for j in (0, n - 1)} |
                      {(0, i, j) for j in range(n) for i in (0, n - 1)})
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, H0] for c in edge], pname="CHD-1")
        c = n // 2
        # PITFALL: the well-cell head is the Thiem head at r_eq ~ 0.20*dx (measured 0.199*dx for square cells), not the head in
        # the well bore. Report drawdown at radii, or correct to r_w with Thiem.
        # PITFALL: unconfined + large |Q| -> well cell dries, WEL silently delivers 0 (P8).
        # Remedy: newtonoptions="NEWTON" on the model + auto_flow_reduce=0.1 on WEL.
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, c, c), Q_WELL]], pname="WEL-1")
        if transient:
            # PITFALL: no STO package, or steady_state={0: True}, runs STEADY with no error.
            # Write transient={0: True} explicitly (it carries over to later periods).
            # PITFALL: unconfined layers need icelltype=1 in NPF AND iconvert=1 + sy in STO.
            flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, sy=SY, transient={0: True})
    else:
        unconf = mode == "unconfined"
        top = 20.0 if unconf else 10.0
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=NCOL_1D, delr=DELR_1D, delc=DELC_1D,
                                top=top, botm=0.0)
        hl, hr = (H_LEFT_U, H_RIGHT_U) if unconf else (H_LEFT_C, H_RIGHT_C)
        # PITFALL: strt below botm in an icelltype=1 cell stays dry forever (no rewetting by
        # default). Start at or above the expected water table; never rely on flopy's strt=1.0.
        flopy.mf6.ModflowGwfic(gwf, strt=hl)
        # PITFALL: "unconfined"/"water table" needs icelltype=1. icelltype=0 uses the
        # full top-botm thickness regardless of head and gives a different answer.
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1 if unconf else 0, k=K, save_specific_discharge=True,
                                save_saturation=True)
        # PITFALL: "left/right" = first/last COLUMN; "top/bottom" of a map = first/last ROW;
        # top/bottom of the aquifer = first/last LAYER. Ask if ambiguous.
        chd = [[(0, 0, NCOL_1D - 1), hr]]
        if mode == "ghb":
            flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, 0, 0), hl, GHB_COND]], pname="GHB-1")
        else:
            chd.append([(0, 0, 0), hl])
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
        if mode == "recharge" or (unconf and rch != 0.0):
            r = RCH if mode == "recharge" else rch
            # PITFALL: zoned recharge must be an ARRAY (one value per cell), never one scalar.
            flopy.mf6.ModflowGwfrcha(gwf, recharge=np.full((1, NCOL_1D), r), pname="RCH-1")

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           # PITFALL: without printrecord BUDGET the .lst has only one budget
                           # per stress period (its last step); early-time errors go unseen.
                           printrecord=[("BUDGET", "ALL")])
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="confined",
                    choices=["confined", "recharge", "ghb", "unconfined", "well", "theis"])
    ap.add_argument("--rch", type=float, default=RCH, help="unconfined mode recharge, m/d")
    ap.add_argument("--ws", default="gwf_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode, a.rch)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    h = sim.get_model(GWF).output.head().get_data()
    act = h[np.abs(h) < 1e29]
    print(f"mode={a.mode}  final head: min={act.min():.4f} max={act.max():.4f}")


if __name__ == "__main__":
    main()
