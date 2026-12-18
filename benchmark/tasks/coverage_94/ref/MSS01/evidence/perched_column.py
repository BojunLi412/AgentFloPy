"""Minimal evidence model for the mf6_behavior trap of MSS01 (MF6 6.8.1).

One column of three cells: upper sand (0 to -6 m, head fixed at -2.5 m), silt (-6 to -7.5 m), lower sand (-7.5 to -24 m,
head fixed at h_low). Steady state. When h_low is below the base of the silt (-7.5 m) the lower sand is unsaturated
under the silt, the pressure at the base of the silt is atmospheric and the seepage through the silt is
    q_phys = (h_up - z_base) / (resistance from the centre of the upper sand to the base of the silt),
independent of h_low.  MF6 result:
  * standard formulation, default: q is driven by (h_up - h_low)  -> too large
  * NEWTON:                        same as the default (and PERCHED together with NEWTON is refused with an error)
  * standard formulation + NPF PERCHED: q = q_phys (the head difference is taken to the bottom of the overlying cell)
  * standard formulation, default, convertible silt: once the computed silt head falls below the silt base the silt
    cell is switched off (HDRY) and never rewets: q = 0.
Run:  python perched_column.py   (writes perched_column_result.txt)"""
import sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries, DRAFT

KS, KT, KL = 6e-5, 2e-8, 2e-5          # vertical K of upper sand, silt, lower sand [m/s]
ELEV = [0.0, -6.0, -7.5, -24.0]
H_UP = -2.5


def run(h_low, perched=False, newton=False, silt_convertible=False):
    ws = scratch("MSS01", "evidence")
    sim = flopy.mf6.MFSimulation(sim_name="col", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-13, outer_maximum=500, no_ptcrecord="ALL",
                         inner_maximum=100, complexity="COMPLEX" if newton else "SIMPLE")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="col", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=1, ncol=1, delr=1.0, delc=1.0, top=ELEV[0], botm=ELEV[1:])
    flopy.mf6.ModflowGwfic(gwf, strt=[H_UP, -4.0, -6.5])
    kw = dict(icelltype=[1, 1 if silt_convertible else 0, 1], k=[KS, KT, KL], k33=[KS, KT, KL])
    if perched:
        kw["perched"] = True
    flopy.mf6.ModflowGwfnpf(gwf, **kw)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), H_UP), ((2, 0, 0), h_low)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="col.hds", budget_filerecord="col.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    try:
        run_mf6(ws)
    except RuntimeError as e:
        msg = [ln.strip() for ln in str(e).splitlines() if "ERROR" in ln.upper() and "REPORT" not in ln.upper()]
        return None, None, (msg[0] if msg else "run failed")
    h = flopy.utils.HeadFile(str(ws / "col.hds")).get_data().ravel()
    q = flopy.utils.CellBudgetFile(str(ws / "col.cbc")).get_data(text="CHD")[0]["q"][0]
    return q, h, ""


r_up = 0.5 * 6.0 / KS + 0.5 * 1.5 / KT           # centre of upper sand -> centre of silt
r_low = 0.5 * 1.5 / KT + 0.5 * 16.5 / KL         # centre of silt -> centre of lower sand
lines = [__doc__.split("Run:")[0], f"{'h_low':>7} {'case':34} {'q MF6 [m/s]':>13} {'q hand':>13}  heads (upper, silt, lower)"]
for h_low in (-6.5, -9.0, -12.0, -18.0):
    q_default = (H_UP - h_low) / (r_up + r_low)
    q_phys = (H_UP - ELEV[2]) / (r_up + 0.5 * 1.5 / KT) if h_low < ELEV[2] else q_default
    lines.append(f"{h_low:7.1f} hand: driven by lower head {'':10} {'':>13} {q_default:13.5e}")
    lines.append(f"{h_low:7.1f} hand: atmospheric at silt base {'':6} {'':>13} {q_phys:13.5e}")
    for name, kw in (("standard, default", {}), ("NEWTON", dict(newton=True)), ("standard + PERCHED", dict(perched=True)),
                     ("NEWTON + PERCHED", dict(newton=True, perched=True)),
                     ("standard, default, silt convertible", dict(silt_convertible=True)),
                     ("standard + PERCHED, silt convertible", dict(perched=True, silt_convertible=True))):
        q, h, msg = run(h_low, **kw)
        if q is None:
            lines.append(f"{h_low:7.1f} {name:34} {'--':>13} {'':>13}  {msg}")
        else:
            lines.append(f"{h_low:7.1f} {name:34} {q:13.5e} {'':>13}  {np.array2string(h, precision=3)}")
    lines.append("")
txt = "\n".join(lines)
Path(__file__).with_name("perched_column_result.txt").write_text(txt)
print(txt)
clean_binaries(DRAFT / "scratch" / "MSS01" / "evidence")
