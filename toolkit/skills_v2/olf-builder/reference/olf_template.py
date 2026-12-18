"""EXPERIMENTAL OLF (overland flow) template, written as TEXT (flopy 3.11 has no OLF classes); GWF side
(mode coupled) with flopy. Copy and edit; keep tools_olf.py importable (looked up next to this script,
then in skills_v2/olf-builder/).

STATUS: every mode verified on the MF6 NIGHTLY 6.9.0.dev0+67116fb (default --exe below when it exists).
The release MF6 6.8.1 (.bin/mf6) REFUSES OLF ("OLF is still under development", exit 2, details.md P13):
with it the input only parses.

Units: meters and DAYS. Manning n in s/m^(1/3) (SI); DFW TIME_CONVERSION 86400. ZDG and CDB IGNORE
TIME_CONVERSION (P1): ZDG rough = n/86400, CDB width x 86400 (tools_olf.zdg_rough / cdb_width).
Rain 50 mm/h = 1.2 m/d.

Modes (verified results, details.md "Verification"):
  plane       1-row plane, L = 100 m, S0 = 0.01, n = 0.03, rain 1.2 m/d for 2 h, ZDG outlet.
              outflow = rain*area (2e-11); depth vs KW at the downstream face 0.17-0.74 % (P17).
  rising      same plane from dry, 30 min at 5 s steps: t(50 % of equilibrium outflow) 7.421 min = KW.
  depression  15 x 15 bowl (4 m cells), rim with one CDB spill cell; 6 h rain, 1 d drainage:
              final ponded volume 481.963 vs 481.920 m3 below the spill (0.009 %).
  coupled     plane (50 x 4 x 2 m) over a 1-layer unconfined GWF, OLF6-GWF6 exchange, water table 0.35 m
              deep at the divide to 0.10 m above land at the toe (GWF CHD spring): infiltration upslope,
              exfiltration downslope; 6 h rain + 6 h recession; ATS time steps (P18).
  --grid disv2d  writes the plane / rising mode on DISV2D (identical results to DIS2D).

Run:  python olf_template.py --mode plane --ws /path/to/ws [--exe /path/to/mf6-nightly]
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

for _p in (Path(__file__).resolve().parent, Path(__file__).resolve().parents[1],
           Path(os.environ.get("OLF_SKILL_DIR", ".")), Path.cwd() / "skills_v2" / "olf-builder"):
    if (_p / "tools_olf.py").exists():
        sys.path.insert(0, str(_p))
        break
import tools_olf as T  # noqa: E402

OLF, GWF = "olf", "gwf"
NIGHTLY = Path(os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6"))))   # MF6 6.9.0.dev0+67116fb
DEFAULT_EXE = str(NIGHTLY) if NIGHTLY.exists() else "mf6"

# ---------------------------------------------------------------- surface (SI roughness, m, d)
MANNING_N = 0.03          # s/m^(1/3). PITFALL P1: needs DFW TIME_CONVERSION 86400 with TIME_UNITS DAYS
TIME_CONV = 86400.0       # PITFALL P1: omit it and DFW flow is 86400 x too small (plane: outflow 2.6 vs 120 m3/d);
                          # ZDG/CDB ignore it anyway: rough = n/86400, CDB width x 86400
S0 = 0.01                 # plane slope (-)
RAIN = 1.2                # m/d (= 50 mm/h). PITFALL P4: a rate in model units, applied to the full cell area

# ---------------------------------------------------------------- plane / rising
NCOL_P, DELR_P, DELC_P = 50, 2.0, 1.0     # L = 100 m, W = 1 m
PERLEN_P, NSTP_P = 2.0 / 24.0, 240        # 2 h, 30 s steps (KW equilibrium ~11 min)
PERLEN_R, NSTP_R = 0.5 / 24.0, 360        # 30 min, 5 s steps

# ---------------------------------------------------------------- depression
N_D, DEL_D = 15, 4.0
Z_CENTER, CURV, RIM = 0.5, 0.0005, 0.2    # z = Z_CENTER + CURV r^2 (+ RIM on the boundary except the spill)
RAIN_D = 0.6                              # m/d for 6 h
PER_D = [(0.25, 180, 1.0), (1.0, 240, 1.0)]

# ---------------------------------------------------------------- coupled
NCOL_C, DELR_C, DELC_C = 50, 4.0, 2.0     # L = 200 m, W = 2 m (DELR != area: P5 control)
K_GW, SY_GW, THICK = 1.0, 0.2, 10.0       # aquifer K (m/d), sy, thickness below land (m)
WT_TOP, WT_TOE = 0.35, -0.10              # initial water-table depth (m) at the divide / the toe (< 0: above land)
H_SPRING = 0.10                           # GWF CHD at the toe cell, m ABOVE land: upward groundwater discharge
BEDLEAK = 1.0                             # 1/d = K_bed / bed thickness. PITFALL P6: q = bedleak*area*(h_s - h_g), no RBOT
PER_C = [(0.25, 180, 1.0), (0.25, 180, 1.0)]  # rain on, rain off (nstp ignored under ATS)
# PITFALL P18: the exchange is stiff where a dry surface lies over a water table (fixed 2-min steps crash with
# 'forrtl: error (72): floating overflow' at bedleak 2). ATS: dt0, dtmin, dtmax, growth, cut on failure
ATS_C = (1.0e-4, 1.0e-6, 2.0 / 1440.0, 1.5, 5.0)


def plane_bottom(ncol, delr, s0=None):
    # v2.7: module globals are read at CALL time (s0=None -> S0), so a script that imports this template and sets
    # O.S0 = 0.015 gets that slope everywhere (step 2b ESW02: a default bound at import kept 0.010 for the land
    # while the ZDG outlet used 0.015: outflow -18 %)
    s0 = S0 if s0 is None else s0
    x = (np.arange(ncol) + 0.5) * delr
    return s0 * (ncol * delr - x)          # land surface, outlet cell lowest (> 0)


def _olf_files(ws, grid, bottom, strt, periods, outlets, nper, tdis_rows, dfw_kw=None, extra=()):
    """Write the OLF model (name file + packages). grid: ("dis2d", nrow, ncol, delr, delc) or
    ("disv2d", vertices, cell2d)."""
    if grid[0] == "dis2d":
        _, nrow, ncol, delr, delc = grid
        T.write_dis2d(ws, f"{OLF}.dis2d", nrow, ncol, delr, delc, bottom)   # PITFALL P11: BOTTOM = land surface
        dis = ("DIS2D6", f"{OLF}.dis2d", "dis")
    else:
        _, verts, cells = grid
        T.write_disv2d(ws, f"{OLF}.disv2d", verts, cells, bottom)          # PITFALL P11: clockwise vertices
        dis = ("DISV2D6", f"{OLF}.disv2d", "dis")
    T.write_dfw(ws, f"{OLF}.dfw", MANNING_N, **({"time_conversion": TIME_CONV} | (dfw_kw or {})))
    T.write_ic(ws, f"{OLF}.ic", strt)                  # PITFALL P2: STRT is a stage, dry = land surface
    T.write_sto(ws, f"{OLF}.sto", [True] * nper)       # PITFALL P3: storage = area * (stage - bottom), no floor
    T.write_list_package(ws, f"{OLF}.pcp", periods)
    pk = [dis, ("DFW6", f"{OLF}.dfw", "dfw"), ("IC6", f"{OLF}.ic", "ic"), ("STO6", f"{OLF}.sto", "sto"),
          ("PCP6", f"{OLF}.pcp", "pcp")]
    for ftype, rows in outlets:
        fn = f"{OLF}.{ftype[:-1].lower()}"
        T.write_list_package(ws, fn, {0: rows})
        pk.append((ftype, fn, ftype[:-1].lower()))
    pk += list(extra)
    T.write_oc(ws, f"{OLF}.oc", OLF)                   # PITFALL P14: STAGE FILEOUT / SAVE STAGE, not HEAD
    pk.append(("OC6", f"{OLF}.oc", "oc"))
    T.write_olf_nam(ws, OLF, pk)
    T.write_tdis(ws, tdis_rows)


def _disv_strip(ncol, delr, delc):
    """One-row strip as DISV2D: vertices row-major from the north-west corner, cells clockwise."""
    verts = [(j * delr, y) for y in (delc, 0.0) for j in range(ncol + 1)]
    cells = [((j + 0.5) * delr, 0.5 * delc, [j, j + 1, ncol + 1 + j + 1, ncol + 1 + j]) for j in range(ncol)]
    return verts, cells


_GLOBAL = object()          # "not given": read the module global at call time (time_conversion=None omits it)


def build(ws, mode, grid="dis2d", time_conversion=_GLOBAL, strt_as_depth=False, cfact_as_length=False,
          dfw_typo=False, zdg_tc=_GLOBAL, ats=True, bedleak=_GLOBAL):
    """Write all input files of one mode into ws. Returns a dict with the check_olf.py arguments.
    time_conversion / strt_as_depth / cfact_as_length / dfw_typo / zdg_tc exist for the selftest negative
    controls only (P1, P2, P5, parse gate; zdg_tc=1: ZDG/CDB written without the P1 compensation;
    ats=False / bedleak: fixed steps and a stiffer exchange, P18)."""
    time_conversion = TIME_CONV if time_conversion is _GLOBAL else time_conversion   # globals read at call time;
    zdg_tc = TIME_CONV if zdg_tc is _GLOBAL else zdg_tc                              # None = the negative control
    bedleak = BEDLEAK if bedleak is _GLOBAL else bedleak                             # without TIME_CONVERSION
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    dfw_kw = {"time_conversion": time_conversion}
    info = {"mode": mode, "check": []}

    if mode in ("plane", "rising"):
        bot = plane_bottom(NCOL_P, DELR_P)
        strt = np.zeros_like(bot) if strt_as_depth else bot.copy()   # PITFALL P2: stage, not depth
        if grid == "dis2d":
            g = ("dis2d", 1, NCOL_P, DELR_P, DELC_P)
            cid = [(0, j) for j in range(NCOL_P)]
        else:
            g = ("disv2d", *_disv_strip(NCOL_P, DELR_P, DELC_P))
            cid = list(range(NCOL_P))
        rain = {0: [(c, RAIN) for c in cid]}
        # PITFALL P9: ZDG width = the face width the water leaves through (DELC here), slope = S0 given
        # explicitly (MF6 does not compute it). PITFALL P1: ZDG IGNORES TIME_CONVERSION (it copies the
        # DFW factor before DFW reads it): give rough = n / TIME_CONV (else outflow /86400, outlet ponds)
        zdg = [(cid[-1], 0, DELC_P, S0, T.zdg_rough(MANNING_N, zdg_tc))]
        per, nstp = (PERLEN_P, NSTP_P) if mode == "plane" else (PERLEN_R, NSTP_R)
        _olf_files(ws, g, bot, strt, rain, [("ZDG6", zdg)], 1, [(per, nstp, 1.0)], dfw_kw)
        T.write_ims(ws)
        T.write_mfsim(ws, [("OLF6", f"{OLF}.nam", OLF)])
        opt = "--plane" if mode == "plane" else "--rising"
        info["check"] = [opt, repr(RAIN), repr(S0), repr(MANNING_N)]

    elif mode == "depression":
        n, d = N_D, DEL_D
        xc = (np.arange(n) + 0.5) * d
        X, Y = np.meshgrid(xc, xc[::-1])
        c = n * d / 2
        bot = Z_CENTER + CURV * ((X - c) ** 2 + (Y - c) ** 2)
        edge = np.zeros((n, n), bool)
        edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
        spill = (n // 2, n - 1)                 # east-edge midpoint: the only low point of the rim
        bot[edge] += RIM
        bot[spill] -= RIM
        strt = np.zeros_like(bot) if strt_as_depth else bot.copy()
        cells = [(i, j) for i in range(n) for j in range(n)]
        rain = {0: [(cc, RAIN_D) for cc in cells], 1: []}            # period 2: rain off
        # PITFALL P10: CDB = critical depth Q = width*d*sqrt(g d) with g in m/s2: CDB also IGNORES
        # TIME_CONVERSION (P1), so give width * TIME_CONV (Q is linear in width) or the pond never drains
        cdb = [(spill, 0, T.cdb_width(d, zdg_tc))]
        _olf_files(ws, ("dis2d", n, n, d, d), bot, strt, rain, [("CDB6", cdb)], len(PER_D), PER_D, dfw_kw)
        T.write_ims(ws)                         # PITFALL P20: INNER_MAXIMUM 1000 (flat pond drainage)
        T.write_mfsim(ws, [("OLF6", f"{OLF}.nam", OLF)])
        info["check"] = ["--depression", repr(float(bot[spill]))]
        info["v_dep"] = T.depression_volume(bot, np.full(bot.size, d * d), float(bot[spill]))

    elif mode == "coupled":
        import flopy
        bot = plane_bottom(NCOL_C, DELR_C)
        strt = np.zeros_like(bot) if strt_as_depth else bot.copy()
        cid = [(0, j) for j in range(NCOL_C)]
        rain = {0: [(c, RAIN) for c in cid], 1: []}
        zdg = [(cid[-1], 0, DELC_C, S0, T.zdg_rough(MANNING_N, zdg_tc))]
        exg = "olf.gwf.exg"
        _olf_files(ws, ("dis2d", 1, NCOL_C, DELR_C, DELC_C), bot, strt, rain, [("ZDG6", zdg)], len(PER_C), PER_C, dfw_kw)
        # ---- GWF with flopy (only its model files are kept; mfsim.nam / tdis / ims are ours)
        sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws))
        flopy.mf6.ModflowTdis(sim, nper=len(PER_C), perioddata=PER_C, time_units="DAYS", filename="sim.tdis")
        gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=NCOL_C, delr=DELR_C, delc=DELC_C,
                                top=bot, botm=bot - THICK)            # PITFALL P6: GWF top = OLF land surface
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K_GW, save_flows=True)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=SY_GW, ss=1e-5, transient={0: True})
        # water table 0.35 m deep at the divide rising to 0.10 m ABOVE land at the toe; GWF CHD 0.10 m above land
        # at the toe (a spring): infiltration upslope, sustained exfiltration downslope (PITFALL P19: the
        # exchange at the CHD cell is booked in GWF as FLOW-JA-FACE-CHD, not in the CHD row)
        wtd = WT_TOP + (WT_TOE - WT_TOP) * np.arange(NCOL_C) / (NCOL_C - 1)
        flopy.mf6.ModflowGwfic(gwf, strt=bot - wtd)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, NCOL_C - 1), float(bot[-1] + H_SPRING)]]})
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
        sim.write_simulation(silent=True)
        # PITFALL P5: cfact = intersection AREA (m2) for OLF, not a length/width as for CHF
        cf = DELR_C if cfact_as_length else DELR_C * DELC_C
        T.write_olfgwf(ws, exg, [((0, j), (0, 0, j), bedleak, cf) for j in range(NCOL_C)])
        T.write_tdis(ws, PER_C, ats=ATS_C if ats else None)
        T.write_ims(ws)
        # OLF model FIRST in the exchange; both models in ONE solution (numerical exchange)
        T.write_mfsim(ws, [("GWF6", f"{GWF}.nam", GWF), ("OLF6", f"{OLF}.nam", OLF)],
                      exchanges=[("OLF6-GWF6", exg, OLF, GWF)])
        info["check"] = ["--gwf", GWF]
    else:
        raise ValueError(f"unknown mode {mode}")

    if dfw_typo:
        p = ws / f"{OLF}.dfw"
        p.write_text(p.read_text().replace("TIME_CONVERSION", "TIME_CONVERSIONX"))
    return info


def run(ws, exe, verbose=True) -> int:
    """Run MF6 in ws. Returns its exit code (2 when a release build refuses OLF: P13)."""
    if os.sep in exe:
        exe = str(Path(exe).resolve())                 # MF6 runs inside ws: a relative path would break
    p = subprocess.run([exe], cwd=ws, capture_output=True, text=True)
    if verbose and T.develop_gate(ws):
        print("MF6 refused OLF: this is a RELEASE build (IDEVELOPMODE = 0). "
              + ("Static input parsed; only the gate stopped the run." if T.gate_only(ws) else
                 "There are also input errors: read the ERROR REPORT in mfsim.lst."))
    return p.returncode


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["plane", "rising", "depression", "coupled"])
    ap.add_argument("--ws", required=True)
    ap.add_argument("--exe", default=DEFAULT_EXE, help="MF6 with OLF (default: the nightly if present)")
    ap.add_argument("--grid", default="dis2d", choices=["dis2d", "disv2d"])
    a = ap.parse_args()
    info = build(a.ws, a.mode, grid=a.grid)
    rc = run(a.ws, a.exe)
    print(f"mode {a.mode}: MF6 exit code {rc}; check with:\n  python skills_v2/olf-builder/scripts/check_olf.py "
          f"{a.ws} {' '.join(info['check'])}")
    return 0 if rc == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
