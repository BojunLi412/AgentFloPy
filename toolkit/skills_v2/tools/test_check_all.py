"""Test of tools/check_all.py on every template mode and every negative control of every skill.

1. Builds the workspaces: each skill's scripts/selftest.py with its keep option (template modes
   + negative controls), tools/regress_templates.py --keep for gwf/gwt/gwe/prt (no selftest), and
   fixes/: models that reproduce shared-check false alarms fixed on 2026-09-30 (build_fixes).
2. Runs check_all.py on each workspace, with default options only (plus --pass for the cases in
   CASES that need an analytical option or an --allow-* flag), and checks:
     - valid template mode:  0 FAIL lines and exit code 0 ([WARN] / [INFO] / [SKIP] lines are allowed);
     - negative control:     exit code 1 and a [FAIL] line containing the expected text;
     - warn control:         a consistency issue that is not an error by itself (e.g. inputs the user
                             may have specified so): a [WARN] line containing the expected text, no
                             FAIL needed (verdict FLAGGED);
     - max_warn cases:       at most N [WARN] lines of the named check script (noise regression).
   A FAIL on a valid template that matches KNOWN_FALSE_ALARMS (a bug of an individual check script,
   not of check_all) is reported but tolerated, unless --strict.
3. Layout tests: several simulations under one folder, a simulation that was never run, the
   registry (every skills_v2/*-builder/scripts/check_*.py is in check_all.REGISTRY), and template
   consistency (uzf uzt mode: GWT porosity = STO sy).

Every workspace the builders produce must be listed in CASES: a new template mode or negative
control shows up as UNLISTED until it is added here.

Usage:
  python skills_v2/tools/test_check_all.py --exe .bin/mf6 [--work DIR] [--reuse] [--jobs 2] [--strict] [-v]
    --work DIR  build the workspaces here and keep them (default: a temp dir, deleted at the end)
    --reuse     with --work: do not rebuild folders that already exist
Exit code 1 if any case does not behave as expected.
"""

from __future__ import annotations

import argparse
import fnmatch
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

sys.dont_write_bytecode = True
TOOLS = Path(__file__).resolve().parent
SKILLS = TOOLS.parent
CHECK_ALL = TOOLS / "check_all.py"
ENV = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")

# MF6 develop/nightly build for CHF / OLF (scripts/get_mf6_develop.sh); the release .bin/mf6 refuses both models
DEVELOP = Path(os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6"))))

# keep options of each selftest ({d} = the folder to keep the workspaces in); default: --keep {d}
SELFTEST_KEEP = {
    "maw": ["--root", "{d}", "--keep"],
    "uzf": ["--work", "{d}", "--keep"],
    "hfb": ["--root", "{d}", "--keep"],
    "ist": ["--root", "{d}", "--keep"],
    "csub": ["--root", "{d}", "--keep"],
    # CHF / OLF (EXPERIMENTAL) run only on a develop/nightly MF6; the later --exe overrides the release one
    "chf": ["--keep", "{d}", "--exe", str(DEVELOP), "--require-run"],
    "olf": ["--keep", "{d}", "--exe", str(DEVELOP), "--require-run"],
}
NEEDS_DEVELOP = ("chf", "olf")       # skipped (with a note) when DEVELOP does not exist

# Known false alarms of individual check scripts on VALID templates with default options.
# (workspace glob, check script, text of the [FAIL] line, why it is a false alarm)
# These are check-script bugs to fix in the script, not in check_all. Remove an entry once fixed
# (the test prints "no longer seen" for entries that did not occur).
KNOWN_FALSE_ALARMS = [   # all fixed on 2026-09-30 (inactive cells, UZF dry-by-design, round-off budgets)
]


@dataclass
class Case:
    expect: str                      # "pass", "fail" or "warn" (flagged by a [WARN] line, no FAIL needed)
    passes: list = field(default_factory=list)       # --pass values for check_all
    must: list = field(default_factory=list)         # texts that must appear in [FAIL]/[WARN] lines (negative control)
    why: str = ""
    max_warn: dict = field(default_factory=dict)     # {check script: most [WARN] lines allowed} (noise regression)


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m                      # dataclasses need the module registered
    spec.loader.exec_module(m)
    return m


def cases(work: Path) -> dict[str, Case]:
    """Expected behaviour of every workspace, keyed by its path below WORK."""
    P = lambda *a, **k: Case("pass", *a, **k)                         # noqa: E731
    F = lambda passes, must, why="": Case("fail", passes, must, why)  # noqa: E731
    W = lambda passes, must, why="": Case("warn", passes, must, why)  # noqa: E731,F841
    c: dict[str, Case] = {}
    # ---- gwf/gwt/gwe/prt: regress_templates.py workspaces
    for m in ("confined", "recharge", "ghb", "unconfined", "unconfined_rch0", "well", "theis"):
        c[f"regress/gwf/{m}"] = P()
    for m in ("chd_aux", "cnc", "plume", "well"):
        c[f"regress/gwt/{m}"] = P()
    for m in ("chd_aux", "ctp", "ic_zone", "well", "esl", "conduction"):
        c[f"regress/gwe/{m}"] = P()
    for m in ("point", "capture", "weaksink", "multilayer"):
        for cp in ("fmi", "exchange"):
            c[f"regress/prt/{m}_{cp}"] = P()
    # regress negative controls (analytical options, so they go through --pass)
    ws = work / "regress/gwf/theis"
    if (ws / "gwf.dis.grb").exists():
        import flopy
        T = load(SKILLS / "gwf-builder/reference/gwf_template.py", "_t_gwf")
        g = flopy.mf6.utils.MfGrdFile(str(ws / "gwf.dis.grb")).modelgrid
        b = float(g.top.ravel()[0] - g.botm.ravel()[0])
        c["regress/gwf/theis#T*1.1"] = F([f"gwf:--theis {T.Q_WELL} {1.1 * T.K * b} {T.SS * b} {T.H0} 20 50 100 "
                                          "--tmin 0.01"], ["Theis drawdown"], "Theis with T off by 10 %")
    c["regress/gwe/well#mix100"] = F(["gwe:--mix 100"], ["flux-weighted mix"], "mix point the front has not reached")
    # ---- maw
    for m in ("thiem", "thiem_condeqn_CUMULATIVE", "multilayer", "transient"):
        c[f"maw/ws_mode_{m}"] = P()
    c["maw/ws_mode_headlimit"] = F([], ["rate delivered = rate requested"], "head-limited well without --allow-reduction")
    c["maw/ws_mode_headlimit#allow"] = P(["maw:--allow-reduction"])
    c["maw/ws_mode_thiem#T*0.9"] = F(["maw:--thiem 90 50"], ["well-bore head vs Thiem"], "Thiem with T off by 10 %")
    # ---- sfr
    for m in ("single", "riv", "network", "depletion", "sft"):
        c[f"sfr/{m}"] = P()
    c["sfr/ctrl_no_time_conversion"] = F([], ["Manning time conversion"], "no TIME_CONVERSION (P1)")
    c["sfr/ctrl_no_sft"] = F([], ["stream leakage carries solute"], "losing stream in GWT without SFT (P10)")
    # ---- lak
    for m in ("vertical", "horizontal", "transient", "lkt", "perched_default"):
        c[f"lak/{m}"] = P()
    c["lak/xfail_rain_volume"] = F([], ["lake depth"], "rainfall as m3/d (P7)")
    c["lak/xfail_strt_depth"] = F([], ["strt"], "strt given as a depth (P5)")
    c["lak/xfail_implicit_perched"] = F([], ["LAK-1 package budget"], "IMPLICIT perched lake (P10)")
    c["lak/xfail_lkt_no_ucn"] = W([], ["concentration + budget files"], "LKT without concentration file (P12): a "
                                  "missing output, not a model error -> WARN")
    # ---- uzf
    for m in ("column", "et", "hillslope", "uzt"):
        c[f"uzf/{m}"] = P()
    c["uzf/neg_no_newton"] = F([], ["applied infiltration reached UZF"], "no Newton, stacked column")
    c["uzf/neg_rch_twice"] = F([], ["no RCH package next to UZF"], "RCH on top of UZF")
    c["uzf/neg_sy"] = W([], ["STO sy == thts - thtr"], "STO sy != thts - thtr (P4): problems may state sy and the "
                        "water contents separately -> WARN")
    try:
        U = load(SKILLS / "uzf-builder/reference/uzf_template.py", "_t_uzf")
        kw = " ".join(repr(v) for v in (U.FINF_C, U.VKS, U.THTR, U.THTS, U.EPS + 0.5, U.TOP_C - U.WT_C))
        c["uzf/neg_eps_in_kw"] = F([f"uzf:--kw {kw}"], ["wetting-front arrival vs kinematic wave"], "wrong eps in --kw")
    except Exception as e:                                             # noqa: BLE001
        print(f"  (uzf template not loadable: {e})")
    # ---- disv (each workspace also holds a DIS twin in ref/: check_all checks it as a 2nd simulation)
    for m in ("uniform", "refined", "refined-handmade", "voronoi", "triangle"):
        c[f"disv/{m}"] = P()
    c["disv/triangle-noxt3d"] = F([f"disv:--ref {work / 'disv/triangle-noxt3d/ref'} --exclude-r 50"],
                                  ["heads vs reference", "XT3D"], "triangles without XT3D vs DIS twin")
    c["disv/missing-hanging"] = F([], ["no missing hanging vertices"], "coarse cell omits its hanging vertex")
    c["disv/ccw"] = F([], ["vertices clockwise"], "counter-clockwise cell")
    # ---- buy
    for m in ("henry", "wedge", "convect_ra100", "convect_ra30", "vsc", "vsc_off"):
        c[f"buy/{m}"] = P()
    c["buy/NEG_henry_no_sea_ssm"] = F([], ["SSM lists GHB-1"], "sea GHB missing from SSM (P3)")
    c["buy/NEG_henry_fw_equiv_heads"] = F([], ["head constant with depth"], "freshwater-equivalent sea heads (P6)")
    c["buy/NEG_henry_mxiter2"] = F([], ["MXITER"], "solution-group MXITER 2 (P13)")
    # ---- gwe-adv (check_gwe_adv runs on every GWE model)
    for m in ("sfe", "mve", "lke", "mwe", "uze"):
        c[f"gwe-adv/{m}"] = P()
    c["gwe-adv/sfe#mixing"] = P(["gwe_adv:--mixing"])
    c["gwe-adv/ctrl_ktf_watts"] = F([], ["ktf in J/d/m/C"], "streambed ktf in W/m/C (P1)")
    c["gwe-adv/ctrl_no_inflow_temp"] = F([], ["every inflow has a temperature"], "SFE INFLOW without T (P2)")
    c["gwe-adv/ctrl_lake_evaporation"] = F([], ["temperatures within"], "lake evaporation, latent heat only (P6)")
    c["gwe-adv/ctrl_uzf_without_uze"] = F([], ["has its GWE package"], "UZF without UZE (P4)")
    # ---- mvr (mve: SFE step 1 starts from an empty channel, a WARN of check_gwe_adv, gwe-adv P15)
    for m in ("well", "uzf", "drn", "lak", "mvt", "mve"):
        c[f"mvr/{m}"] = P()
    c["mvr/xfail_factor_rate"] = F([], ["FACTOR values are fractions"], "a rate given as FACTOR (P1)")
    c["mvr/xfail_wel_row"] = F([], ["same WEL/DRN/RIV/GHB row"], "WEL list reordered, mover reused (P5)")
    c["mvr/xfail_mvt_no_lkt"] = F([], ["SFT/LKT/MWT/UZT"], "MVT without LKT (P9)")
    c["mvr/xfail_mve_no_sfe"] = F([], ["SFE/LKE/MWE/UZE"], "MVE without SFE (P9)")
    # ---- disu (dis2disu, pinchout, layered hold a DIS twin in ref/: check_all checks it as a 2nd simulation)
    for m in ("dis2disu", "pinchout", "quadtree", "quadtree-explicit", "quadtree-xt3d", "quadtree-nognc", "nested",
              "layered"):
        c[f"disu/{m}"] = P()
    c["disu/dis2disu#ref"] = P([f"disu:--ref {work / 'disu/dis2disu/ref'} --ref-tol 1e-6"])
    c["disu/layered-top0"] = F([f"disu:--ref {work / 'disu/layered/ref'} --exclude-r 50 --ref-tol 0.01"],
                               ["heads vs reference"], "upper layer left at 80 m vs 10 m DIS twin (P5)")
    c["disu/pinch-noconnect"] = F([], ["every node connected to the nodes below it"], "pinched cells not connected (P2)")
    c["disu/gnc-alpha-x4"] = F([], ["GNC 0 < sum(alpha) < 1"], "GNC weights x4 (P3)")
    c["disu/gnc-swap-nm"] = F([], ["GNC ghost node in the coarser cell n"], "GNC n and m swapped (P3)")
    c["disu/hwva-vertical-width"] = F([], ["vertical HWVA = footprint overlap area"], "vertical HWVA = width (P1)")
    c["disu/cl12-horizontal-x2"] = F([], ["CL12 = centre-to-face distance"], "CL12 = centre distance (P7)")
    c["disu/angldegx-swapped"] = F([], ["ANGLDEGX = outward face normal"], "ANGLDEGX 90/270 swapped (P8)")
    c["disu/area-one"] = F([], ["AREA = cell polygon area"], "AREA = 1 (P6)")
    c["disu/ja-1based"] = F([], ["IAC/JA structure"], "JA passed 1-based: MF6 stops (P15)")
    c["disu/wel-2tuple"] = F([f"disu:--ref {work / 'disu/dis2disu/ref'} --ref-tol 1e-6"], ["heads vs reference"],
                             "WEL cellid (2, 159) written as node 3 (P10)")
    # ---- hfb (disv: one expected check_disv "XT3D off" WARN, hfb-builder P9)
    hs = "hfb:--series 20 10 1000 10 0.002"
    for m in ("series", "partial-lowk", "partial", "multilayer-lowk", "multilayer", "disv"):
        c[f"hfb/ws_mode_{m}"] = P()
    c["hfb/ws_mode_series#series"] = P([hs])
    c["hfb/ws_mode_disv#series"] = P([hs])
    c["hfb/ws_mode_partial#ref"] = P([f"hfb:--ref {work / 'hfb/ws_mode_partial-lowk'}"])
    c["hfb/ws_mode_series_hydchr_0p001"] = F([hs], ["series: flux through the wall"], "K passed as hydchr (P2)")
    c["hfb/ws_mode_disv_xt3d"] = F([], ["XT3D: barrier faces orthogonal"], "XT3D + HFB on triangles (P9)")
    c["hfb/ws_mode_series_hydchr_m1p5"] = F([], ["negative hydchr multiplier"], "hydchr -1.5 multiplier (P1)")
    # ---- ist (src modes: the vadose layer is dry by design -> gwf:--allow-dry)
    pulse = "ist:--thm 0.2 --thim 0.1 --zeta 0.005 --mim 10 1 --pulse 10"
    sorb = "ist:--rhob 1600 --decay-im 0.02 0.01 --mim 10 1"
    back = "ist:--cim0 1 --mim 10 0"
    dry = "gwf:--allow-dry"
    for m in ("pulse", "sorbdecay", "backdiff", "kinetic", "compare", "compare_variant_noflow"):
        c[f"ist/ws_mode_{m}"] = P()
    for m in ("src", "src_variant_highest_saturated"):
        c[f"ist/ws_mode_{m}"] = P([dry])
    c["ist/ws_mode_pulse#mim"] = P([pulse])
    c["ist/ws_mode_src#point"] = P([dry, "ist:--mdot 1000 --point 30.5 15.25 40.5 15.25 30.5 17.25"])
    c["ist/ws_mode_pulse_variant_bulk_porosity"] = F([pulse], ["bulk mobile porosity"], "bulk porosities typed in (P1)")
    c["ist/ws_mode_pulse_variant_zeta_seconds"] = F([pulse], ["IST zetaim = intended --zeta"], "zetaim in 1/s (P3)")
    c["ist/ws_mode_pulse_variant_zeta_k"] = F([pulse], ["IST zetaim = intended --zeta"], "alpha/theta_im as zetaim (P3)")
    c["ist/ws_mode_sorbdecay_variant_ist_decay0"] = F([sorb], ["IST decay = intended --decay-im"], "IST decay 0 (P4)")
    c["ist/ws_mode_sorbdecay_variant_rho_split"] = F([sorb], ["bulk_density = aquifer rho_b"], "density pre-split (P5)")
    c["ist/ws_mode_backdiff_variant_no_cim"] = F([back], ["IST cim = intended --cim0"], "immobile cim not set (P6)")
    c["ist/ws_mode_src_variant_kg"] = F([dry, "ist:--mdot 1000"], ["SRC rate = intended --mdot"], "1 kg/d typed as 1 (P9)")
    c["ist/ws_mode_src_variant_dry_src"] = F([dry], ["mass in = rate x time"], "SRC in a dry cell (P14)")
    # ---- csub (check_gwf --expect transient counts the CSUB storage terms)
    terz = "csub:--terzaghi 1e-5 1e-3 4 5 5"
    for m in ("coarse", "nodelay", "delay", "subsidence"):
        c[f"csub/ws_mode_{m}"] = P()
    c["csub/ws_mode_coarse#stress_transient"] = P(["csub:--stress-path", "gwf:--expect transient"])
    c["csub/ws_mode_delay#terzaghi"] = P([terz, "gwf:--expect transient"])
    c["csub/ws_mode_delay_ndelaycells_3"] = F([terz], ["delay interbed vs Terzaghi"], "ndelaycells 3 (P11)")
    c["csub/ws_mode_delay_pcs0_2"] = F([], ["no positive pcs0 under HEAD_BASED"],
                                       "HEAD_BASED pcs0 +2 = a no-op, overconsolidated is -2 (P1; bench3 MSP02)")
    c["csub/ws_mode_delay#thick"] = F(["csub:--terzaghi 1e-5 1e-3 20 1 5"], ["delay interbed vs Terzaghi"],
                                      "Terzaghi with the total thickness as one bed")
    c["csub/ws_mode_delay#kv_ms"] = F(["csub:--terzaghi 1.157e-10 1e-3 4 5 5"], ["delay interbed vs Terzaghi"],
                                      "Terzaghi with kv in m/s (P15)")
    # ---- iterate (check_iterate gets --no-check-all from check_all: check_all runs on the final model itself)
    for m in ("drawdown", "drawdown_confined", "plume", "stream", "calib1", "calib2", "calib2_linear", "sensitivity"):
        c[f"iterate/{m}"] = P()
    c["iterate/xfail_drawdown_nocheck"] = F([], ["every run terminated normally"], "convergence failures ignored (P1)")
    c["iterate/xfail_drawdown_cellcentre"] = F([], ["recomputed from the final model"], "cell-centre constraint (P7)")
    c["iterate/xfail_drawdown_nowrite"] = F([], ["outputs change when the parameters change"], "set_data without write (P8)")
    c["iterate/xfail_plume_naive"] = F([], ["constraint active at the answer"], "bisection over a non-monotone range (P4)")
    c["iterate/xfail_calib2_nonid"] = F([], ["parameters identifiable"], "observations in zone 1 only (P9)")
    c["iterate/xfail_sensitivity_loose"] = F([], ["FD steps change outputs"], "FD step below the solver closure (P2)")
    # ---- exchange (each workspace also holds a single-model twin in ref/: check_all checks it as a 2nd simulation)
    for m in ("split", "split-xt3d", "lgr-plain", "lgr-gnc", "lgr-xt3d", "lgr-linear-gnc", "lgr-linear-xt3d", "transport",
              "gwe", "splitter"):
        c[f"exchange/{m}"] = P()
    c["exchange/split#ref"] = P([f"exchange:--ref {work / 'exchange/split/ref'} --ref-tol 1e-6"])
    c["exchange/transport#ref"] = P([f"exchange:--ref {work / 'exchange/transport/ref'} --ref-tol 1e-6"])
    c["exchange/lgr-gnc#ref"] = P([f"exchange:--ref {work / 'exchange/lgr-gnc/ref'} --exclude-r 50 --ref-tol 0.005 --gnc on"])
    c["exchange/swap"] = F([], ["cells active and sharing a face"], "cellids of the two models swapped (P1)")
    c["exchange/hwva-x10"] = F([], ["HWVA = face width"], "HWVA x 10 (P2)")
    c["exchange/cl-centre"] = F([], ["CL1/CL2 = centre-to-face"], "CL1 = CL2 = centre distance (P2)")
    c["exchange/ihc0"] = F([], ["IHC matches the geometry"], "IHC 0 on a horizontal face (P2)")
    c["exchange/row-missing"] = F([], ["every face between the two models has an exchange row"], "row left out (P2)")
    c["exchange/lgr-parent-idomain1"] = F([], ["no active cells of gwf_p and gwf_c overlap"], "parent active under the child (P4)")
    c["exchange/lgr-linear-plain"] = F([f"exchange:--ref {work / 'exchange/lgr-linear-plain/ref'} --ref-tol 1e-6"],
                                       ["head vs reference"], "coarse-fine faces without GNC/XT3D (P3)")
    # v2.6.3: MF6 never uses XORIGIN / YORIGIN when solving: the child left at 0 is an INFO line (the rows are judged
    # where they place it), no longer a FAIL (step 2b ESP03: identical seam flow with and without the origin)
    c["exchange/lgr-noxorigin"] = P()
    c["exchange/lgr-cdist-offset"] = F([], ["CDIST = centre distance"], "flopy Lgr cdist with an offset origin (P7)")
    c["exchange/gwt-noexg"] = F([], ["GWT-GWT exchange mirrors GWF-GWF"], "GWT models without GWT-GWT exchange (P5)")
    c["exchange/gwt-upstream"] = F([], ["ADV_SCHEME = the models' ADV scheme"], "GWT-GWT exchange UPSTREAM vs TVD (P6)")
    c["exchange/gwe-noexg"] = F([], ["GWE-GWE exchange mirrors GWF-GWF"], "GWE models without GWE-GWE exchange (P5)")
    c["exchange/splitter-nofix"] = F([], ["ADV_SCHEME = the models' ADV scheme"], "split_multi_model output as written (P17)")
    c["exchange/separate-ims"] = F([], ["both models in one solution"], "two GWF models in two IMS: MF6 stops (P11)")
    c["exchange/lgr-gnc-cg"] = F([], ["normal termination"], "GNC with CG: MF6 stops (P14)")
    # ---- timeseries
    for m in ("wel_STEPWISE", "wel_LINEAR", "rch_STEPWISE", "rch_LINEAR", "chd_LINEAREND", "ats", "spc", "spc_ats"):
        c[f"timeseries/{m}"] = P()
    c["timeseries/ats#ref"] = P([f"timeseries:--ref {work / 'timeseries/ats/ref'} --report-times 1 10"])
    c["timeseries/xfail_wel_LINEAREND"] = F([], ["integral of the series"], "LINEAREND pumping rate (P2)")
    c["timeseries/xfail_spc_missing_row"] = F([], ["has an SPC concentration"], "SPC row missing: enters at C = 0 (P10)")
    c["timeseries/xfail_spc_ats_no_percel"] = F([], ["Courant number under ATS"], "ATS without ATS_PERCEL (P8)")
    c["timeseries/xfail_ats_coarse"] = F([f"timeseries:--ref {work / 'timeseries/xfail_ats_coarse/ref'}"],
                                         ["heads vs fixed-step reference"], "coarse ATS vs fixed steps")
    c["timeseries/ats#report_t2"] = F(["timeseries:--report-times 2"], ["is a saved time"], "report time not saved (P7)")
    # ---- reactive (workspaces ws_<template args>; the loud control leaves an abnormally terminated run)
    lin = "reactive:--column 5 1 --rhob 1987.5 --kd 1e-4"
    both = "reactive:--column 5 1 --steady 1 --halflife 20 20"
    for m in ("linear", "decay_both", "decay_aq", "freundlich", "zero", "langmuir", "chain", "chain_api"):
        c[f"reactive/ws_mode_{m}"] = P()
    c["reactive/ws_mode_linear#column"] = P([lin])
    c["reactive/ws_mode_decay_both#steady"] = P([both])
    c["reactive/ws_mode_decay_aq#lam"] = P(["reactive:--column 5 1 --steady 1 --lam 0.0346574 0"])
    c["reactive/ws_mode_freundlich#front"] = P(["reactive:--front 1 --sp2 0.5"])
    c["reactive/ws_mode_zero#batch"] = P(["reactive:--batch"])
    c["reactive/ws_mode_langmuir#batch"] = P(["reactive:--batch --kd 0.5 --sp2 0.01"])
    c["reactive/ws_mode_chain#yield"] = P(["reactive:--yield 1"])
    c["reactive/ws_mode_linear_variant_particle_density"] = F([lin], ["MST bulk_density = intended"], "grain density (P2)")
    c["reactive/ws_mode_linear_variant_kd_lkg"] = F([lin], ["MST distcoef = intended"], "Kd in L/kg as m3/kg (P1)")
    c["reactive/ws_mode_decay_both_variant_inv_halflife"] = F([both], ["MST decay = intended"], "lambda = 1/t_half (P6)")
    c["reactive/ws_mode_decay_aq_variant_both_keywords"] = F([], ["one decay order only"], "both decay keywords (P7)")
    c["reactive/ws_mode_decay_both_variant_no_keyword"] = F([], ["decay rates are used"], "decay without keyword (P8)")
    c["reactive/ws_mode_decay_both_variant_central"] = F([], ["decayed mass <= mass available"], "CENTRAL undershoot (P10)")
    c["reactive/ws_mode_freundlich_variant_big_dt"] = F([], ["Courant v dt / dx <= 1"], "Freundlich with Courant 8 (P15)")
    c["reactive/ws_mode_freundlich_variant_few_outer"] = F([], ["normal termination"], "2 outer iterations: MF6 stops (P19)")
    c["reactive/ws_mode_zero_variant_gs_volumetric"] = F(["reactive:--batch"], ["batch: every cell vs the batch ODE"],
                                                         "zero-order decay_sorbed in g/m3/d (P9)")
    c["reactive/ws_mode_langmuir_variant_sp2_swap"] = F(["reactive:--kd 0.5 --sp2 0.01"], ["MST sp2 = intended"],
                                                        "Langmuir distcoef/sp2 swapped (P4)")
    c["reactive/ws_mode_langmuir_variant_sbar_mgkg"] = F(["reactive:--sp2 0.01"], ["MST sp2 = intended"],
                                                         "Langmuir capacity in mg/kg (P3)")
    c["reactive/ws_mode_chain_variant_lag"] = F(["reactive:--yield 1"], ["SRC follows the PREVIOUS step"],
                                                "chain source lags one step (P11)")
    c["reactive/ws_mode_chain_variant_no_sorbed_source"] = F(["reactive:--yield 1"], ["DECAY-AQUEOUS only"],
                                                             "chain source without sorbed decay (P12)")
    c["reactive/ws_mode_chain_api_variant_no_writeback"] = F([], ["SRC mass applied = input rate x time"],
                                                             "API rates not written back (P13)")
    # ---- props (each mode also holds its twins as further simulations)
    for m in ("tvk", "tvs", "arrays", "grid", "obs", "demo_tvk_k_only"):
        c[f"props/{m}"] = P()
    c["props/xfail_tvs_no_sto_block"] = F([], ["has no STO PERIOD"], "TVS without an STO period block (P3)")
    c["props/xfail_tvs_integration"] = F([], ["storage-change integration"], "TVS integration on (P4)")
    c["props/xfail_rcha_no_irch"] = F([], ["recharge applied"], "RCHA onto inactive top cells (P6)")
    c["props/xfail_evt_negdepth"] = F([], ["extinction depth <= 0"], "EVTA depth -3 (P10)")
    c["props/xfail_chdg_fill0"] = F([], ["no-data"], "CHDG no-boundary written as 0 (P11)")
    c["props/xfail_rivg_no_stage"] = F([], ["some arrays at 3.0e30"], "RIVG stage 3e30, cond set (P12)")
    c["props/xfail_obs_digits4"] = F([], ["differ from the binary output"], "OBS DIGITS 4 (P20)")
    c["props/xfail_obs_no_boundary"] = F([], ["3.0e30 at every time"], "riv obs off the river (P21)")
    # ---- recipes (CHECK_ALL_ARGS of each recipe; dict-valued ones per sub-simulation)
    try:
        for name in RECIPES:
            R = load(SKILLS / f"recipes-builder/reference/recipe_{name}.py", f"_recipe_{name}")
            a = R.CHECK_ALL_ARGS
            for sub, args in ({"": a} if isinstance(a, list) else a).items():
                c[f"recipes/{name}" + (f"/{sub}" if sub else "")] = P(_passes(args))
        why = "check_mvr idle movers: one WARN per mover, not per mover and period (was 137 lines)"
        c["recipes/vadose_to_stream"].max_warn = {"check_mvr.py": 80}
        c["recipes/vadose_to_stream"].why = why
        SD = load(SKILLS / "recipes-builder/reference/recipe_stream_depletion_maw_gwt.py", "_recipe_sd")
        T = sum(k * (t - b) for k, t, b in zip(SD.KH, [SD.TOP] + SD.BOTM[:-1], SD.BOTM))
        dep = (f"sfr:--depletion {abs(SD.Q_WELL):g} {SD.DIST:g} {T:g} {SD.SS * (SD.TOP - SD.BOTM[-1]):g} "
               f"{SD.RHK * SD.RWID / SD.RBTH:g} --tmin 1")
        c["recipes/stream_depletion_maw_gwt/limit_single_layer#depletion"] = P(
            [dep], why="issue 5: check_sfr --depletion with a MAW pumping well (was an AttributeError)")
        LS = load(SKILLS / "recipes-builder/reference/recipe_lake_stream_network.py", "_recipe_ls")
        PC = load(SKILLS / "recipes-builder/reference/recipe_plume_capture_prt.py", "_recipe_pc")
        neg = "recipes/negative/"
        c[neg + "N1_no_sft"] = F([], ["stream leakage carries solute"], "stream depletion, GWT without SFT (recipes P1)")
        c[neg + "N2_rain_as_rch"] = F(_passes(LS.CHECK_ALL_ARGS), ["recharge applied"],
                                      "rain on the lake as RCH: MF6 drops it under the lake (check_props, recipes P3)")
        c[neg + "N3_inflow_main"] = P(_passes(LS.CHECK_ALL_ARGS), why="INFLOW on the MVR-fed main stem: a check_all miss "
                                      "(recipe cross-check, recipes P4)")
        c[neg + "N4_porosity_thts"] = W([], ["porosity = STO sy"], "GWT porosity thts != sy (check_recipes, recipes P6): "
                                        "a WARN, a problem may state both values (bench HPK08 correct with 0.30 / 0.25)")
        c[neg + "N5_no_stop_zone"] = F(_passes(PC.CHECK_ALL_ARGS), ["no particle passes through the well cell"],
                                       "PRT without the stop zone (recipes P8)")
        c[neg + "N6_injection_T_first_period"] = F([], ["every inflow has a temperature"],
                                                   "injection T only in period 1 (recipes P9)")
        c[neg + "N7_cold_start"] = P(why="pumping run from C = 0: a check_all miss (recipe salt balance, recipes P11)")
        c[neg + "N8_no_winter_block"] = P(["csub:--stress-path"],
                                          why="no WEL block in winter: a check_all miss (recipe schedule, recipes P12)")
        c[neg + "N9_copied_sft"] = F([], ["no SFT names FLOW_PACKAGE_NAME SFR-2"],
                                     "issue 7: second SFT copied, names SFR-1 (recipes P2; was a miss)")
        c[neg + "N10_uzf_without_uzt"] = F([], ["UZF recharge carries solute"],
                                           "issue 6: UZF + GWT without UZT (recipes P1; was a miss)")
    except Exception as e:                                             # noqa: BLE001
        print(f"  (recipes not loadable: {e})")
    # ---- regressions of shared-check fixes (workspaces built by build_fixes below)
    c["fixes/buy_rho_saved_every_10"] = P(why="issue 1: check_buy .rho vs EOS(C of the previous SAVED record), C saved "
                                          "every 10 steps (was FAIL 1.02 kg/m3)")
    c["fixes/buy_pumping_wel_aux_no_ssm"] = P(why="issue 2: pumping-only WEL with aux CONCENTRATION, no SSM entry (was "
                                              "FAIL SSM lists WEL-2)")
    c["fixes/sfr_two_packages"] = P(why="issue 3: two SFR packages, each with its SFT (was FAIL GWF 'SFR' term)")
    c["fixes/maw_extract_no_mwt"] = P(why="issue 4: multi-connection MAW, extraction only, no MWT (was FAIL injected "
                                          "water enters at C = 0)")
    # ---- audit_defaults controls (models from tools/audit_evidence, built by build_audit below)
    th = "gwf:--theis -1907.6 457.2 3e-4 50 85 --tmin 0.5"
    for m in ("dsp_ath2_ok", "sto_ok", "sto_steady_ok", "sto_theis_ok", "ssm_gwt_all", "prt_iflowface_ok",
              "prt_no_iflowface_1layer", "lak_units_ok", "sfr_feet_ok", "mst_kd_ok", "ist_cim_ok", "buy_aux_ok",
              "csub_pcs0_neg"):
        c[f"audit/{m}"] = P()
    c["audit/sto_theis_ok#theis"] = P([th], why="Theis with the model's own T and S (new S/T comparison passes)")
    c["audit/dsp_atv_only"] = W([], ["dsp-ath2"], "vertical transverse value only in ATV (gwt P12; bench3 HPK08, MTR01)")
    c["audit/cnd_atv_only"] = W([], ["dsp-ath2"], "GWE CND, the same (gwe P18); conduction is off on purpose")
    c["audit/sto_iconvert0"] = F([], ["sto-iconvert"], "ICELLTYPE 1 with ICONVERT 0: Sy unused (gwf P2)")
    c["audit/sto_transient_false"] = F([], ["empty STO PERIOD"], "transient={0: False} runs TRANSIENT (gwf P18)")
    c["audit/sto_theis_ss_equals_S"] = W([], ["sto-ss"], "storativity typed as SS: S = SS*b 7.5e-3 (gwf P17)")
    c["audit/sto_theis_ss_equals_S#theis"] = F([th], ["storage: is SS = S/b?"], "check_gwf --theis names the cause")
    c["audit/ssm_gwt_no_rch"] = F([], ["ssm-missing"], "RCH with aux C left out of SSM (gwt P1)")
    c["audit/ssm_gwe_no_rch"] = F([], ["ssm-missing"], "RCH with aux T left out of SSM (gwe P2)")
    c["audit/prt_no_iflowface"] = F([], ["prt-iflowface"], "release at the water table without IFLOWFACE (prt P17)")
    c["audit/lak_no_time_conversion"] = F([], ["lak-sfr-units"], "weir outlet in seconds (lak P11)")
    c["audit/lak_feet_no_length_conversion"] = F([], ["LENGTH_CONVERSION"], "feet model without it (lak P21)")
    c["audit/sfr_feet_no_length_conversion"] = F([], ["LENGTH_CONVERSION"], "feet model without it (sfr P16)")
    c["audit/mst_kd_no_sorption"] = F([], ["mst-keywords"], "DISTCOEF without SORPTION is ignored (reactive P8)")
    c["audit/ist_cim_unset"] = W([], ["ist-cim"], "immobile zone starts at 0 under a mobile plume (ist P6)")
    c["audit/buy_aux_mismatch"] = F([], ["buy-species"], "BUY auxspeciesname not on the sea GHB (buy P4)")
    c["audit/csub_pcs0_pos"] = F([], ["csub-pcs0"], "HEAD_BASED pcs0 +5 is a no-op (csub P1; bench3 MSP02)")
    # ---- api (an API run is detected by api_log.json; the replay runs <repo>/.bin/mf6)
    for m in ("plain", "cutoff", "throttle", "bucket", "highlevel"):
        c[f"api/{m}"] = P()
    c["api/xfail_cutoff_lag"] = F([], ["whenever the well pumps"], "rule decided from the previous step (P9)")
    c["api/xfail_throttle_no_writeback"] = F([], ["input files reproduce the API run"], "API rates not written back (P5)")
    c["api/xfail_plain_no_finalize"] = F([], ["finalize called"], "finalize never called (P6)")
    c["api/xfail_bucket_mm"] = F([], ["API-set stresses reach the budget"], "recharge in mm/d (P11)")
    c["api/xfail_bucket_early"] = F([], ["API-set stresses reach the budget"], "set before prepare_time_step (P3)")
    c["api/xfail_bucket_late"] = F([], ["budget IN - OUT"], "set after the step converged (P3, P9)")
    c["api/xfail_bucket_ts8"] = F([], ["input files reproduce the API run"], "flopy 8-decimal TS write-back (P5)")
    # ---- chf / olf (EXPERIMENTAL; built on the develop MF6 only, NEEDS_DEVELOP)
    if DEVELOP.exists():
        _chf_cases(work, c, P, F)
        _olf_cases(c, P, F)
    return c


def _chf_args(e: dict) -> str:
    """check_chf analytical options of a template mode (from its expected.json, as chf-builder selftest.py)."""
    if e["mode"] == "uniform":
        return f"--manning {e['manning']} --outlet-depth {e['depth_outlet']!r}"
    if e["mode"] == "wave":
        return f"--wave {e['x_obs']!r} {e['celerity_m_per_d']!r} {e['diffusivity_m2_per_d']!r}"
    if e["mode"] == "network":
        return "--junction"
    return f"--exchange --exchange-ref {e['exchange_riv_twin']!r}"


def _chf_cases(work: Path, c: dict, P, F) -> None:
    def exp(m):
        p = work / "chf" / m / "expected.json"
        return json.loads(p.read_text()) if p.exists() else None
    for m in ("uniform", "uniform_cdb", "uniform_chd", "uniform_rect", "wave", "network", "coupled", "coupled_losing"):
        e = exp(m)
        c[f"chf/{m}"] = P([f"chf:{_chf_args(e)}"] if e else [])
    for m, must in {"no_time_conversion": "Manning time conversion",
                    "unshared_junction_vertex": "coincident vertices are shared",
                    "strt_as_depth": "initial stage >= bottom", "cxs_three_columns": "MF6 input errors",
                    "chf_own_solution": "same solution", "exchange_cell_outside": "exchange cells"}.items():
        c[f"chf/ctrl_{m}"] = F([], [must], m)
    run_level = {"zdg_rough_unconverted": ("--manning wide", "ZDG/CDB unit conversion", "P12"),
                 "cdb_width_unconverted": ("--manning wide", "ZDG/CDB unit conversion", "P12"),
                 "zdg_idcxs_mismatch": ("--manning rect", "ZDG/CDB unit conversion and section", "P4"),
                 "dry_channel_deep_water_table": ("--exchange", "CHF budget discrepancy", "P13"),
                 "no_fixed_conductance_area_cfact": (None, "exchange vs reference", "CFACT without FIXED_CONDUCTANCE"),
                 "wave_coarse_upstream": (None, "wave peak rise", "coarse upstream-weighted wave")}
    for m, (args, must, why) in run_level.items():
        e = exp(f"ctrl_{m}")
        if args is None:
            args = _chf_args(e) if e else ""
        c[f"chf/ctrl_{m}"] = F([f"chf:{args}"] if args else [], [must], why)


def _olf_cases(c: dict, P, F) -> None:
    ana = {"plane": "--plane 1.2 0.01 0.03", "plane_disv2d": "--plane 1.2 0.01 0.03",
           "rising": "--rising 1.2 0.01 0.03", "depression": "--depression 0.892", "coupled": ""}
    for m, opt in ana.items():
        c[f"olf/{m}"] = P([f"olf:{opt}"] if opt else [])
    for m, must in {"neg_no_timeconv": "DFW TIME_CONVERSION matches TDIS TIME_UNITS",
                    "neg_zdg_seconds": "ZDG rough == DFW n / TIME_CONVERSION",
                    "neg_cdb_seconds": "CDB width == face width * TIME_CONVERSION",
                    "neg_strt_depth": "STRT is a stage", "neg_cfact_length": "exchange CFACT = OLF cell area",
                    "neg_pcp_3index": "stress rows have cellid + value columns only", "neg_exg_extra": "exchange rows have",
                    "neg_row_layout": "start every grid row on a new line", "neg_dfw_typo": "OLF ran",
                    "neg_fixed_steps": "OLF ran"}.items():
        c[f"olf/{m}"] = F([], [must], m)


RECIPES = ["stream_depletion_maw_gwt", "lake_stream_network", "vadose_to_stream", "plume_capture_prt",
           "ates_doublet", "coastal_pumping", "subsidence_pumping"]


def _passes(args: list) -> list:
    """['--pass', 'a:b', '--pass', 'c:d'] (a recipe's CHECK_ALL_ARGS) -> ['a:b', 'c:d']."""
    return [args[i + 1] for i in range(0, len(args) - 1, 2) if args[i] == "--pass"]


# ------------------------------------------------------------------------------------------ build
def build(work: Path, exe: str, reuse: bool, jobs: int) -> None:
    tasks = []
    py = sys.executable
    if not (reuse and (work / "regress").is_dir()):
        tasks.append(("regress", [py, str(TOOLS / "regress_templates.py"), "--exe", exe, "--keep", str(work / "regress")]))
    if not (reuse and (work / "fixes").is_dir()):
        tasks.append(("fixes", [py, str(Path(__file__).resolve()), "--build-fixes", str(work / "fixes"), "--exe", exe]))
    if not (reuse and (work / "audit").is_dir()):
        tasks.append(("audit", [py, str(Path(__file__).resolve()), "--build-audit", str(work / "audit"), "--exe", exe]))
    for st in sorted(SKILLS.glob("*-builder/scripts/selftest.py")):
        skill = st.parents[1].name.replace("-builder", "")
        d = work / skill
        if reuse and d.is_dir():
            continue
        if skill in NEEDS_DEVELOP and not DEVELOP.exists():
            print(f"  SKIP {skill}: needs the MF6 develop build {DEVELOP} (scripts/get_mf6_develop.sh)", flush=True)
            continue
        if d.exists():
            shutil.rmtree(d)
        keep = [a.format(d=d) for a in SELFTEST_KEEP.get(skill, ["--keep", "{d}"])]
        tasks.append((skill, [py, str(st), "--exe", exe, *keep]))

    def run(t):
        name, cmd = t
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True, env=ENV)
        (work / f"build_{name}.log").write_text(p.stdout + p.stderr)
        return name, p.returncode, time.time() - t0

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        for name, rc, dt in ex.map(run, tasks):
            print(f"  built {name:<8} {dt:6.0f} s  (its own selftest/regression exit code {rc}; "
                  f"log {work / f'build_{name}.log'})", flush=True)


def workspaces(work: Path) -> list[str]:
    out = []
    for d in sorted(work.iterdir()):
        if not d.is_dir() or d.name.startswith("layout_"):
            continue
        subs = [s for s in sorted(d.iterdir()) if s.is_dir()]
        if d.name == "regress":
            subs = [s for f in subs for s in sorted(f.iterdir()) if s.is_dir()]
        if d.name == "recipes":
            # recipes/<name> (one simulation, or sub-simulations without mfsim.nam on top) and recipes/negative/<N..>
            # (a gwf/ + prt/ FMI pair is ONE workspace: check_all reads both)
            pair = lambda f: (f / "gwf").is_dir() and (f / "prt").is_dir()        # noqa: E731
            subs = [x for f in subs for x in ([y for y in sorted(f.iterdir()) if y.is_dir()]
                                              if f.name == "negative" or not ((f / "mfsim.nam").exists() or pair(f))
                                              else [f])]
        out += [str(s.relative_to(work)) for s in subs]
    return out


# ------------------------------------------------------------------------------------------ regression workspaces
def build_fixes(root: Path, exe: str) -> int:
    """Workspaces that reproduce the shared-check false alarms fixed on 2026-09-30 (recipes-builder details.md
    Notes): each must pass check_all with default options."""
    import flopy
    root.mkdir(parents=True, exist_ok=True)
    ref = SKILLS / "recipes-builder" / "reference"
    bad = 0

    def fresh(name):
        ws = root / name
        shutil.rmtree(ws, ignore_errors=True)
        return ws

    def step(name, fn):
        nonlocal bad
        t0 = time.time()
        try:
            fn(fresh(name))
            print(f"  built fixes/{name} ({time.time() - t0:.0f} s)", flush=True)
        except Exception as e:                                          # noqa: BLE001
            bad += 1
            print(f"  FAILED to build fixes/{name}: {e!r}", flush=True)

    CP = load(ref / "recipe_coastal_pumping.py", "_fix_cp")

    def rho_every_10(ws):
        # issue 1: GWT OC saves C every 10 steps; BUY's .rho is written every step
        sim = CP.build(ws, exe, pumping=False)
        sim.write_simulation(silent=True)
        nstp = int(sim.tdis.perioddata.get_data()[-1][1])
        steps = " ".join(str(k) for k in sorted(set(range(10, nstp + 1, 10)) | {nstp}))
        n = 0
        for f in ws.iterdir():                       # GWT OC: SAVE CONCENTRATION ALL -> every 10th step + the last
            if f.is_file() and f.suffix == ".oc":
                t = f.read_text()
                u = re.sub(r"(?im)^(\s*SAVE\s+CONCENTRATION\s+)ALL\s*$", rf"\g<1>STEPS {steps}", t)
                n += t != u
                f.write_text(u)
        if n != 1:
            raise RuntimeError(f"expected one GWT OC with SAVE CONCENTRATION ALL, edited {n}")
        ok, buff = sim.run_simulation(silent=True, report=True)
        if not ok:
            raise RuntimeError("\n".join(buff[-20:]))

    def wel_aux_no_ssm(ws):
        # issue 2: the pumping well WEL-2 has an aux CONCENTRATION column but no SSM entry (it never injects)
        CP.run(CP.build(ws, exe, pumping=True, well_aux=True, well_in_ssm=False))

    def two_sfr(ws):
        # issue 3: two SFR packages, each with its own SFT (the correct form of recipes N9)
        st = load(SKILLS / "recipes-builder" / "scripts" / "selftest.py", "_fix_rst")
        st.two_streams(ws, exe, "SFR-2")

    SD = load(ref / "recipe_stream_depletion_maw_gwt.py", "_fix_sd")

    def maw_no_mwt(ws):
        # issue 4: multi-connection MAW that only extracts (no cross-flow), GWT without MWT
        SD.run(SD.build(ws, exe, mwt=False))

    step("buy_rho_saved_every_10", rho_every_10)
    step("buy_pumping_wel_aux_no_ssm", wel_aux_no_ssm)
    step("sfr_two_packages", two_sfr)
    step("maw_extract_no_mwt", maw_no_mwt)
    return 1 if bad else 0


def build_audit(root: Path, exe: str) -> int:
    """Controls of tools/audit_defaults.py and the new check_gwf Theis S/T comparison: minimal models from
    tools/audit_evidence/ (the same builders the evidence numbers come from), one setting changed each."""
    sys.path.insert(0, str(TOOLS / "audit_evidence"))
    root.mkdir(parents=True, exist_ok=True)
    E = {n: load(TOOLS / "audit_evidence" / f"{n}.py", f"_ev_{n}") for n in
         ("exp_dsp_ath2", "exp_sto", "exp_ssm", "exp_prt_iflowface", "exp_lak_sfr_units", "exp_mst_ist",
          "exp_buy_vsc", "exp_csub")}
    d, st, ss, pr, lk, ms, bv, cs = (E[k] for k in ("exp_dsp_ath2", "exp_sto", "exp_ssm", "exp_prt_iflowface",
                                                      "exp_lak_sfr_units", "exp_mst_ist", "exp_buy_vsc", "exp_csub"))
    kd = dict(distcoef=0.001, bulk_density=1600.0)
    builds = {
        "dsp_ath2_ok": lambda ws: d.build(ws, exe, d.CASES["ath2"], "gwt"),
        "dsp_atv_only": lambda ws: d.build(ws, exe, d.CASES["atv_only"], "gwt"),
        "cnd_atv_only": lambda ws: d.build(ws, exe, d.CASES["atv_only"], "gwe"),
        "sto_ok": lambda ws: st.model_a(ws, exe),
        "sto_iconvert0": lambda ws: st.model_a(ws, exe, iconvert=None),
        "sto_transient_false": lambda ws: st.model_a(ws, exe, period="transient_false"),
        "sto_steady_ok": lambda ws: st.model_a(ws, exe, period="steady"),
        "sto_theis_ok": lambda ws: st.model_b(ws, exe, 3e-4 / 25.0)[0],
        "sto_theis_ss_equals_S": lambda ws: st.model_b(ws, exe, 3e-4)[0],
        "ssm_gwt_all": lambda ws: ss.build(ws, exe, "gwt", ["CHD-1", "RCH-1"]),
        "ssm_gwt_no_rch": lambda ws: ss.build(ws, exe, "gwt", ["CHD-1"]),
        "ssm_gwe_no_rch": lambda ws: ss.build(ws, exe, "gwe", ["CHD-1"]),
        "prt_iflowface_ok": lambda ws: pr.build(ws, exe, "rch", True, 1.0),
        "prt_no_iflowface": lambda ws: pr.build(ws, exe, "rch", False, 1.0),
        "prt_no_iflowface_1layer": lambda ws: pr.build(ws, exe, "rch", False, 1.0, nlay=1),
        "lak_units_ok": lambda ws: lk.lak_model(ws, exe, "meters", 86400.0)[0],
        "lak_no_time_conversion": lambda ws: lk.lak_model(ws, exe, "meters")[0],
        "lak_feet_no_length_conversion": lambda ws: lk.lak_model(ws, exe, "feet", 86400.0)[0],
        "sfr_feet_ok": lambda ws: lk.sfr_model(ws, exe, "feet", 86400.0, lk.FT)[0],
        "sfr_feet_no_length_conversion": lambda ws: lk.sfr_model(ws, exe, "feet", 86400.0)[0],
        "mst_kd_ok": lambda ws: ms.column(ws, exe, dict(kd, sorption="LINEAR")),
        "mst_kd_no_sorption": lambda ws: ms.column(ws, exe, dict(kd)),
        "ist_cim_unset": lambda ws: ms.ist_box(ws, exe, None),
        "ist_cim_ok": lambda ws: ms.ist_box(ws, exe, 10.0),
        "buy_aux_ok": lambda ws: bv.henry(ws, exe)[0],
        "buy_aux_mismatch": lambda ws: bv.henry(ws, exe, aux="SALINITY")[0],
        "csub_pcs0_neg": lambda ws: cs.build(ws, exe, True, -5.0),
        "csub_pcs0_pos": lambda ws: cs.build(ws, exe, True, 5.0),
    }
    bad = 0
    for name, fn in builds.items():
        ws = root / name
        shutil.rmtree(ws, ignore_errors=True)
        ws.mkdir(parents=True)
        try:
            sim = fn(ws)
            sim.write_simulation(silent=True)
            ok, buff = sim.run_simulation(silent=True, report=True)
            if not ok:
                raise RuntimeError("\n".join(buff[-10:]))
            print(f"  built audit/{name}", flush=True)
        except Exception as e:                                          # noqa: BLE001
            bad += 1
            print(f"  FAILED to build audit/{name}: {e!r}", flush=True)
    return 1 if bad else 0


# ------------------------------------------------------------------------------------------ run
@dataclass
class Result:
    key: str
    case: Case
    rc: int = -1
    out: str = ""
    fails: list = field(default_factory=list)       # (script, line)
    warns: list = field(default_factory=list)
    verdict: str = ""
    detail: str = ""
    known: list = field(default_factory=list)


def run_check_all(work: Path, key: str, case: Case) -> Result:
    ws = work / key.split("#")[0]
    cmd = [sys.executable, str(CHECK_ALL), str(ws)]
    for p in case.passes:
        cmd += ["--pass", p]
    p = subprocess.run(cmd, capture_output=True, text=True, env=ENV)
    r = Result(key, case, p.returncode, p.stdout + p.stderr)
    script = "?"
    for line in p.stdout.splitlines():
        m = re.match(r"^(check_\w+\.py)  \(", line)
        if m:
            script = m.group(1)
        if line.startswith("[FAIL]"):
            r.fails.append((script, line))
        elif line.startswith("[WARN]"):
            r.warns.append((script, line))
        elif line.startswith("SUMMARY"):
            script = "?"
    return r


def judge(r: Result, strict: bool) -> None:
    c = r.case
    final = next((l for l in r.out.splitlines() if l.startswith("check_all: ")), "(no final line)")
    if c.expect == "pass":
        known, unknown = [], []
        for script, line in r.fails:
            hit = next((k for k in KNOWN_FALSE_ALARMS if fnmatch.fnmatch(r.key.split("#")[0], k[0])
                        and k[1] == script and k[2] in line), None)
            (known if hit else unknown).append((script, line, hit))
        r.known = known
        if r.rc == 2 or r.rc not in (0, 1):
            r.verdict, r.detail = "ERROR", final
        elif unknown or (known and strict):
            r.verdict = "FAIL"
            r.detail = "; ".join(f"{s}: {l[:140]}" for s, l, _ in (unknown or known))
        elif known:
            r.verdict, r.detail = "PASS*", f"{len(known)} known check-script false alarm(s)"
        else:
            r.verdict = "PASS" if r.rc == 0 else "FAIL"
            r.detail = final if r.rc else ""
        noisy = {sc: sum(1 for s_, _ in r.warns if s_ == sc) for sc in c.max_warn}
        over = {sc: n for sc, n in noisy.items() if n > c.max_warn[sc]}
        if r.verdict.startswith("PASS") and over:
            r.verdict = "FAIL"
            r.detail = "; ".join(f"{sc}: {n} WARN lines > {c.max_warn[sc]}" for sc, n in over.items())
        elif r.verdict.startswith("PASS") and noisy:
            r.detail = (r.detail + " " if r.detail else "") + "; ".join(f"{sc}: {n} WARN lines" for sc, n in noisy.items())
    elif c.expect == "warn":
        missing = [m for m in c.must if not any(m in l for _, l in r.warns)]
        if r.rc in (0, 1) and not missing:
            r.verdict = "FLAGGED"
            r.detail = next(l for _, l in r.warns if any(m in l for m in c.must))[:150]
        else:
            r.verdict = "MISSED"
            r.detail = f"rc={r.rc}, missing WARN text {missing}; {final}"
    else:
        text = [l for _, l in r.fails + r.warns]
        missing = [m for m in c.must if not any(m in l for l in text)]
        if r.rc == 1 and r.fails and not missing:
            r.verdict = "CAUGHT"
            r.detail = next(l for _, l in r.fails if any(m in l for m in c.must))[:150]
        else:
            r.verdict = "MISSED"
            r.detail = f"rc={r.rc}, missing FAIL text {missing}; {final}"


# ------------------------------------------------------------------------------------------ layout tests
def layout_tests(work: Path) -> list[tuple[str, bool, str]]:
    out = []
    ca = load(CHECK_ALL, "_check_all")
    # registry: every check script is registered and every registered script exists
    reg = {c.script for c in ca.REGISTRY}
    found = {str(p.relative_to(SKILLS)) for p in SKILLS.glob("*-builder/scripts/check_*.py")}
    out.append(("registry covers every check_*.py", found <= reg, f"not registered: {sorted(found - reg)}"
                if found - reg else f"{len(found)} scripts"))
    out.append(("registered scripts exist", all((SKILLS / s).is_file() for s in reg),
                ", ".join(s for s in reg if not (SKILLS / s).is_file())))

    def run(ws, *args):
        p = subprocess.run([sys.executable, str(CHECK_ALL), str(ws), *args], capture_output=True, text=True, env=ENV)
        return p.returncode, p.stdout + p.stderr

    # several simulations under one folder (links to two valid runs)
    multi = work / "layout_multi"
    shutil.rmtree(multi, ignore_errors=True)
    multi.mkdir()
    srcs = [work / "maw/ws_mode_multilayer", work / "sfr/sft"]
    if all(s.is_dir() for s in srcs):
        for s in srcs:
            (multi / s.parent.name).symlink_to(s, target_is_directory=True)
        rc, o = run(multi)
        ok = rc == 0 and "Layout: 2 simulation(s)" in o and "check_maw.py" in o and "check_sfr.py" in o
        out.append(("folder with 2 simulations: both found, 0 FAIL", ok, o.strip().splitlines()[-1]))
    # a simulation that was written but never run must FAIL (not crash, not pass)
    src = work / "regress/gwf/confined"
    if src.is_dir():
        nr = work / "layout_notrun"
        shutil.rmtree(nr, ignore_errors=True)
        shutil.copytree(src, nr, ignore=shutil.ignore_patterns("*.lst", "*.hds", "*.cbc", "*.grb"))
        rc, o = run(nr)
        out.append(("simulation never run -> FAIL", rc == 1 and "was not run" in o, o.strip().splitlines()[-1]))
    # uzf-builder uzt mode: GWT porosity = STO sy where the water table moves (recipes P6; was 0.35 vs 0.30)
    uz = work / "uzf/uzt"
    if (uz / "mfsim.nam").exists():
        import flopy
        import numpy as np
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(uz), load_only=["sto", "mst", "dis"], verbosity_level=0)
        g = [m for m in sim.model_names if sim.get_model(m).model_type == "gwf6"][0]
        t = [m for m in sim.model_names if sim.get_model(m).model_type == "gwt6"][0]
        sy = np.asarray(sim.get_model(g).get_package("sto").sy.array, float)
        por = np.asarray(sim.get_model(t).get_package("mst").porosity.array, float)
        out.append(("uzf/uzt template: GWT porosity = STO sy", bool(np.allclose(por, sy)),
                    f"porosity {np.unique(por)}, sy {np.unique(sy)}"))
    # finish_gate: answer.json and hook mode on a valid control model
    okws = work / "audit/sto_ok"
    if (okws / "mfsim.lst").exists():
        fg = TOOLS / "finish_gate.py"
        gw = work / "layout_gate"
        shutil.rmtree(gw, ignore_errors=True)
        shutil.copytree(okws, gw)

        def gate(*args, stdin=None):
            p = subprocess.run([sys.executable, str(fg), *args], capture_output=True, text=True, env=ENV, input=stdin)
            return p.returncode, p.stdout + p.stderr
        rc, o = gate(str(gw), "--keys", "dd")
        out.append(("finish_gate: no answer.json -> FAIL", rc == 1 and "answer.json missing" in o, o.strip().splitlines()[-1]))
        (gw / "answer.json").write_text('{"dd_m": 0.46, "note": "x"}')
        rc, o = gate(str(gw), "--keys", "dd")
        out.append(("finish_gate: wrong key name -> FAIL naming the close key", rc == 1 and "'dd_m'" in o,
                    o.strip().splitlines()[-1]))
        (gw / "answer.json").write_text('{"dd": "0.46 m"}')
        rc, o = gate(str(gw), "--keys", "dd")
        out.append(("finish_gate: a string value -> FAIL", rc == 1 and "not a number" in o, o.strip().splitlines()[-1]))
        (gw / "answer.json").write_text('{"dd": 0.46, "other": null}')
        # checks 1-6 only: since v2.6 the statements (estimate, placement, provenance) are required by default
        rc, o = gate(str(gw), "--keys", "dd", "other", "--statements", "optional")
        out.append(("finish_gate: valid model + numeric/null answer -> PASS", rc == 0 and "finish_gate: PASS" in o,
                    o.strip().splitlines()[-1]))
        bad = work / "layout_gate_bad"
        shutil.rmtree(bad, ignore_errors=True)
        if (work / "audit/sto_transient_false/mfsim.lst").exists():
            shutil.copytree(work / "audit/sto_transient_false", bad)
            (bad / "answer.json").write_text('{"dd": 0.46}')
            hook = json.dumps({"session_id": "t1", "cwd": str(bad), "stop_hook_active": False, "hook_event_name": "Stop"})
            r1 = gate("--hook", "--keys", "dd", "--max-blocks", "1", stdin=hook)
            r2 = gate("--hook", "--keys", "dd", "--max-blocks", "1", stdin=hook)
            out.append(("finish_gate --hook: FAIL blocks (exit 2, stderr names the FAIL), then lets go after "
                        "--max-blocks", r1[0] == 2 and "sto-transient" in r1[1] and r2[0] == 0,
                        f"exit codes {r1[0]}, {r2[0]}"))
    # an empty folder
    empty = work / "layout_empty"
    empty.mkdir(exist_ok=True)
    rc, o = run(empty)
    out.append(("folder without mfsim.nam -> FAIL", rc == 1 and "no mfsim.nam" in o, o.strip().splitlines()[-1]))
    # a bad --pass key is refused
    rc, o = run(empty, "--pass", "nosuch:--x")
    out.append(("--pass with an unknown key is refused", rc == 2 and "KEY" in o, o.strip().splitlines()[-1][:120]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--build-fixes", type=Path, help=argparse.SUPPRESS)      # internal: build the fixes/ workspaces
    ap.add_argument("--build-audit", type=Path, help=argparse.SUPPRESS)      # internal: build the audit/ controls
    ap.add_argument("--work", type=Path)
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--strict", action="store_true", help="known check-script false alarms fail the test too")
    ap.add_argument("-v", "--verbose", action="store_true", help="print the full check_all output of bad cases")
    a = ap.parse_args()
    sys.stdout.reconfigure(line_buffering=True)
    exe = str(Path(a.exe).resolve())
    if a.build_fixes:
        return build_fixes(a.build_fixes.resolve(), exe)
    if a.build_audit:
        return build_audit(a.build_audit.resolve(), exe)
    work = (a.work or Path(tempfile.mkdtemp(prefix="test_check_all_"))).resolve()
    work.mkdir(parents=True, exist_ok=True)
    print(f"workspaces: {work}\n1. building template modes and negative controls (selftests, regress_templates)")
    t0 = time.time()
    build(work, exe, a.reuse, a.jobs)
    print(f"   done in {time.time() - t0:.0f} s")

    table = cases(work)
    present = set(workspaces(work))
    bad = 0
    unlisted = sorted(present - {k.split("#")[0] for k in table})
    def expected_built(k):
        top = k.split("/")[0]
        return top in ("regress", "fixes", "audit") or (SKILLS / f"{top}-builder" / "scripts" / "selftest.py").is_file()
    built = lambda k: (work / k.split("#")[0]).is_dir()                # noqa: E731  (sub-simulations too)
    missing = sorted(k for k in table if not built(k) and expected_built(k))
    todo = [(k, v) for k, v in table.items() if built(k)]

    print(f"2. check_all.py on {len(todo)} cases ({a.jobs} at a time)")
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        results = list(ex.map(lambda kv: run_check_all(work, *kv), todo))
    print(f"   done in {time.time() - t0:.0f} s\n")
    for r in results:
        judge(r, a.strict)

    w = max(len(r.key) for r in results)
    print(f"{'case':<{w}}  expect  result  FAIL  detail")
    print("-" * (w + 110))
    for r in results:
        ok = r.verdict in ("PASS", "PASS*", "CAUGHT", "FLAGGED")
        bad += not ok
        print(f"{r.key:<{w}}  {r.case.expect:<6}  {r.verdict:<6}  {len(r.fails):>4}  "
              f"{(r.case.why + ': ' if r.case.why else '')}{r.detail}")
        if not ok and a.verbose:
            print("\n".join("      | " + l for l in r.out.splitlines()))
    for k in unlisted:
        bad += 1
        print(f"{k:<{w}}  ?       UNLISTED      workspace not in CASES: add its expected behaviour")
    for k in missing:
        bad += 1
        print(f"{k:<{w}}  ?       MISSING       listed in CASES but not built")

    print("\nKnown false alarms of individual check scripts (valid template, default options):")
    seen = {(k[0], k[1], k[2]) for r in results for _, _, k in r.known}
    for pat, script, text, why in KNOWN_FALSE_ALARMS:
        hits = [r.key for r in results if any(k[:3] == (pat, script, text) for _, _, k in r.known)]
        state = f"seen in {', '.join(hits)}" if (pat, script, text) in seen else "NO LONGER SEEN: remove this entry"
        print(f"  {script} [FAIL] '{text}' on {pat}: {state}\n      {why}")

    print("\n3. layout / registry tests")
    for name, ok, info in layout_tests(work):
        bad += not ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}  {info}")

    nval = sum(r.case.expect == "pass" for r in results)
    nwarn = sum(r.case.expect == "warn" for r in results)
    nneg = len(results) - nval - nwarn
    nfa = sum(1 for r in results if r.verdict == "PASS*")
    print(f"\ntest_check_all: {nval} valid cases ({sum(r.verdict == 'PASS' for r in results)} with 0 FAIL, {nfa} with "
          f"known check-script false alarms only), {nneg} negative controls "
          f"({sum(r.verdict == 'CAUGHT' for r in results)} caught), {nwarn} warn controls "
          f"({sum(r.verdict == 'FLAGGED' for r in results)} flagged); {bad} unexpected -> {'FAIL' if bad else 'PASS'}")
    if not a.work:
        shutil.rmtree(work, ignore_errors=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
