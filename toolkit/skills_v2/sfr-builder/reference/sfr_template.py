"""Verified SFR / SFT template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout (K in m/d, stream flow in m3/d, Manning n in s/m^(1/3)).
TDIS time_units is only a LABEL: Manning's n is converted by SFR time_conversion (details.md P1).
Reach numbers in FloPy are 0-based; MF6 files, messages and OBS ids are 1-based (P7, P11).

Modes (see SKILL.md decision table):
  "single"     one SFR reach in a 1D cross-section (1 row), CHD on both ends
               -> Manning depth + leakage C*(stage - max(h, rbot)); twin of "riv"
  "riv"        the same cross-section with RIV at the stage SFR computes (fixed stage)
               -> same heads and leakage as "single" within ~0.1 %
  "network"    two tributaries join at a confluence; a canal takes a diversion
               -> per-reach and package mass balance, confluence and diversion bookkeeping
  "depletion"  long straight stream, pumping well 200 m away; steady period, then pumping
               -> stream depletion vs Hunt (1999) / Glover-Balmer
  "sft"        5-reach straight gaining stream (5-row cross-section) + GWT with SFT; INFLOW
               carries C = 1, the aquifer discharges at C = 0.2 -> reach mixing C_n = sum(Q_i C_i) / Q_out

Run:  python sfr_template.py --mode single --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
K = 10.0                      # m/d aquifer K
TOP, BOTM = 20.0, 0.0         # m; layer treated as confined (icelltype=0), T = K*(TOP-BOTM)
# Stream properties (per reach)
RWID = 10.0                   # m channel width (NOT the cell width; P4)
RGRD = 1.0e-3                 # - channel slope, used ONLY by Manning's equation
MANNING = 0.035               # s/m^(1/3), the usual SI tables
RBTH, RHK = 1.0, 1.0          # m streambed thickness, m/d streambed K  -> C = RHK*RWID*RLEN/RBTH (P3)
Q_IN = 86400.0                # m3/d (= 1 m3/s) specified inflow at the headwater reach(es)
TIME_CONV = 86400.0           # s per model time unit (DAYS). PITFALL P1: never omit
# single / riv / sft cross-section: 1 row (single, riv) or 5 rows (sft) of 41 columns
NCOL_X, DELR_X, DELC_X = 41, 25.0, 100.0
H_SIDE = 10.0                 # CHD head at both ends (below the stream stage -> losing)
RTP_X = 11.0                  # m streambed top = channel BOTTOM elevation, not ground (P2). MF6 does
                              # not stop rtp > cell top; rtp - RBTH must be >= cell bottom (P13)
# depletion
Q_WELL = -500.0               # m3/d; pumping is NEGATIVE in WEL
DIST_WELL = 200.0             # m stream-to-well distance (cell centres)
SS = 5.0e-4                   # 1/m  -> S = SS*(TOP-BOTM) = 0.01
PER_PUMP, NSTP_PUMP, TSMULT_PUMP = 20.0, 30, 1.15
# sft
C_IN, C_AQ = 1.0, 0.2         # inflow concentration, aquifer / groundwater concentration
POROSITY = 0.25
H_SFT = 13.0                  # sft: CHD head above the stage -> gaining stream

SIM, GWF, GWT = "sim", "gwf", "gwt"


def manning_depth(q: float, n: float = MANNING, w: float = RWID, s: float = RGRD, conv: float = TIME_CONV) -> float:
    """Wide rectangular channel depth for flow q (m3/d): q = conv/n * w * d^(5/3) * s^(1/2). MF6 uses R = d."""
    return (q * n / (conv * w * math.sqrt(s))) ** 0.6


def graded(d0: float, ncore: int, grow: float, nout: int) -> np.ndarray:
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)


def conn_linear(ids: list[int]) -> dict[int, list[int]]:
    """Connections for a chain of reaches listed upstream -> downstream.
    PITFALL (P11): upstream neighbours are POSITIVE, downstream neighbours NEGATIVE (the
    opposite of what many people guess). FloPy is 0-based and writes -k as -(k+1), so a
    downstream reach 0 would be -0 == +0 (upstream!) as an int; number headwaters first so
    reach 0 is never somebody's downstream neighbour (or use the float -0.0)."""
    c: dict[int, list[int]] = {r: [] for r in ids}
    for a, b in zip(ids[:-1], ids[1:]):
        c[a].append(-b)
        c[b].append(a)
    return c


def sfr_package(gwf, reaches, conn, perioddata, diversions=None, ndv=None, ustrf=None, obs=None,
                bname=None, **kw):
    """reaches: list of (cellid, rlen, rtp); conn: {reach: [ic, ...]} (0-based, sign as in conn_linear)."""
    ndv = ndv or {}
    ustrf = ustrf or {}
    pkd = []
    for n, (cid, rlen, rtp) in enumerate(reaches):
        # PITFALL (P12): ncon must equal the number of entries in connectiondata for this reach.
        # PITFALL (P12): ustrf = fraction of the upstream reach's outflow this reach takes; a
        # diversion-only reach gets 0.0 (else it ALSO takes a share of the main-stem flow).
        pkd.append([n, cid, rlen, RWID, RGRD, rtp, RBTH, RHK, MANNING, len(conn[n]),
                    ustrf.get(n, 1.0), ndv.get(n, 0)] + ([bname] if bname else []))
    cd = [[n] + conn[n] for n in range(len(reaches))]
    return flopy.mf6.ModflowGwfsfr(
        gwf, pname="SFR-1", nreaches=len(reaches), packagedata=pkd, connectiondata=cd,
        diversions=diversions, perioddata=perioddata,
        # PITFALL (P1): Manning n in s/m^(1/3) needs TIME_CONVERSION=86400 for a model in days.
        # Omitting it can run silently (depth ~920x too deep). UNIT_CONVERSION is deprecated
        # since 6.4.2 and is an ERROR together with time_conversion/length_conversion.
        time_conversion=TIME_CONV, length_conversion=1.0,
        save_flows=True, print_flows=True, print_stage=True,
        stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.cbc",
        budgetcsv_filerecord=f"{GWF}.sfr.bud.csv",
        # PITFALL (P7): SFR OBS reach ids are written AS GIVEN: pass 1-based numbers. A 0-based
        # id that is still valid silently observes the reach UPSTREAM of the one you meant.
        # 'downstream-flow' is NEGATIVE and, at a diverting reach, includes the diversion.
        observations={f"{GWF}.sfr.obs.csv": obs} if obs else None, boundnames=bool(bname), **kw)


def common(sim, gwf_name=GWF, complexity="MODERATE"):
    ims = flopy.mf6.ModflowIms(sim, complexity=complexity, outer_dvclose=1e-6, inner_dvclose=1e-8,
                               filename=f"{gwf_name}.ims")
    return ims


def build(ws: Path, exe: str, mode: str) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    if mode == "depletion":
        # PITFALL (P9): a steady pre-pumping period gives the baseline leakage; depletion = change
        # of net leakage / |Q|. With a finite streambed (lambda = RHK*RWID/RBTH) compare with
        # Hunt (1999), not Glover (Glover overstates depletion here by up to 0.096*Q).
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2,
                              perioddata=[(1.0, 1, 1.0), (PER_PUMP, NSTP_PUMP, TSMULT_PUMP)])
    elif mode == "sft":
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(2.0, 20, 1.0)])
    else:
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    ims_f = common(sim)                     # create the GWF IMS FIRST (gwt-builder P10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims_f, [GWF])

    if mode in ("single", "riv", "sft"):
        nrow = 1 if mode != "sft" else 5
        jc = NCOL_X // 2
        h_side = H_SIDE if mode != "sft" else H_SFT
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=NCOL_X, delr=DELR_X, delc=DELC_X,
                                top=TOP, botm=BOTM)
        flopy.mf6.ModflowGwfic(gwf, strt=h_side)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
        chd = [[(0, i, j), h_side, C_AQ] for i in range(nrow) for j in (0, NCOL_X - 1)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
        if mode == "riv":
            # Equivalent RIV: stage fixed at rtp + Manning depth of the MEAN reach flow,
            # cond = RHK*RWID*RLEN/RBTH, rbot = rtp - RBTH (P3). The stage is then fixed: RIV
            # never runs dry and never runs out of water (P6).
            q_leak_guess = 94.0                              # m3/d from the "single" run
            d = manning_depth(Q_IN - q_leak_guess / 2)
            cond = RHK * RWID * DELC_X / RBTH
            flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, 0, jc), RTP_X + d, cond, RTP_X - RBTH]],
                                    pname="RIV-1")
        else:
            reaches = [((0, i, jc), DELC_X, RTP_X) for i in range(nrow)]
            obs = [("dsflow", "downstream-flow", nrow), ("extout", "ext-outflow", nrow),
                   ("stage1", "stage", 1), ("leak1", "sfr", 1)]
            # PITFALL (P5): INFLOW goes on the headwater reach only (it is ADDED, per reach), and it
            # PERSISTS into later periods until you set INFLOW again (0.0 to stop it).
            sfr_package(gwf, reaches, conn_linear(list(range(nrow))), {0: [[0, "INFLOW", Q_IN]]}, obs=obs)

    elif mode == "network":
        n, d = 13, 100.0
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=TOP, botm=BOTM)
        flopy.mf6.ModflowGwfic(gwf, strt=10.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, n - 1, j), 9.0] for j in range(n)], pname="CHD-1")
        # Tributary A: row 3, cols 0-4 (reaches 0-4) flowing east
        # Tributary B: col 5, rows 0-2 (reaches 5-7) flowing south
        # Main stem : row 3, cols 5-12 (reaches 8-15); confluence at reach 8
        # Canal     : col 8, rows 4-7 (reaches 16-19); diversion from reach 10 (row 3, col 7)
        cells = ([(0, 3, j) for j in range(0, 5)] + [(0, i, 5) for i in range(0, 3)] +
                 [(0, 3, j) for j in range(5, 13)] + [(0, i, 8) for i in range(4, 8)])
        rtp = [12.0 - 0.1 * k for k in range(5)] + [12.0 - 0.1 * k for k in range(3)] + \
              [11.5 - 0.1 * k for k in range(8)] + [11.2 - 0.1 * k for k in range(4)]
        reaches = [(c, d, r) for c, r in zip(cells, rtp)]
        conn = {r: [] for r in range(20)}
        for ids in (list(range(0, 5)), list(range(5, 8)), list(range(8, 16)), list(range(16, 20))):
            for r, cs in conn_linear(ids).items():
                conn[r] += cs
        # confluence: reaches 4 and 7 both flow into reach 8
        conn[4].append(-8); conn[7].append(-8); conn[8] += [4, 7]
        # diversion: reach 10 -> canal reach 16 (reach 16 must be a DOWNSTREAM connection of 10)
        conn[10].append(-16); conn[16].append(10)
        # PITFALL (P12): the canal takes water ONLY through the diversion -> ustrf = 0.0
        ustrf = {16: 0.0}
        divs = [[10, 0, 16, "UPTO"]]
        per = {0: [[0, "INFLOW", 50000.0], [5, "INFLOW", 30000.0], [10, "DIVERSION", 0, 20000.0]]}
        obs = [("dsf_main", "downstream-flow", 16), ("dsf_canal", "downstream-flow", 20),
               ("div", "outflow", 11), ("conf_in", "upstream-flow", 9)]
        sfr_package(gwf, reaches, conn, per, diversions=divs, ndv={10: 1}, ustrf=ustrf, obs=obs)

    elif mode == "depletion":
        dx = graded(20.0, 31, 1.2, 15)
        n = dx.size
        jc = n // 2
        nwell = int(round(DIST_WELL / 20.0))
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP, botm=BOTM)
        rtp = 11.0
        # start the aquifer at the stream stage so the steady baseline is ~flat
        flopy.mf6.ModflowGwfic(gwf, strt=rtp + manning_depth(20000.0))
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, sy=0.2, steady_state={0: True}, transient={1: True})
        # the stream runs N -> S through every row of column jc; flat bed (rgrd only feeds Manning)
        reaches = [((0, i, jc), float(dx[i]), rtp) for i in range(n)]
        # boundname "stream" on every reach -> one OBS summed over all reaches (net leakage)
        obs = [("dsflow", "downstream-flow", n), ("leak_all", "sfr", "stream")]
        sfr_package(gwf, reaches, conn_linear(list(range(n))), {0: [[0, "INFLOW", 20000.0]]}, obs=obs,
                    bname="stream")
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(0, jc, jc + nwell), Q_WELL]]},
                                pname="WEL-1")
    else:
        raise ValueError(mode)

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])

    if mode == "sft":
        ims_t = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                     linear_acceleration="BICGSTAB", filename=f"{GWT}.ims")
        gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
        sim.register_ims_package(ims_t, [GWT])
        nrow = 5
        flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=NCOL_X, delr=DELR_X, delc=DELC_X, top=TOP, botm=BOTM)
        flopy.mf6.ModflowGwtic(gwt, strt=C_AQ)
        flopy.mf6.ModflowGwtmst(gwt, porosity=POROSITY)
        flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        flopy.mf6.ModflowGwtdsp(gwt, alh=1.0, ath1=0.1, diffc=0.0)
        # PITFALL (P10): with SFT present an SSM entry for SFR is silently ignored; without SFT (and
        # without an SSM aux entry) stream leakage enters the aquifer at C = 0. CHD inflow still needs SSM.
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
        # PITFALL (P15): flow_package_name must be the SFR pname (loud if not). PITFALL (P10): the
        # INFLOW concentration is set per reach in reachperioddata; omitted = 0 (silent).
        flopy.mf6.ModflowGwtsft(gwt, pname="SFT-1", flow_package_name="SFR-1",
                                packagedata=[[r, C_AQ] for r in range(nrow)],
                                reachperioddata={0: [[0, "INFLOW", C_IN]]},
                                save_flows=True, print_concentration=True, print_flows=True,
                                concentration_filerecord=f"{GWT}.sft.ucn",
                                budget_filerecord=f"{GWT}.sft.cbc",
                                observations={f"{GWT}.sft.obs.csv": [("c_last", "concentration", nrow)]})
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="single", choices=["single", "riv", "network", "depletion", "sft"])
    ap.add_argument("--ws", default="sfr_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    if a.mode == "riv":
        q = flopy.utils.CellBudgetFile(str(Path(a.ws) / f"{GWF}.cbc")).get_data(text="RIV")[-1]["q"]
        print(f"mode=riv  RIV leakage to aquifer = {q.sum():.3f} m3/d")
        return
    # PITFALL (P6): a dry reach has stage -1e30 in the stage file (the OBS 'stage' reports rtp).
    stg = flopy.utils.HeadFile(str(Path(a.ws) / f"{GWF}.sfr.stg"), text="STAGE").get_data().ravel()
    # PITFALL (P8): three sign conventions. SFR budget 'GWF': + = stream GAINS from the aquifer;
    # OBS 'sfr': + = stream LOSES; GWF model budget 'SFR': + = INTO the aquifer.
    gw = flopy.utils.CellBudgetFile(str(Path(a.ws) / f"{GWF}.sfr.cbc")).get_data(text="GWF")[-1]["q"]
    wet = np.abs(stg) < 1e29
    print(f"mode={a.mode}  reaches={stg.size}  stage: min={stg[wet].min():.4f} max={stg[wet].max():.4f}  "
          f"stream loses {-gw[gw < 0].sum():.3f}, gains {gw[gw > 0].sum():.3f} m3/d")


if __name__ == "__main__":
    main()
