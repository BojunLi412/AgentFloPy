"""Verified CSUB (compaction / land subsidence) template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS. Specific storages (cg_ske_cr, ssv, sse) in 1/m; compression indices (Cc, Cr)
dimensionless; interbed kv in m/d; stresses (pcs0, sig0) in METERS OF WATER; gammaw/beta in SI (N/m3, 1/Pa).
Pass EVERY CSUB array and option explicitly: flopy silently writes cg_ske_cr = 1e-5 and cg_theta = 0.2.

Modes (see SKILL.md decision table):
  "coarse"      1 confined aquifer (100-150 m depth, overburden as sig0), steady period then 10 d of
                pumping; coarse-grained (skeletal) compaction only, default effective-stress formulation.
                Check: compaction vs the stress path (--stress-path), drawdown vs Theis (check_gwf).
  "nodelay"     aquifer / aquitard / aquifer, no-delay interbeds (one overconsolidated by 1 m), 30 d of
                pumping from layer 3. Check: elastic + inelastic compaction vs the stress path.
  "delay"       1 CSUB cell (plus a CHD cell), step head drop of 5 m, one delay interbed system
                (4 m beds, rnb 5), HEAD_BASED (constant Ss). Check: degree of consolidation vs Terzaghi.
  "subsidence"  3 layers, COMPRESSION_INDICES, delay + no-delay interbeds + coarse, 5 years pumping then
                1 year recovery. Land subsidence = z-displacement of layer 1 (inelastic part stays).
                Check: coarse and no-delay compaction vs the stress path (--stress-path).

Run:  python csub_template.py --mode delay --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ------------------------------------------------------------------------- shared (m, d)
OVERBURDEN = 100.0     # m of sediment above the model top (the model starts at the top of the aquifer system)
SGM, SGS = 1.7, 2.0    # specific gravity of moist / saturated sediment (MF6 defaults, written explicitly)
# PITFALL: geostatic stress counts ONLY model cells. Overburden above the model top must be added as
# sig0 (m of water) or effective stresses are far too small (Ss scales with 1/sigma').
SIG0 = SGS * OVERBURDEN  # m of water: saturated overburden, water table at land surface
H0 = 0.0               # m: initial head (hydrostatic, water table at land surface)
THETA_CG = 0.3         # coarse-grained porosity (also sets the water-compressibility storage)
# ------------------------------------------------------------------------- coarse
C_TOP, C_BOT, C_K, C_SKE = -100.0, -150.0, 10.0, 2.0e-5    # m, m, m/d, 1/m (skeletal elastic Ss)
C_Q, C_PER, C_NSTP, C_TSMULT = -2000.0, 10.0, 30, 1.2
# ------------------------------------------------------------------------- nodelay / subsidence layers
L_TOP, L_BOTM = -100.0, [-150.0, -170.0, -230.0]
L_K = [10.0, 0.01, 15.0]                                   # aquifer / aquitard / aquifer (m/d)
N_Q, N_PER, N_NSTP, N_TSMULT = -3000.0, 30.0, 30, 1.2
# (layer, cdelay, pcs0 offset, thickness m, rnb, ssv 1/m, sse 1/m, theta, kv m/d, boundname)
N_BEDS = [(0, "nodelay", 1.0, 10.0, 1.0, 5.0e-4, 5.0e-6, 0.45, 0.0, "ib_l1"),    # overconsolidated by 1 m
          (1, "nodelay", 0.0, 16.0, 1.0, 1.0e-3, 1.0e-5, 0.45, 0.0, "ib_l2"),
          (2, "nodelay", 0.0, 20.0, 1.0, 5.0e-4, 5.0e-6, 0.45, 0.0, "ib_l3")]
N_SKE = 1.0e-5
# ------------------------------------------------------------------------- delay (Terzaghi)
D_TOP, D_BOT, D_DH = -100.0, -150.0, 5.0                   # head step 0 -> -5 m
D_THICK, D_RNB, D_SSV, D_SSE, D_KV = 4.0, 5.0, 1.0e-3, 1.0e-5, 1.0e-5   # one bed 4 m, 5 beds; cv = kv/ssv
D_NDELAY, D_PER, D_NSTP, D_TSMULT = 19, 1200.0, 120, 1.04
# ------------------------------------------------------------------------- subsidence (compression indices)
S_Q, S_YEARS, S_NSTP, S_TSMULT = -3000.0, 5, 40, 1.1
S_REC_YEARS, S_REC_NSTP, S_REC_TSMULT = 1, 20, 1.2      # recovery: heads return within ~2 months
# (layer, cdelay, pcs0, thickness, rnb, Cc, Cr, theta, kv, boundname)
S_BEDS = [(0, "delay", 0.0, 3.0, 4.0, 0.25, 0.02, 0.45, 1.0e-6, "db_l1"),
          (1, "nodelay", 2.0, 20.0, 1.0, 0.30, 0.03, 0.45, 0.0, "ib_l2"),
          (2, "nodelay", 0.0, 15.0, 1.0, 0.20, 0.02, 0.45, 0.0, "ib_l3"),
          (2, "delay", 0.0, 5.0, 2.0, 0.20, 0.02, 0.45, 1.0e-6, "db_l3")]
S_CR_CG = 0.005        # coarse-grained recompression index (COMPRESSION_INDICES: cg_ske_cr is Cr)

SIM, GWF, CSUB = "sim", "gwf", "CSUB-1"


def graded(d0: float = 10.0, ncore: int = 11, grow: float = 1.3, nout: int = 18) -> np.ndarray:
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)          # 47 cells, ~4.8 km each side of the well


def build(ws: Path, exe: str, mode: str, nstp: int | None = None,
          ndelaycells: int | None = None, pcs0: float = 0.0) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    # PITFALL: start with a STEADY period. CSUB takes the initial stresses (and the pcs0 / h0 offsets)
    # from it; a transient first period uses strt, and strt off equilibrium compacts/swells at step 1.
    if mode == "coarse":
        per = [(1.0, 1, 1.0), (C_PER, nstp or C_NSTP, C_TSMULT)]
    elif mode == "nodelay":
        per = [(1.0, 1, 1.0), (N_PER, nstp or N_NSTP, N_TSMULT)]
    elif mode == "delay":
        per = [(1.0, 1, 1.0), (D_PER, nstp or D_NSTP, D_TSMULT)]
    else:
        yr = 365.25 * S_YEARS
        per = [(1.0, 1, 1.0), (yr, nstp or S_NSTP, S_TSMULT),
               (365.25 * S_REC_YEARS, nstp or S_REC_NSTP, S_REC_TSMULT)]
    # PITFALL: time_units is a label only; kv must be in m/d (m/s typed: no consolidation at all).
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    # PITFALL: delay-bed heads stall near 1e-8 m: outer_dvclose 1e-8 stops MF6 with a CSUB convergence
    # failure. Keep 1e-6 and close the flow residual with rcloserecord instead (else ~0.08 m3/d
    # imbalance, 2.6 % on the small recovery-period flows).
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", outer_maximum=200,
                         inner_maximum=500, outer_dvclose=1e-6, inner_dvclose=1e-8,
                         rcloserecord=[1e-4, "strict"])
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)

    if mode == "delay":
        nlay, nrow, ncol, delr, delc = 1, 1, 2, np.array([10.0, 10.0]), np.array([10.0])
        top, botm, k = D_TOP, [D_BOT], 1000.0          # col 0 = CHD, col 1 = CSUB cell (follows at once)
    else:
        # subsidence: coarser 25-cell grid (~9 km across) keeps the 2 x 625 delay beds fast
        d = graded(25.0, 5, 1.4, 10) if mode == "subsidence" else graded()
        nrow = ncol = d.size
        delr = delc = d
        if mode == "coarse":
            nlay, top, botm, k = 1, C_TOP, [C_BOT], C_K
        else:
            nlay, top, botm = 3, L_TOP, L_BOTM
            k = np.array(L_K)[:, None, None] * np.ones((3, nrow, ncol))
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm,
                            length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True)
    # PITFALL: STO ss must be 0 in every cell with CSUB (else MF6 stops); CSUB supplies skeletal storage
    # (cg_ske_cr) AND water compressibility (theta * beta * gammaw, budget term CSUB-WATERCOMP).
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True}, transient={1: True})

    c = nrow // 2
    if mode == "delay":
        # PITFALL: CHD cells get NO compaction. Impose the head step on a neighbour, not the CSUB cell.
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, 0), H0]], 1: [[(0, 0, 0), H0 - D_DH]]},
                                pname="CHD-1")
    else:
        edge = sorted({(L, i, j) for L in range(nlay) for i in range(nrow) for j in (0, ncol - 1)} |
                      {(L, i, j) for L in range(nlay) for j in range(ncol) for i in (0, nrow - 1)})
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[e, H0] for e in edge], pname="CHD-1")
        q, lay = {"coarse": (C_Q, 0), "nodelay": (N_Q, 2), "subsidence": (S_Q, 2)}[mode]
        wel = {0: [[(lay, c, c), 0.0]], 1: [[(lay, c, c), q]]}
        if mode == "subsidence":
            wel[2] = [[(lay, c, c), 0.0]]                 # recovery: elastic rebound, inelastic part stays
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, pname="WEL-1")

    # ------------------------------------------------------------------ CSUB
    opts = dict(boundnames=True, print_input=True, save_flows=True, gammaw=9806.65, beta=4.6512e-10)
    if mode == "delay":
        # PITFALL: without HEAD_BASED, Ss is converted at the initial effective stress and scales as
        # sigma'0/sigma' (shallow cell: -14 % in the final compaction). Terzaghi is linear: HEAD_BASED.
        opts.update(head_based=True, ndelaycells=ndelaycells or D_NDELAY)
        # (icsubno 0-based, cellid, cdelay, pcs0, thick, rnb, ssv, sse, theta, kv, h0, boundname)
        # PITFALL: thick is ONE bed (drainage length thick/2); rnb = number of beds (scales compaction only).
        # PITFALL: pcs0 and h0 are OFFSETS from the initial state (0 = normally consolidated, same head as
        # the aquifer) unless the SPECIFIED_INITIAL_* options are set. HEAD_BASED: negative pcs0 = overconsolidated.
        pk = [(0, (0, 0, 1), "delay", pcs0, D_THICK, D_RNB, D_SSV, D_SSE, 0.45, D_KV, 0.0, "db1")]
        cg, theta, sig0 = np.array([[[0.0, 1.0e-5]]]), THETA_CG, None   # CHD column: no compressible material
        # PITFALL: interbed obs take the 0-based icsubno in flopy (flopy writes +1); boundnames are
        # rejected for INTERBED-COMPACTION ("BOUNDNAME not allowed").
        obs = [("db1", "interbed-compaction", (0,)), ("db1_inel", "inelastic-compaction", (0,)),
               ("comp_cell", "compaction-cell", (0, 0, 1)), ("es_cell", "estress-cell", (0, 0, 1))]
    else:
        if mode == "subsidence":
            # PITFALL: COMPRESSION_INDICES makes ssv/sse/cg_ske_cr dimensionless Cc/Cr (0.01-0.5); Ss values
            # typed here give ~2400x too little compaction, Cc typed as Ss ~56x too much.
            # Do not combine with HEAD_BASED (28x too much, no error).
            opts.update(compression_indices=True, ndelaycells=ndelaycells or D_NDELAY)
            beds, cg = S_BEDS, S_CR_CG
        elif mode == "nodelay":
            beds, cg = N_BEDS, N_SKE
        else:
            beds, cg = [], C_SKE
        # PITFALL: packagedata order is ssv (INELASTIC) BEFORE sse (elastic); swapped -> 100x less compaction.
        # one interbed system per bed type in every non-CHD cell of its layer (icsubno runs over all)
        # PITFALL: interbeds in CHD cells are silently skipped (no compaction there).
        pk, well_ib = [], {}
        for L, cd, pcs, th, rnb, ssv, sse, tht, kv, bn in beds:
            for i in range(1, nrow - 1):
                for j in range(1, ncol - 1):
                    if (i, j) == (c, c):
                        well_ib[bn] = len(pk)
                    pk.append((len(pk), (L, i, j), cd, pcs, th, rnb, ssv, sse, tht, kv, 0.0, bn))
        theta = THETA_CG
        sig0 = [[(L, i, j), SIG0] for L in range(1) for i in range(nrow) for j in range(ncol)]  # top layer only
        obs = [(f"comp_l{L + 1}", "compaction-cell", (L, c, c)) for L in range(nlay)]
        obs += [(f"es_l{L + 1}", "estress-cell", (L, c, c)) for L in range(nlay)]
        obs += [(bn, "interbed-compaction", (n,)) for bn, n in well_ib.items()]   # 0-based icsubno at the well
    flopy.mf6.ModflowGwfcsub(
        gwf, pname=CSUB, ninterbeds=len(pk), packagedata=pk or None,
        cg_ske_cr=cg, cg_theta=theta, sgm=SGM, sgs=SGS,
        maxsig0=len(sig0) if sig0 else None, stress_period_data={0: sig0} if sig0 else None,
        # PITFALL: compaction is NOT in the head file or the budget file: save it. zdisplacement of layer 1
        # is the land subsidence (sum of the compaction of the column).
        compaction_filerecord=f"{GWF}.csub.cmp", compaction_interbed_filerecord=f"{GWF}.csub.cmpi",
        compaction_coarse_filerecord=f"{GWF}.csub.cmpc", compaction_inelastic_filerecord=f"{GWF}.csub.cmpv",
        compaction_elastic_filerecord=f"{GWF}.csub.cmpe", zdisplacement_filerecord=f"{GWF}.csub.zdis",
        observations={f"{GWF}.csub.obs.csv": obs}, **opts)

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])
    return sim


def read_csub(ws: Path, gwf: str = GWF):
    """Land subsidence (z-displacement of layer 1) and total compaction, all saved times: (times, zdis, comp)."""
    z = flopy.utils.HeadFile(str(ws / f"{gwf}.csub.zdis"), text="CSUB-ZDISPLACE", precision="double")
    cp = flopy.utils.HeadFile(str(ws / f"{gwf}.csub.cmp"), text="CSUB-COMPACTION", precision="double")
    return np.array(z.get_times()), z.get_alldata(), cp.get_alldata()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="delay", choices=["coarse", "nodelay", "delay", "subsidence"])
    ap.add_argument("--ws", default="csub_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--nstp", type=int, default=None, help="time steps per transient period (default per mode)")
    ap.add_argument("--ndelaycells", type=int, default=None, help="delay-bed cells (odd; default 19)")
    ap.add_argument("--pcs0", type=float, default=0.0,
                    help="delay mode: pcs0 offset of the delay bed (HEAD_BASED: negative = overconsolidated; "
                         "a positive value is a no-op, P1)")
    a = ap.parse_args()
    ws = Path(a.ws)
    sim = build(ws, a.exe, a.mode, a.nstp, a.ndelaycells, a.pcs0)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    t, zd, cp = read_csub(ws)
    mg = sim.get_model(GWF).modelgrid
    c = zd.shape[2] // 2
    top = zd[:, 0, c, -1] if a.mode == "delay" else zd[:, 0, c, c]
    i = int(np.argmax(np.abs(top)))
    area = np.outer(mg.delc, mg.delr)
    vol = float((cp[-1] * area[None]).sum())
    print(f"mode={a.mode}  land subsidence at the well/CSUB column: max={top[i]:.6f} m at t={t[i]:.1f} d  "
          f"final={top[-1]:.6f} m  compacted volume final={vol:.4f} m3")


if __name__ == "__main__":
    main()
