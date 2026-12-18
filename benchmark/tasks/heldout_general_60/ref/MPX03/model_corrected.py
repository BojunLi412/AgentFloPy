"""MPX03 reference: excavation dewatering with sheet piles (HFB) and a jet-grout bottom seal installed
on day 20 through the TVK utility; dewatering rate and monitoring head recorded with OBS.

Key MF6 behaviour: TVK 'K' changes only K11 (and K22 when K22 was not read); the vertical K33 array keeps
its old value even when K33 was never specified in NPF. An isotropic seal needs K and K33 in TVK.
Run: python model_corrected.py | --verify | --traps

CORRECTED COPY of model.py (2026-10-07, see CORRECTION.md). Differences from model.py:
  1. PIT is (1460, 1520, 1460, 1520): a 60 m x 60 m pit made of 3 x 3 whole 20 m cells (cell centres 1470, 1490,
     1510 m). model.py tested the cell centres against (1470, 1530) with strict inequalities, which selects
     2 x 2 cells (a 40 m x 40 m pit).
  2. build_run asserts the number of pit cells.
  3. Outputs go to answer_corrected.json, verify_corrected.json and traps_corrected/ so that the files written by
     model.py are not overwritten.
"""
import json, os, sys
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

SPD = 86400.0
L, D = 3000.0, 20.0   # prescribed uniform grid: 150 x 150 cells of 20 m (pit flux is grid-sensitive)
TOPS = [10.0, 0.0, -6.0, -30.0]            # ground, L1 bottom, L2 bottom, L3 bottom
KH = [1.5e-4 * SPD, 1.5e-4 * SPD, 6.0e-4 * SPD]
SY1 = 0.18
SS = [1.0e-4, 1.0e-4, 5.0e-5]
H0 = 8.0
PIT = (1460.0, 1520.0, 1460.0, 1520.0)      # x0, x1, y0, y1: 60 m pit on the 20 m grid lines (3 x 3 cells)
H_PIT = 0.5
K_WALL, T_WALL = 5.0e-9, 0.012              # sheet pile (interlocks): m/s, m; driven through layer 1 only
K_SEAL = 1.0e-8 * SPD                       # jet grout, isotropic, m/d
XM, YM = 1630.0, 1510.0                     # monitoring well (screened in layer 3)


def grid(d=D):
    return np.full(int(round(L / d)), d), 0


def build_run(ws, dt=0.5, seal_k33=True, iconvert_ok=True, hfb_units_ok=True, seal=True, d=D, wall_layers=(0,)):
    delr, nout = grid(d)
    n = len(delr)
    xe = np.r_[0.0, np.cumsum(delr)] - delr[:nout].sum()   # core starts at x = 0
    xc = 0.5 * (xe[:-1] + xe[1:]); yc = L - xc
    X, Y = np.meshgrid(xc, yc)
    inpit = (X > PIT[0]) & (X < PIT[1]) & (Y > PIT[2]) & (Y < PIT[3])
    pit_cells = list(zip(*np.where(inpit)))
    assert len(pit_cells) == round(60.0 / d) ** 2, f"pit has {len(pit_cells)} cells"   # 9 cells on the 20 m grid
    nstp = int(round(20.0 / dt))
    sim = flopy.mf6.MFSimulation(sim_name="mpx03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(20.0, nstp, 1.0), (20.0, nstp, 1.0)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200,
                         inner_maximum=500, linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    botm = [np.full((n, n), z) for z in TOPS[1:]]
    flopy.mf6.ModflowGwfdis(g, nlay=3, nrow=n, ncol=n, delr=delr, delc=delr, top=TOPS[0], botm=botm)
    npf = flopy.mf6.ModflowGwfnpf(g, icelltype=[1, 0, 0], k=KH, save_specific_discharge=True)
    if seal:
        cells = [(1, i, j) for i, j in pit_cells]
        rec = [[c, "K", K_SEAL] for c in cells]
        if seal_k33:
            rec += [[c, "K33", K_SEAL] for c in cells]
        npf.tvk.initialize(filename="gwf.tvk", perioddata={1: rec})
    flopy.mf6.ModflowGwfsto(g, iconvert=[1 if iconvert_ok else 0, 0, 0], sy=SY1, ss=SS,
                            transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    edge = [(i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    chd = [[(l, i, j), H0, "regional"] for l in range(3) for i, j in edge]
    chd += [[(0, i, j), H_PIT, "pit"] for i, j in pit_cells]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd, boundnames=True, save_flows=True,
                            observations={"pit.obs.csv": [("pit_q", "CHD", "pit")]})
    # sheet-pile ring in layers 1-2 on the pit perimeter faces
    hyd = (K_WALL * SPD if hfb_units_ok else K_WALL) / T_WALL
    hfb = []
    for l in wall_layers:
        for i, j in pit_cells:
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                if (i + di, j + dj) not in pit_cells:
                    hfb.append([(l, i, j), (l, i + di, j + dj), hyd])
    flopy.mf6.ModflowGwfhfb(g, stress_period_data=hfb)
    # monitoring well: cell centre at the 20 m grid; on finer test grids the 2-4 cells sharing the point are averaged
    ii = [i for i in range(n) if abs(yc[i] - YM) <= delr[i] / 2 + 1e-6]
    jj = [j for j in range(n) if abs(xc[j] - XM) <= delr[j] / 2 + 1e-6]
    mon = [(f"mon_{a}_{b}", "HEAD", (2, i, j)) for a, i in enumerate(ii) for b, j in enumerate(jj)]
    flopy.mf6.ModflowUtlobs(g, continuous={"head.obs.csv": mon})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    q = pd.read_csv(os.path.join(ws, "pit.obs.csv"))
    h = pd.read_csv(os.path.join(ws, "head.obs.csv"))
    qd = lambda t: -float(np.interp(t, q.time, q.PIT_Q))   # CHD obs: + into aquifer; pit inflow = -
    return {"dewatering_day15_L_per_s": qd(15.0) / SPD * 1000.0,
            "dewatering_day40_L_per_s": qd(40.0) / SPD * 1000.0,
            "head_monitor_L3_day40_m": float(np.mean([np.interp(40.0, h.time, h[c]) for c in h.columns if c != "time"]))}


def restart_formulation(ws):
    """Alternative to TVK: run days 0-20, then a new simulation for days 20-40 with the sealed K/K33
    arrays written directly in NPF and initial heads = heads at day 20."""
    r1 = build_run(os.path.join(ws, "p1"), seal=False)
    hds = flopy.utils.HeadFile(os.path.join(ws, "p1", "gwf.hds"))
    h20 = hds.get_data(totim=20.0)
    sim = flopy.mf6.MFSimulation.load(sim_ws=os.path.join(ws, "p1"), verbosity_level=0, exe_name=MF6)
    sim.set_sim_path(os.path.join(ws, "p2"))
    sim.tdis.nper = 1
    sim.tdis.perioddata = [(20.0, 40, 1.0)]
    g = sim.get_model("gwf")
    delr, nout = grid(D)
    n = len(delr)
    xe = np.r_[0.0, np.cumsum(delr)] - delr[:nout].sum()
    xc = 0.5 * (xe[:-1] + xe[1:]); yc = L - xc
    X, Y = np.meshgrid(xc, yc)
    inpit = (X > PIT[0]) & (X < PIT[1]) & (Y > PIT[2]) & (Y < PIT[3])
    k = np.array([np.full((n, n), kk) for kk in KH]); k[1][inpit] = K_SEAL
    g.npf.k = k; g.npf.k33 = k.copy()
    g.ic.strt = h20
    sim.write_simulation(silent=True); sim.run_simulation(silent=True)
    q = pd.read_csv(os.path.join(ws, "p2", "pit.obs.csv")); h = pd.read_csv(os.path.join(ws, "p2", "head.obs.csv"))
    return {"dewatering_day15_L_per_s": r1["dewatering_day15_L_per_s"],
            "dewatering_day40_L_per_s": -float(q.PIT_Q.iloc[-1]) / SPD * 1000.0,
            "head_monitor_L3_day40_m": float(h.iloc[-1, 1:].mean())}


KEYS = ("dewatering_day15_L_per_s", "dewatering_day40_L_per_s", "head_monitor_L3_day40_m")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary_dt0.5": build_run(os.path.join(WORK, "primary")),
               "dt0.25": build_run(os.path.join(WORK, "dt025"), dt=0.25),
               "grid10m": build_run(os.path.join(WORK, "d10"), d=10.0),
               "restart_without_tvk": restart_formulation(os.path.join(WORK, "restart"))}
        json.dump(out, open(os.path.join(HERE, "verify_corrected.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps_corrected", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("tvk_K_only_no_K33", build_run(os.path.join(WORK, "t1"), seal_k33=False))
        trap_out("sto_iconvert0_sy_ignored", build_run(os.path.join(WORK, "t2"), iconvert_ok=False))
        trap_out("hfb_hydchr_from_m_per_s", build_run(os.path.join(WORK, "t3"), hfb_units_ok=False))
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer_corrected.json"), "w"), indent=1)
