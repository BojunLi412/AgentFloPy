"""HFW05 reference: interpret a constant-rate pumping test with a partially penetrating well in an
anisotropic confined aquifer -> fit Kh and Ss (report T = Kh*b and S = Ss*b) on a radial DISV ring grid.

Aquifer top 0 m, bottom -30 m (b = 30 m), confined, Kv = Kh/10, initial head 10 m everywhere, outer radius
8 km no-flow.  15 layers of 2 m (prescribed).  Well: r 0.1 m, screened -2 to -10 m (layers 2-5), 10 L/s for 1 d
(MAW, THIEM, one connection per screened layer).  Piezometers (screens): P1 r=15 m, -4 to -5 m (layer 3);
P2 r=15 m, -27 to -28 m (layer 14); P3 r=60 m, -14 to -15 m (layer 8).  Drawdowns at 0.02, 0.1, 0.3, 1.0 d.
Synthetic data: Kh 12 m/d, Ss 4e-6 1/m, rounded to 1 mm.

Grid: central 48-gon (r 1 m) + rings, each split into 48 sectors (straight chords), ring edges growing
geometrically x1.12 from 1 m (max ring width 400 m) to 8 km.  Time: 1 period of 1 d, 240 steps x1.025 (data generated with 480 steps x1.0125); output at the
data times by log-linear interpolation in time between step ends.

Variants (trap fits): maw_single_connection (one connection in layer 2 with screen -2..-10 -> MF6 resets the
screen to that 2 m cell), k33_default (Kv = Kh), report_Ss_as_S (fitted Ss reported as storativity),
coarse_steps (4 time steps ending at the 4 data times)
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NLAY, DZ, B = 15, 2.0, 30.0
H0 = 10.0
RW = 0.1
QW = 10.0e-3 * 86400.0
SCREEN_LAYERS = [1, 2, 3, 4]
PZ = {"P1": (15.0, 2), "P2": (15.0, 13), "P3": (60.0, 7)}
TOBS = [0.02, 0.1, 0.3, 1.0]
KH_TRUE, SS_TRUE = 12.0, 4.0e-6
NSEC = 48


def ring_grid(r0=1.0, f=1.12, rmax=8000.0):
    edges = [r0]
    while edges[-1] < rmax:
        nxt = edges[-1] * f
        edges.append(nxt if nxt - edges[-1] < 400.0 else edges[-1] + 400.0)
    edges = np.array(edges)
    th = np.arange(NSEC) * 2 * np.pi / NSEC - np.pi / NSEC   # sector 0 is centred on the +x axis
    verts, vid = [], {}
    for k, r in enumerate(edges):
        for s in range(NSEC):
            vid[(k, s)] = len(verts)
            verts.append([len(verts), r * np.cos(th[s]), r * np.sin(th[s])])

    def cw(ivs):
        xy = np.array([verts[i][1:] for i in ivs])
        x, y = xy[:, 0], xy[:, 1]
        a2 = (x * np.roll(y, -1) - np.roll(x, -1) * y).sum()
        return ivs if a2 < 0 else ivs[::-1]

    def centroid(ivs):
        xy = np.array([verts[i][1:] for i in ivs])
        x, y = xy[:, 0], xy[:, 1]
        a = x * np.roll(y, -1) - np.roll(x, -1) * y
        A = a.sum() / 2
        return ((x + np.roll(x, -1)) * a).sum() / (6 * A), ((y + np.roll(y, -1)) * a).sum() / (6 * A)

    cell2d, rc = [], []
    ivs = cw([vid[(0, s)] for s in range(NSEC)])
    cell2d.append([0, 0.0, 0.0, len(ivs)] + ivs)
    rc.append(0.0)
    for k in range(len(edges) - 1):
        for s in range(NSEC):
            s1 = (s + 1) % NSEC
            ivs = cw([vid[(k, s)], vid[(k + 1, s)], vid[(k + 1, s1)], vid[(k, s1)]])
            cx, cy = centroid(ivs)
            cell2d.append([len(cell2d), cx, cy, 4] + ivs)
            rc.append(np.hypot(cx, cy))
    return verts, cell2d, np.array(rc), edges


GRID = None


def simulate(Kh, Ss, variant="reference", tag="run", nstp=240, tsm=1.025, grid_kw=None):
    global GRID
    if grid_kw is not None:
        grid = ring_grid(**grid_kw)
    else:
        if GRID is None:
            GRID = ring_grid()
        grid = GRID
    verts, cell2d, rc, edges = grid
    ncpl = len(cell2d)
    ws = RUNROOT / "HFW05" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="hfw05", sim_ws=str(ws), exe_name=MF6)
    if variant == "coarse_steps":
        pdata = [(TOBS[0], 1, 1.0)] + [(TOBS[i] - TOBS[i - 1], 1, 1.0) for i in range(1, 4)]
        flopy.mf6.ModflowTdis(sim, nper=4, perioddata=pdata, time_units="days")
    else:
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, nstp, tsm)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-11,
                         linear_acceleration="bicgstab", inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hfw05")
    botm = [-(k + 1) * DZ for k in range(NLAY)]
    flopy.mf6.ModflowGwfdisv(gwf, nlay=NLAY, ncpl=ncpl, nvert=len(verts), top=0.0, botm=botm,
                             vertices=verts, cell2d=cell2d, length_units="meters")
    kv = Kh if variant == "k33_default" else Kh / 10.0
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=Kh, k33=kv)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=Ss, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    if variant == "wel_uniform":       # verification only: uniform flux along the screen (Hantush assumption)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, 0), -QW / len(SCREEN_LAYERS)] for k in SCREEN_LAYERS])
    else:
        if variant == "maw_single_connection":
            conn = [[0, 0, (1, 0), -2.0, -10.0, 0.0, 0.0]]
        else:
            conn = [[0, i, (k, 0), -DZ * k, -DZ * (k + 1), 0.0, 0.0] for i, k in enumerate(SCREEN_LAYERS)]
        flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1,
                                packagedata=[[0, RW, -DZ * (SCREEN_LAYERS[-1] + 1), H0, "THIEM", len(conn)]],
                                connectiondata=conn, perioddata=[[0, "rate", -QW]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hfw05.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError(tag)
    hf = gwf.output.head()
    times = np.array(hf.get_times())
    allh = hf.get_alldata().reshape(len(times), NLAY, -1)
    idx = np.array([0] + [1 + NSEC * k for k in range(len(edges) - 1)])   # sector-0 cells, inner -> outer
    rr = rc[idx]
    tt = np.concatenate([[0.0], times])
    out = {}
    for name, (r, lay) in PZ.items():
        k = np.searchsorted(rr, r) - 1
        w = (np.log(r) - np.log(rr[k])) / (np.log(rr[k + 1]) - np.log(rr[k]))
        s_t = np.concatenate([[0.0], H0 - ((1 - w) * allh[:, lay, idx[k]] + w * allh[:, lay, idx[k + 1]])])
        for t in TOBS:
            j = int(np.argmin(np.abs(tt - t)))
            if abs(tt[j] - t) < 1e-9:
                v = s_t[j]
            else:
                j = int(np.searchsorted(tt, t))
                lt0, lt1 = np.log(tt[j - 1]), np.log(tt[j])
                v = s_t[j - 1] + (s_t[j] - s_t[j - 1]) * (np.log(t) - lt0) / (lt1 - lt0)
            out[f"{name}_{t:g}"] = float(v)
    for f in ws.glob("*.hds"):
        f.unlink()
    return out


def observations():
    p = HERE / "observations.json"
    if p.exists():
        return json.loads(p.read_text())
    s = simulate(KH_TRUE, SS_TRUE, tag="truth", nstp=480, tsm=1.0125)
    obs = {k: round(v, 3) for k, v in s.items()}
    p.write_text(json.dumps(obs, indent=1))
    return obs


def fit(variant="reference", **kw):
    obs = observations()
    keys = list(obs)

    def resid(p):
        Kh, Ss = np.exp(p)
        s = simulate(Kh, Ss, variant, tag=f"fit_{variant}_{kw.get('nstp', 240)}", **kw)
        return np.array([(s[k] - obs[k]) / 0.001 for k in keys])

    sol = least_squares(resid, x0=np.log([5.0, 1e-5]), diff_step=1e-3, xtol=1e-10, ftol=1e-10)
    Kh, Ss = np.exp(sol.x)
    T, S = Kh * B, Ss * B
    if variant == "report_Ss_as_S":
        S = Ss
    return {"transmissivity_m2_per_d": float(T), "storativity": float(S), "Kh": float(Kh), "Ss": float(Ss),
            "cost": float(sol.cost), "nfev": int(sol.nfev), "max_abs_resid_mm": float(np.abs(sol.fun).max())}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    a = ap.parse_args()
    print("obs", observations())
    res = fit(a.variant)
    print(json.dumps(res, indent=1))
    if a.variant == "reference":
        (HERE / "answer.json").write_text(json.dumps(
            {"transmissivity_m2_per_d": res["transmissivity_m2_per_d"], "storativity": res["storativity"]}, indent=1))
