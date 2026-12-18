"""MFL01 reference: two-layer steady model with a diagonal fault (HFB) cutting only the lower layer.

run(ws, faces="both", hydchr_trap=False, layers=(1,), shift=0.0)
  faces="both"   : barrier on every column- and row-face whose two cell centres lie on opposite sides of the trace
  faces="col"    : trap - barrier only on one column-face per row (staircase leaks through row-faces)
  hydchr_trap    : trap - gouge K used as HYDCHR (not divided by width)
  layers=(0, 1)  : trap - barrier also put in the (unfaulted) alluvium
  shift          : move trace east by `shift` m (sensitivity of staircase choice)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NROW, NCOL, D = 40, 60, 50.0
KF, WF = 0.001, 0.25
P0, P1 = (880.0, 0.0), (2180.0, 2000.0)
QW = 2000.0
WELL = (2475.0, 1025.0)
OBS = {"h_obsW_m": (1225.0, 1425.0), "h_obsE_m": (2025.0, 575.0)}


def rc(x, y):
    return int((2000.0 - y) // D), int(x // D)


def side(x, y, shift=0.0):
    (x0, y0), (x1, y1) = P0, P1
    x0 += shift; x1 += shift
    return np.sign((x1 - x0) * (y - y0) - (y1 - y0) * (x - x0))


def hfb_pairs(faces="both", shift=0.0):
    xc = (np.arange(NCOL) + 0.5) * D
    yc = 2000.0 - (np.arange(NROW) + 0.5) * D
    S = np.array([[side(xc[j], yc[i], shift) for j in range(NCOL)] for i in range(NROW)])
    pairs = []
    if faces == "both":
        for i in range(NROW):
            for j in range(NCOL - 1):
                if S[i, j] != S[i, j + 1]:
                    pairs.append(((i, j), (i, j + 1)))
        for i in range(NROW - 1):
            for j in range(NCOL):
                if S[i, j] != S[i + 1, j]:
                    pairs.append(((i, j), (i + 1, j)))
    else:  # one column face per row at the trace crossing of the row centre line
        for i in range(NROW):
            for j in range(NCOL - 1):
                if S[i, j] != S[i, j + 1]:
                    pairs.append(((i, j), (i, j + 1)))
    return pairs


def run(ws, faces="both", hydchr_trap=False, layers=(1,), shift=0.0):
    sim = flopy.mf6.MFSimulation(sim_name="mfl01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=50.0, botm=[20.0, -40.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[3.0, 10.0], k33=[0.3, 1.0])
    flopy.mf6.ModflowGwfic(gwf, strt=40.0)
    chd = [[(k, i, 0), 46.0] for k in range(2) for i in range(NROW)] + [[(0, i, NCOL - 1), 30.0] for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.200 / 365.0)
    wi, wj = rc(*WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, wi, wj), -QW]])
    hc = KF if hydchr_trap else KF / WF
    spd = [[(k, *a), (k, *b), hc] for k in layers for a, b in hfb_pairs(faces, shift)]
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=spd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()
    out = {}
    for k, (x, y) in OBS.items():
        i, j = rc(x, y)
        out[k] = float(h[1, i, j])
    c = gwf.output.budget().get_data(text="CHD")[0]
    east = [1 + i * NCOL + NCOL - 1 for i in range(NROW)]
    out["q_river_m3_per_d"] = float(-c["q"][np.isin(c["node"], east)].sum())
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
