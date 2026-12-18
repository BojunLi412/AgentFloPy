"""EFL04 reference: steady 1D confined flow through a thin low-K fault (HFB) between two fixed heads.

run(ws, hydchr_trap=False, nrow=1)  hydchr_trap: Kf used as hydchr (not divided by width).
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NCOL, DX, WID, B, K = 50, 40.0, 500.0, 30.0, 12.0
KF, WF = 0.004, 0.60
H1, H2 = 40.0, 35.0


def run(ws, hydchr_trap=False, nrow=1):
    sim = flopy.mf6.MFSimulation(sim_name="efl04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-11)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=NCOL, delr=DX, delc=WID / nrow, top=B, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=38.0)
    chd = [[(0, i, 0), H1] for i in range(nrow)] + [[(0, i, NCOL - 1), H2] for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    hc = KF if hydchr_trap else KF / WF
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, i, 29), (0, i, 30), hc] for i in range(nrow)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0]
    c = gwf.output.budget().get_data(text="CHD")[0]
    qin = float(c["q"][c["q"] > 0].sum())
    return {"Q_m3_per_d": qin, "h_x1180_m": float(h[:, 29].mean()), "h_x1220_m": float(h[:, 30].mean())}


def analytic():
    Lc = (NCOL - 1) * DX
    res = Lc / K + WF / KF
    q = (H1 - H2) / res
    Q = q * WID * B
    h1180 = H1 - q * (1180.0 - 20.0) / K
    h1220 = h1180 - q * (40.0 / K + WF / KF)
    return {"Q_m3_per_d": Q, "h_x1180_m": h1180, "h_x1220_m": h1220}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, analytic())
