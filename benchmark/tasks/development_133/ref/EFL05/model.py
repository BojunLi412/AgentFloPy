"""EFL05 reference: confined aquifer response to an abrupt river-stage rise (erfc solution).

run(ws, dx=5.0, nstp=(100, 200), ss_trap=False)
"""
import json, os
import flopy
import numpy as np
from scipy.special import erfc

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LEN, K, B, S = 20000.0, 25.0, 20.0, 5.0e-3
H0, DH, XOBS = 10.0, 1.5, 1000.0


def run(ws, dx=5.0, nstp=(100, 200), ss_trap=False):
    n = int(round(LEN / dx)) + 1          # column 0 centred on the river bank x = 0
    sim = flopy.mf6.MFSimulation(sim_name="efl05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, time_units="days",
                          perioddata=[(1.0, 1, 1.0), (2.0, nstp[0], 1.03), (6.0, nstp[1], 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=n, delr=dx, delc=1.0, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=(S if ss_trap else S / B), steady_state={0: True},
                            transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, 0), H0]], 1: [[(0, 0, 0), H0 + DH]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = gwf.output.head()
    x = np.arange(n) * dx
    out = {}
    for kper, key in ((1, "rise_2d_m"), (2, "rise_8d_m")):
        h = hds.get_data(kstpkper=(nstp[kper - 1] - 1, kper))[0, 0]
        out[key] = float(np.interp(XOBS, x, h) - H0)
    return out


def analytic(t):
    D = K * B / S
    return DH * erfc(XOBS / (2 * np.sqrt(D * t)))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, analytic(2.0), analytic(8.0))
