"""EFL03 reference: uniform gradient through a block with rotated horizontal anisotropy (XT3D).

run(ws, n=41, xt3d=True)  -- xt3d=False is the trap.
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX = 400.0
K1, K2, ANG = 20.0, 2.0, 30.0
G = 0.002


def run(ws, n=41, xt3d=True):
    d = LX / (n - 1)                      # boundary cells centred on the block edges
    sim = flopy.mf6.MFSimulation(sim_name="efl03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-11,
                         linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=10.0, botm=0.0,
                            xorigin=-d / 2, yorigin=-d / 2)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K1, k22=K2, angle1=ANG,
                            xt3doptions=("xt3d" if xt3d else None), save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    xc = np.arange(n) * d
    bnd = []
    for i in range(n):
        for j in range(n):
            if i in (0, n - 1) or j in (0, n - 1):
                bnd.append([(0, i, j), 50.0 - G * xc[j]])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    spd = gwf.output.budget().get_data(text="DATA-SPDIS")[0]
    c = n // 2
    node = c * n + c + 1
    rec = spd[spd["node"] == node][0]
    return {"qx_m_per_d": float(rec["qx"]), "qy_m_per_d": float(rec["qy"])}


def analytic():
    a = np.radians(ANG)
    kxx = K1 * np.cos(a)**2 + K2 * np.sin(a)**2
    kxy = (K1 - K2) * np.sin(a) * np.cos(a)
    return {"qx_m_per_d": kxx * G, "qy_m_per_d": kxy * G}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, analytic())
