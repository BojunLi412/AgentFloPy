"""MFL05 reference: steady pumping in a fractured limestone with rotated horizontal anisotropy (XT3D).

run(ws, d0=5.0, fac=1.08, dmax=50.0, xt3d=True, angle_trap=False, k22_trap=False)
"""
import json, os
import flopy
import numpy as np
from scipy.interpolate import RegularGridInterpolator

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HALF = 2000.0
K1 = 8.0                       # along strike, m/d
K2 = K1 / 5.0                  # across strike
BEARING = 20.0                 # strike azimuth, degrees clockwise from north
B = 40.0
Q = 1500.0
H0 = 100.0
OBS = {"dd_A_m": (103.0, 282.0), "dd_B_m": (282.0, -103.0)}


def axis(d0, fac, dmax):
    out, x, d = [], d0 / 2, d0
    while x < HALF:
        out.append(d); x += d; d = min(d * fac, dmax)
    out = np.array(out)
    out[-1] -= (out.sum() + d0 / 2) - HALF
    if out[-1] < 0.3 * out[-2]:
        out[-2] += out[-1]; out = out[:-1]
    return np.concatenate([out[::-1], [d0], out])


def run(ws, d0=5.0, fac=1.08, dmax=50.0, xt3d=True, angle_trap=False, k22_trap=False):
    dl = axis(d0, fac, dmax)
    n = dl.size
    c = n // 2
    angle1 = BEARING if angle_trap else 90.0 - BEARING
    sim = flopy.mf6.MFSimulation(sim_name="mfl05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, rcloserecord=[1e-3, "strict"],
                         linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=2000)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=dl, delc=dl, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K1, k22=(K2 / K1 if k22_trap else K2), angle1=angle1,
                            xt3doptions=("xt3d" if xt3d else None))
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    bnd = [[(0, i, j), H0] for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, c, c), -Q]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    s = H0 - gwf.output.head().get_data()[0]
    xc = np.cumsum(dl) - dl / 2 - HALF
    yc = -(np.cumsum(dl) - dl / 2 - HALF)       # row 0 is north
    f = RegularGridInterpolator((yc[::-1], xc), s[::-1, :])
    return {k: float(f((y, x))) for k, (x, y) in OBS.items()}


def analytic_infinite_ellipse():
    """Thiem-type steady drawdown difference check in transformed coordinates (relative to C)."""
    a = np.radians(90.0 - BEARING)
    Te = B * np.sqrt(K1 * K2)
    def r_eff(x, y):
        u = x * np.cos(a) + y * np.sin(a)
        v = -x * np.sin(a) + y * np.cos(a)
        return np.sqrt(u**2 * np.sqrt(K2 / K1) + v**2 * np.sqrt(K1 / K2))
    return {k: (Q / (2 * np.pi * Te), float(r_eff(x, y))) for k, (x, y) in OBS.items()}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
