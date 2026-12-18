"""HFW05 verification at the true parameters (Kh 12 m/d, Kv 1.2 m/d, Ss 4e-6 1/m):
1. Hantush (1961) partial-penetration solution (uniform flux along the screen, piezometer screens averaged)
   vs the same DISV grid driven by a uniform-flux WEL -> checks grid + time discretisation;
2. MAW (uniform well-bore head, the task's well) vs WEL -> size of the uniform-head effect;
3. the synthetic observations (480 steps) vs the 240-step reference model at the true parameters.
"""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1
import model
from model import *


def W_leaky(u, beta):
    if beta == 0:
        return exp1(u)
    f = lambda y: np.exp(-y - beta * beta / (4 * y)) / y
    # split the integral for accuracy
    a = max(u, 1e-12)
    v1, _ = quad(f, a, max(a, 1.0), limit=200)
    v2, _ = quad(f, max(a, 1.0), np.inf, limit=200)
    return v1 + v2


def hantush(r, t, z1, z2, Kh=KH_TRUE, Ss=SS_TRUE, nterm=150):
    T, S = Kh * B, Ss * B
    u = r * r * S / (4 * T * t)
    d, l = 2.0, 10.0                     # screen depths below the aquifer top
    s = exp1(u)
    fac = 2 * B * B / (np.pi ** 2 * (l - d) * (z2 - z1))
    for n in range(1, nterm + 1):
        a = (np.sin(n * np.pi * l / B) - np.sin(n * np.pi * d / B)) * (np.sin(n * np.pi * z2 / B) - np.sin(n * np.pi * z1 / B))
        if abs(a) < 1e-14:
            continue
        beta = n * np.pi * r / B * np.sqrt(0.1)
        s += fac * a / n ** 2 * W_leaky(u, beta)
    return QW / (4 * np.pi * T) * s


if __name__ == "__main__":
    screens = {"P1": (15.0, 4.0, 5.0), "P2": (15.0, 27.0, 28.0), "P3": (60.0, 14.0, 15.0)}
    an = {f"{p}_{t:g}": float(hantush(r, t, z1, z2)) for p, (r, z1, z2) in screens.items() for t in TOBS}
    wel = simulate(KH_TRUE, SS_TRUE, "wel_uniform", tag="verify_wel")
    maw = simulate(KH_TRUE, SS_TRUE, "reference", tag="verify_maw")
    obs = observations()
    out = {"hantush_uniform_flux": an, "mf6_wel_uniform_flux": wel, "mf6_maw_240steps": maw, "observations_480steps": obs,
           "max_rel_diff_wel_vs_hantush": max(abs(wel[k] - an[k]) / an[k] for k in an),
           "max_abs_diff_maw_vs_wel_m": max(abs(maw[k] - wel[k]) for k in an),
           "max_abs_diff_maw240_vs_obs_m": max(abs(maw[k] - obs[k]) for k in an)}
    fits = HERE / "fits.json"
    if fits.exists():
        out["fits"] = json.loads(fits.read_text())
    print(json.dumps(out, indent=1))
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
