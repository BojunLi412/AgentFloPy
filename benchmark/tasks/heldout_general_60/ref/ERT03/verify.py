"""ERT03 verification.
(1) Loading: Langmuir step input forms a self-sharpening front (shock).  Shock speed u = q*C0/(theta*C0+rho_b*S(C0)).
    The C0/2 point of the dispersive travelling wave is offset by delta from the mass-balance shock position;
    delta is computed from the travelling-wave ODE theta*D*dC/dxi = q*C - u*(theta*C + rho_b*S(C)).
(2) Flushing: desorption gives a spreading (rarefaction) wave; concentration C travels with velocity
    v / (1 + rho_b/theta * dS/dC)  (method of characteristics, dispersion neglected).
(3) Grid/time-step refinement."""
import json, os
import numpy as np
from scipy.integrate import solve_ivp, quad
from model import run, RUNROOT, P

here = os.path.dirname(os.path.abspath(__file__))
A = np.pi * (P["diam"] / 2) ** 2; q = P["Q"] / A; th = P["por"]; v = q / th; D = P["alpha"] * v
S = lambda c: P["Smax"] * P["KL"] * c / (1 + P["KL"] * c)
dS = lambda c: P["Smax"] * P["KL"] / (1 + P["KL"] * c) ** 2
rb, c0 = P["rhob"], P["c0"]
M = lambda c: th * c + rb * S(c)
u = q * c0 / M(c0)
xout = P["L"] - P["dx"] / 2          # outlet cell centre used as effluent
# travelling wave: integrate dC/dxi from C0/2 both ways
f = lambda xi, c: (q * c - u * M(c)) / (th * D)
up = solve_ivp(f, [0, -20], [c0 / 2], max_step=0.001, rtol=1e-10, atol=1e-12, dense_output=True)
dn = solve_ivp(f, [0, 20], [c0 / 2], max_step=0.001, rtol=1e-10, atol=1e-12, dense_output=True)
xi = np.concatenate([up.t[::-1], dn.t[1:]]); cc = np.concatenate([up.y[0][::-1], dn.y[0][1:]])
# mass-balance shock position xs (relative to xi=0 at C0/2): integral of M(C) = M(C0)*(xs - xi_min)
Mint = np.trapezoid(M(cc), xi)
xs = xi[0] + Mint / M(c0)
delta = -xs                       # C0/2 point lies delta downstream of the shock
t50_an = (xout - delta) / u
crit = lambda c: 1 + rb / th * dS(c)
t5_an = xout / v * crit(P["cflush"])
an = {"time_breakthrough_25mg_per_L_h": t50_an, "time_after_switch_5mg_per_L_h": t5_an}
base = json.load(open(os.path.join(here, "answer.json")))
fine = run(os.path.join(RUNROOT, "run_fine"), dx=0.125, dt=0.025)
out = {"analytic": an, "shock_retardation": M(c0) / (th * c0), "tw_offset_cm": delta,
       "reference": base, "refined_dx0.125_dt0.025": fine,
       "rel_diff_vs_analytic": {k: base[k] / an[k] - 1 for k in base},
       "rel_diff_refined": {k: fine[k] / base[k] - 1 for k in base}}
json.dump(out, open(os.path.join(here, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
