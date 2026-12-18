"""HSP08 reference: largest total well-field rate (two wells, equal split) for which land subsidence at the town
benchmark stays <= 0.100 m after 15 years. CSUB, default effective-stress formulation with specified storages,
no-delay + delay interbeds in the aquifer. Bisection on the rate."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
N, D = 51, 100.0
TOP, BOTM = 60.0, [40.0, -30.0]
KH, KV = [0.01, 1.5], [0.002, 0.15]
H0 = 55.0
SS_CG = 1.5e-6 / FT
ND = dict(b=3.0, ssv=2.5e-4, sse=8.0e-6)                          # no-delay interbeds (1/m)
DL = dict(n=6, b=3.0, ssv=3.5e-4, sse=1.0e-5, kv=3.0e-6)            # delay interbeds, kv m/d
PCS_OFFSET = 5.0                                                    # m of water above initial effective stress
WELLS = [(25, 20), (25, 29)]       # (row, col): x = 2050 and 2950 m, y = 2550 m
BENCH = (25, 25)                   # x = 2550, y = 2550
YEARS = 15.0
LIMIT = 0.100


def run_rate(ws, q_lps, pcs0=PCS_OFFSET, nlens=DL["n"], blens=DL["b"], sscg=SS_CG, output="total", nstp=90):
    sim = flopy.mf6.MFSimulation(sim_name="hsp08", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (YEARS * 365.25, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, steady_state={0: True}, transient={1: True})
    chd = [[(k, i, j), H0] for k in (0, 1) for i in range(N) for j in range(N) if i in (0, N - 1) or j in (0, N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    q = q_lps * 86.4 / len(WELLS)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(1, *w), -q] for w in WELLS]})
    pd, ib = [], 0
    for i in range(1, N - 1):
        for j in range(1, N - 1):
            pd.append([ib, (1, i, j), "nodelay", pcs0, ND["b"], 1.0, ND["ssv"], ND["sse"], 0.4, 0.0, 0.0]); ib += 1
            pd.append([ib, (1, i, j), "delay", pcs0, blens, float(nlens), DL["ssv"], DL["sse"], 0.45, DL["kv"], 0.0]); ib += 1
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=len(pd), cg_ske_cr=sscg, cg_theta=0.3, packagedata=pd,
                             compaction_filerecord="c.cmp", compaction_interbed_filerecord="ib.cmp")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:      # only seen in trap variants at very high rates (heads near the aquifer top): treat as exceeding
        return float("inf")
    if output == "total":
        f = flopy.utils.HeadFile(os.path.join(ws, "c.cmp"), text="CSUB-COMPACTION")
    else:
        f = flopy.utils.HeadFile(os.path.join(ws, "ib.cmp"), text="CSUB-INTERBED")
    c = f.get_data(totim=f.get_times()[-1])
    return float(c[:, BENCH[0], BENCH[1]].sum())


def solve(ws, lo=5.0, hi=260.0, tol=0.05, **kw):
    """bisection on the total rate (L/s) for subsidence(15 yr) = LIMIT; subsidence increases with rate."""
    log = []
    s_lo, s_hi = run_rate(ws, lo, **kw), run_rate(ws, hi, **kw)
    log += [(lo, s_lo), (hi, s_hi)]
    if s_lo > LIMIT:
        return {"max_rate_L_per_s": lo, "_log": log, "_flag": "limit exceeded at lower bracket"}
    if s_hi < LIMIT:
        return {"max_rate_L_per_s": hi, "_log": log, "_flag": "limit not reached at upper bracket"}
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        s = run_rate(ws, mid, **kw)
        log.append((mid, s))
        if s > LIMIT:
            hi = mid
        else:
            lo = mid
    return {"max_rate_L_per_s": 0.5 * (lo + hi), "_log": log}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    args = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    ws = args.pop("ws", os.path.join(here, "run"))
    ans = solve(ws, **args)
    print(ans)
    out = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(out, open(os.path.join(here, "answer.json") if ws == os.path.join(here, "run") else os.path.join(ws, "result.json"), "w"), indent=1)
    json.dump(ans["_log"], open(os.path.join(ws, "bisection_log.json"), "w"))
