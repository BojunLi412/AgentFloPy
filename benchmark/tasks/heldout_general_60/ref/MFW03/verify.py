"""MFW03 verification: alternative formulation of the lake.
Each lake-aquifer connection is replaced by a GHB whose conductance is computed by hand from the task data
(vertical: A / (1/BEDLEAK + 0.5*thickness/Kv); horizontal: A_sat / (1/BEDLEAK + 25 m/Kh), with A_sat using the
saturated part of the layer-1 face at the lake stage), and the lake stage is found by bisection on the lake
water balance  rain - evap + creek + groundwater - weir(stage) = 0, with the weir equation
Q = 2/3 * 0.61 * w * d * sqrt(2 g d) (g in m/d^2).  Also reports the LAK budget closure of the reference.
"""
import json
import numpy as np
import flopy
import model
from model import *


def gw_exchange(S, tag="verify_ghb"):
    lm = lake_mask()
    ws = RUNROOT / "MFW03" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="v", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10, outer_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="v", save_flows=True)
    idom = np.ones((3, N, N), dtype=int)
    idom[lm] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=N, ncol=N, delr=D, delc=D, top=TOPS[0], botm=TOPS[1:], idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=KV)
    flopy.mf6.ModflowGwfic(gwf, strt=35.0)
    chd = [[(k, i, 0), HW] for k in range(3) for i in range(N)] + [[(k, i, N - 1), HE] for k in range(3) for i in range(N)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, i, j), RCH] for i in range(N) for j in range(N) if not lm[0, i, j]])
    ghb = []
    blv, blh = KBV / TBV, KBH / TBH
    for k in range(2):
        for i in range(N):
            for j in range(N):
                if not lm[k, i, j]:
                    continue
                if not lm[k + 1, i, j]:
                    thick = TOPS[k + 1] - TOPS[k + 2]
                    c = D * D / (1 / blv + 0.5 * thick / KV)
                    ghb.append([(k + 1, i, j), S, c])
                for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    ii, jj = i + di, j + dj
                    if 0 <= ii < N and 0 <= jj < N and not lm[k, ii, jj]:
                        thick = TOPS[k] - TOPS[k + 1]
                        if k == 0:
                            thick = min(max(S - TOPS[1], 0.0), thick)
                        c = thick * D / (1 / blh + (D / 2) / KH)
                        ghb.append([(k, ii, jj), S, c])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="v.cbc", saverecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    q = gwf.output.budget().get_data(text="GHB")[0]["q"]
    return -float(q.sum())       # + = aquifer -> lake


def weir(S):
    d = max(S - CREST, 0.0)
    g = 9.80665 * 86400.0 ** 2
    return 2.0 / 3.0 * 0.61 * WWID * d * np.sqrt(2 * g * d)


def balance(S):
    area = lake_mask()[0].sum() * D * D
    return area * (RAIN - EVAP) + QCREEK + gw_exchange(S) - weir(S)


if __name__ == "__main__":
    ref = json.loads((model.HERE / "answer.json").read_text())
    lo, hi = CREST, CREST + 0.2
    flo, fhi = balance(lo), balance(hi)
    assert flo > 0 > fhi
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        f = balance(mid)
        if f > 0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-6:
            break
    S = 0.5 * (lo + hi)
    alt = {"lake_stage_m": S, "outlet_discharge_L_per_s": weir(S) / 86.4,
           "net_groundwater_inflow_to_lake_m3_per_d": gw_exchange(S)}
    r = model.run("reference")
    closure = r["rain"] + r["evap"] + r["inflow"] + r["gw_net_into_lake_m3_per_d"] - r["outlet_m3_per_d"]
    out = {"reference": ref, "ghb_plus_hand_weir": alt, "lak_budget_closure_m3_per_d": closure,
           "weir_check_at_ref_stage_L_per_s": weir(ref["lake_stage_m"]) / 86.4}
    print(json.dumps(out, indent=1))
    (model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
