"""HSP03 reference: three-well field with priority shut-down / restart driven by a monitoring-well head, applied at run
time through the MF6 API (daily decisions from the head at the end of the previous day)."""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
NR, NC, D = 40, 60, 50.0
TOP, BOT = 40.0, 0.0
K, SY, SS = 25.0, 0.15, 1.0e-5
STAGE, RBOT = 35.0, 33.0
BED_K, BED_W, BED_B = 0.3, 12.0, 1.5         # m/d, m, m
RIV_COND = BED_K * BED_W * D / BED_B         # per 50 m reach cell
RCH_INIT = 0.15 / 365.25
GPM = 3.785411784e-3 * 1440.0
Q_WELL = 400.0 * GPM
WELLS = [(12, 20), (12, 30), (12, 40)]       # priority order W1, W2, W3 (row, col)
MW = (12, 38)
H_OFF, H_ON = 34.2, 34.32
NDAY = 365


def build(ws, sy=SY, iconvert=1, riv_cond=RIV_COND, steady_init=True, newton=True, dvclose=1e-7, flip_rows=False):
    sim = flopy.mf6.MFSimulation(sim_name="hsp03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (float(NDAY), NDAY, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="" if newton else None)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=dvclose, inner_dvclose=dvclose * 0.01,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NR, ncol=NC, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=1)
    flopy.mf6.ModflowGwfic(gwf, strt=36.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=SS, sy=sy, steady_state={0: True} if steady_init else None, transient={1: True} if steady_init else {0: True})
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, 0, j), STAGE, riv_cond, RBOT] for j in range(NC)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge={0: RCH_INIT, 1: 0.0})
    wl = [((NR - 1 - r) if flip_rows else r, c) for r, c in WELLS]
    flopy.mf6.ModflowGwfwel(gwf, pname="field", stress_period_data={0: [[(0, *w), 0.0] for w in wl],
                                                                    1: [[(0, *w), -Q_WELL] for w in wl]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)


def run(ws, lag=0, write_bound=False, **bk):
    build(ws, **bk)
    mwr = (NR - 1 - MW[0]) if bk.get("flip_rows") else MW[0]
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    head = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    arr = mf6.get_value_ptr(mf6.get_var_address("BOUND" if write_bound else "Q", "GWF", "FIELD"))
    kmw = mwr * NC + MW[1]
    on = [True, True, True]
    h_end, status_log, n_off = [], [], 0
    while mf6.get_current_time() < mf6.get_end_time():
        dt = mf6.get_time_step()
        mf6.prepare_time_step(dt)
        t_start = mf6.get_current_time() - mf6.get_time_step()
        if t_start >= 1.0 - 1e-9:
            if len(h_end) > lag:
                h = h_end[-1 - lag]
                if h < H_OFF and any(on):
                    k = max(i for i in range(3) if on[i]); on[k] = False; n_off += 1
                elif h > H_ON and not all(on):
                    k = min(i for i in range(3) if not on[i]); on[k] = True
            for i in range(3):
                q = -Q_WELL if on[i] else 0.0
                if write_bound:
                    arr[i, 0] = q
                else:
                    arr[i] = q
            status_log.append(tuple(on))
        mf6.prepare_solve()
        for _ in range(200):
            if mf6.solve():
                break
        else:
            raise RuntimeError("no convergence")
        mf6.finalize_solve()
        mf6.finalize_time_step()
        if t_start >= 1.0 - 1e-9:
            h_end.append(float(head[kmw]))
    mf6.finalize()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    vol = sum(-float(r["q"].sum()) for r, t in zip(cbc.get_data(text="WEL"), cbc.get_times()) if t > 1.0 + 1e-9)
    return {"volume_pumped_m3": vol, "n_shutdowns": n_off, "_mw_head_day365_m": h_end[-1],
            "_w3_days_on": sum(s[2] for s in status_log), "_min_mw": min(h_end)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    args = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    ws = args.pop("ws", os.path.join(here, "run"))
    ans = run(ws, **args)
    print(ans)
    out = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(out, open(os.path.join(here, "answer.json") if ws == os.path.join(here, "run") else os.path.join(ws, "result.json"), "w"), indent=1)
