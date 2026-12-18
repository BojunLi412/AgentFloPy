"""HSP04 reference: managed-aquifer-recharge basin operated at run time through the MF6 API.
Daily: available diversion D = min(0.15*max(Qr - 7.0, 0), 0.30) m3/s with Qr evaluated at the middle of the day;
the basin receives D for the day unless the piezometer under the basin centre was above 27.0 m at the end of the
previous day (then nothing that day). Basin flux = D * 86400 / basin area on the 20 basin cells."""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
N, D = 50, 40.0
TOP, BOT = 30.0, 0.0
K, SY, SS = 15.0, 0.20, 1.0e-5
H_WEST = 20.0
RCH_NAT = 0.10 / 365.25
BASIN = (800.0, 1000.0, 1120.0, 1280.0)    # x0, x1, y0, y1 (y measured north from the south edge)
P1 = (900.0, 1180.0)
H_CAP = 27.0
NDAY = 365


def river_flow(t):
    return 6.0 + 4.0 * np.sin(2.0 * np.pi * (t - 60.0) / 365.0)


def diversion(t_mid):
    return min(0.15 * max(river_flow(t_mid) - 7.0, 0.0), 0.30)


def basin_cells(flip=False):
    cells = []
    for i in range(N):
        for j in range(N):
            x = (j + 0.5) * D
            y = (N - i - 0.5) * D if not flip else (i + 0.5) * D
            if BASIN[0] < x < BASIN[1] and BASIN[2] < y < BASIN[3]:
                cells.append((i, j))
    return cells


def build(ws, sy=SY, iconvert=1, flip=False, newton=True, dvclose=1e-7):
    sim = flopy.mf6.MFSimulation(sim_name="hsp04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (float(NDAY), NDAY, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="" if newton else None)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=dvclose, inner_dvclose=dvclose * 0.01,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=1)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=SS, sy=sy, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), H_WEST] for i in range(N)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH_NAT, pname="natural")
    cells = basin_cells(flip)
    flopy.mf6.ModflowGwfrch(gwf, pname="basin", filename="gwf.basin.rch",
                            stress_period_data={0: [[(0, *c), 0.0] for c in cells], 1: [[(0, *c), 0.0] for c in cells]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    return cells


def run(ws, lag=0, area_factor=1.0, write_bound=False, **bk):
    cells = build(ws, **bk)
    area = (BASIN[1] - BASIN[0]) * (BASIN[3] - BASIN[2])
    assert abs(len(cells) * D * D - area) < 1e-6
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    head = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    arr = mf6.get_value_ptr(mf6.get_var_address("BOUND" if write_bound else "RECHARGE", "GWF", "BASIN"))
    pi, pj = int((2000.0 - P1[1]) // D), int(P1[0] // D)
    if bk.get("flip"):
        pi = N - 1 - pi
    kp = pi * N + pj
    h_end, closed, delivered = [], 0, 0.0
    hmax = -1e9
    while mf6.get_current_time() < mf6.get_end_time():
        dt = mf6.get_time_step()
        mf6.prepare_time_step(dt)
        t_end = mf6.get_current_time()
        t_start = t_end - dt
        if t_start >= 1.0 - 1e-9:
            day_mid = (t_start - 1.0) + 0.5           # operating-day clock starts at 0
            dvr = diversion(day_mid)
            if len(h_end) > lag and h_end[-1 - lag] > H_CAP:
                dvr = 0.0
                closed += 1
            flux = dvr * 86400.0 / (area * area_factor)
            if write_bound:
                arr[:, 0] = flux
            else:
                arr[:] = flux
            delivered += dvr * 86400.0
        mf6.prepare_solve()
        for _ in range(200):
            if mf6.solve():
                break
        else:
            raise RuntimeError("no convergence")
        mf6.finalize_solve()
        mf6.finalize_time_step()
        if t_start >= 1.0 - 1e-9:
            h_end.append(float(head[kp]))
    mf6.finalize()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    vol = 0.0
    for t in cbc.get_times():
        if t > 1.0 + 1e-9:
            rec = cbc.get_data(text="             RCH", totim=t, full3D=False)   # exact text: list RCH = basin
            vol += float(rec[0]["q"].sum())
    assert write_bound or area_factor != 1.0 or abs(vol - delivered) < 1e-6 * max(1.0, delivered)   # budget == imposed diversions
    return {"mar_volume_m3": vol, "peak_head_P1_m": max(h_end), "_closed_days": closed, "_delivered_m3": float(delivered)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    args = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    ws = args.pop("ws", os.path.join(here, "run"))
    ans = run(ws, **args)
    print(ans)
    out = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(out, open(os.path.join(here, "answer.json") if ws == os.path.join(here, "run") else os.path.join(ws, "result.json"), "w"), indent=1)
