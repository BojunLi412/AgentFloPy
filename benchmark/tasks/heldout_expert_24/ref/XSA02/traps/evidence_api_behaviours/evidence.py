"""Minimal evidence models for MF6 6.8.1 API / TVK behaviours (libmf6 from the flopy env, xmipy).

E1  Package input arrays vs BOUND: writing BOUND is silently ignored for WEL, GHB, RIV, DRN, CHD and RCHA;
    the named arrays (Q, BHEAD/COND, STAGE, ELEV, HEAD, RECHARGE) take effect.  NPF K11/K22/K33 written
    through the API are ignored too (saturated conductances CONDSAT are precomputed).
E2  Persistence/overwrite: an API change to WEL Q persists through later steps and periods until (a) a new
    PERIOD block is read (prepare_time_step) or (b) a time-series link re-evaluates Q (every step).
E3  CHD timing: CHD HEAD changed after prepare_solve (where modflowapi's timestep_start/stress_period_start
    callbacks run) only acts from the next step; GHB BHEAD acts immediately.
E4  get_current_time() after prepare_time_step returns the END time of the step being solved.
E5  TVK 'K' changes only K11: K33 (read, ratio, or copied from K when omitted) keeps its load-time value,
    so vertical flow is unchanged unless K33 is also given in TVK.
E6  STO ICONVERT defaults to 0: SY given with NPF ICELLTYPE=1 is ignored unless ICONVERT>0.
"""
import os, shutil, json
import numpy as np
import flopy
from xmipy import XmiWrapper
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


COUNTER = [0]


def base_model(ws, nper=1, perlen=10.0, nstp=2, wel_spd=None, wel_ts=None, extra=True):
    COUNTER[0] += 1
    ws = os.path.join(HERE, "runs", f"r{COUNTER[0]:02d}")
    shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, nstp, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=5, delr=100.0, delc=100.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-4, iconvert=0, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 5.0]], pname="CHD")
    if extra:
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, 4, 4), 6.0, 100.0]], pname="GHB")
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, 2, 4), 6.0, 100.0, 4.0]], pname="RIV")
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[(0, 4, 0), 4.0, 100.0]], pname="DRN")
        flopy.mf6.ModflowGwfrcha(gwf, recharge=0.001, pname="RCHA")
    if wel_ts is not None:
        w = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[(0, 2, 2), "qts"]]}, pname="WEL")
        w.ts.initialize(filename="q.ts", timeseries=wel_ts, time_series_namerecord="qts", interpolation_methodrecord="stepwise")
    else:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel_spd or {0: [[(0, 2, 2), -100.0]]}, pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="m.cbc", head_filerecord="m.hds", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    return ws


def run(ws, edits, where="post", only_step=None):
    """edits: list of (address, value). where: 'pre' (after prepare_time_step) or 'post' (after prepare_solve)."""
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory="."); mf6.initialize()
    k = 0; tends = []
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        tends.append(mf6.get_current_time())
        doit = only_step is None or k == only_step
        if doit and where == "pre":
            for a, v in edits: mf6.get_value_ptr(a)[...] = v
        mf6.prepare_solve(1)
        if doit and where == "post":
            for a, v in edits: mf6.get_value_ptr(a)[...] = v
        for _ in range(100):
            if mf6.solve(1): break
        mf6.finalize_solve(1); mf6.finalize_time_step(); k += 1
    mf6.finalize(); os.chdir(cwd)
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "m.cbc"))
    hds = flopy.utils.HeadFile(os.path.join(ws, "m.hds")).get_alldata()
    return cbc, hds, tends


def flows(cbc, text):
    return [round(float(r["q"].sum()), 4) for r in cbc.get_data(text=text)]


if __name__ == "__main__":
    out = {}
    ws = os.path.join(HERE, "e1")
    # E1
    e1 = {}
    for lab, edits in [("none", []), ("WEL/BOUND=-500", [("M/WEL/BOUND", -500.0)]), ("WEL/Q=-500", [("M/WEL/Q", -500.0)]),
                       ("GHB/BOUND=9", [("M/GHB/BOUND", 9.0)]), ("GHB/BHEAD=9", [("M/GHB/BHEAD", 9.0)]),
                       ("RIV/BOUND=9", [("M/RIV/BOUND", 9.0)]), ("RIV/STAGE=9", [("M/RIV/STAGE", 9.0)]),
                       ("DRN/BOUND=0", [("M/DRN/BOUND", 0.0)]), ("DRN/ELEV=0", [("M/DRN/ELEV", 0.0)]),
                       ("RCHA/BOUND=0.01", [("M/RCHA/BOUND", 0.01)]), ("RCHA/RECHARGE=0.01", [("M/RCHA/RECHARGE", 0.01)]),
                       ("CHD/BOUND=8", [("M/CHD/BOUND", 8.0)]), ("CHD/HEAD=8", [("M/CHD/HEAD", 8.0)]),
                       ("NPF/K11=K22=K33=1", [("M/NPF/K11", 1.0), ("M/NPF/K22", 1.0), ("M/NPF/K33", 1.0)])]:
        ws = base_model(ws)
        cbc, hds, _ = run(ws, edits)
        e1[lab] = dict(WEL=flows(cbc, "WEL")[-1], CHD=flows(cbc, "CHD")[-1], GHB=flows(cbc, "GHB")[-1], RIV=flows(cbc, "RIV")[-1], DRN=flows(cbc, "DRN")[-1],
                       RCHA=flows(cbc, "RCHA")[-1], h22=round(float(hds[-1, 0, 2, 2]), 4))
    out["E1_bound_vs_named_arrays_last_step"] = e1
    # E2 persistence / overwrite (Q=-500 written once, in the first step only)
    e2 = {}
    ws = base_model(ws, nper=3, extra=False); cbc, _, _ = run(ws, [("M/WEL/Q", -500.0)], only_step=0)
    e2["no_new_period_block"] = flows(cbc, "WEL")
    ws = base_model(ws, nper=3, extra=False, wel_spd={0: [[(0, 2, 2), -100.0]], 1: [[(0, 2, 2), -100.0]]}); cbc, _, _ = run(ws, [("M/WEL/Q", -500.0)], only_step=0)
    e2["period_block_in_SP2"] = flows(cbc, "WEL")
    ws = base_model(ws, nper=3, extra=False, wel_ts=[(0.0, -100.0), (30.0, -100.0)]); cbc, _, _ = run(ws, [("M/WEL/Q", -500.0)], only_step=0)
    e2["time_series_linked"] = flows(cbc, "WEL")
    out["E2_wel_q_per_step_after_one_api_write_in_step1"] = e2
    # E3 CHD timing vs GHB
    e3 = {}
    for where in ["pre", "post"]:
        ws = base_model(ws, nstp=4, extra=False); _, hds, _ = run(ws, [("M/CHD/HEAD", 9.0)], where=where, only_step=1)
        e3[f"CHD_HEAD=9_written_{where}_prepare_solve_in_step2_head_chd_cell"] = [round(float(v), 3) for v in hds[:, 0, 0, 0]]
    out["E3_chd_timing"] = e3
    # E4 time reported during a step
    ws = base_model(ws, nper=1, perlen=3.0, nstp=3, extra=False); _, _, tends = run(ws, [])
    out["E4_get_current_time_after_prepare_time_step_for_steps_0-1_1-2_2-3"] = tends
    # E5 TVK
    e5 = {}
    for mode in ["K33_omitted", "K33_absolute", "K33OVERK_ratio"]:
        w5 = os.path.join(HERE, "runs", "e5_" + mode)
        sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=w5, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
        flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-11)
        g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
        flopy.mf6.ModflowGwfdis(g, nlay=3, nrow=1, ncol=1, delr=1.0, delc=1.0, top=30.0, botm=[20.0, 10.0, 0.0])
        kw = dict(k=10.0, icelltype=0)
        if mode == "K33_absolute": kw.update(k33=1.0)
        if mode == "K33OVERK_ratio": kw.update(k33=0.1, k33overk=True)
        npf = flopy.mf6.ModflowGwfnpf(g, **kw)
        flopy.mf6.ModflowUtltvk(npf, print_input=True, perioddata={1: [[(1, 0, 0), "K", 1.0]]}, filename="m.tvk")
        flopy.mf6.ModflowGwfic(g, strt=10.0)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 20.0], [(2, 0, 0), 10.0]])
        flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
        sim.write_simulation(silent=True); sim.run_simulation(silent=True)
        q = [round(abs(float(r["q"][0])), 4) for r in flopy.utils.CellBudgetFile(os.path.join(w5, "m.cbc")).get_data(text="CHD")]
        e5[mode] = dict(vertical_flow_SP1=q[0], vertical_flow_SP2_after_TVK_K_1_in_layer2=q[1],
                        expected_SP2_if_K33_followed_K=(0.9091 if mode == "K33_omitted" else 0.0909))
    out["E5_tvk_k_does_not_change_k33"] = e5
    # E6 STO ICONVERT default
    e6 = {}
    for ic in [0, 1]:
        w6 = os.path.join(HERE, "runs", f"e6_{ic}")
        sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=w6, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
        flopy.mf6.ModflowIms(sim, complexity="moderate")
        g = flopy.mf6.ModflowGwf(sim, modelname="m")
        flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=21, delr=10.0, delc=10.0, top=10.0, botm=0.0)
        flopy.mf6.ModflowGwfnpf(g, k=5.0, icelltype=1)
        flopy.mf6.ModflowGwfsto(g, iconvert=ic, sy=0.2, ss=1e-5, transient={0: True})
        flopy.mf6.ModflowGwfic(g, strt=5.0)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 4.0]])
        flopy.mf6.ModflowGwfrcha(g, recharge=0.01)
        flopy.mf6.ModflowGwfoc(g, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])
        sim.write_simulation(silent=True); sim.run_simulation(silent=True)
        e6[f"ICONVERT={ic}"] = round(float(flopy.utils.HeadFile(os.path.join(w6, "m.hds")).get_data()[0, 0, 20]), 4)
    out["E6_head_far_cell_after_10d_recharge_sy0.2_icelltype1"] = e6
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "evidence_results.json"), "w"), indent=1)
    shutil.rmtree(os.path.join(HERE, "runs"), ignore_errors=True)
