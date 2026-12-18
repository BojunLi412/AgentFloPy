"""MFW02 verification.
1. Alternative formulation: SFR replaced by RIV cells (same streambed conductance K*w*L/b, stage = the SFR
   stage of the reference pumping run, bottom = streambed bottom) -> depletion and gain from RIV budgets.
2. Standard (non-Newton) formulation of the SFR model.
3. Budget identity: depletion == gain(no pump) - gain(pump).
"""
import json
import numpy as np
import flopy
import model
from model import *


def riv_variant(stages, pumping, newton=True):
    ws = RUNROOT / "MFW02" / f"verify_riv_{'pump' if pumping else 'nopump'}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="v", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="v", save_flows=True,
                               newtonoptions="NEWTON UNDER_RELAXATION" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT)
    mg = gwf.modelgrid
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    lakecells = [(0, i, j) for i in range(NROW) for j in range(NCOL - NLAKECOL, NCOL)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[c, LAKE_STAGE, KLB / TLB * D * D] for c in lakecells])
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, i, j), RCH] for i in range(NROW) for j in range(NCOL - NLAKECOL)])
    if pumping:
        i, j = mg.intersect(*WELL_XY)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, i, j), -QW]])
    rr, L = model.reaches(mg, "reference")
    # several reaches can share a cell? (no: one reach per intersected cell)
    riv = [[cid, stages[n], KBED * WID * rlen / TBED, z - TBED] for n, (cid, rlen, z) in enumerate(rr)]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="v.cbc", saverecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    q = gwf.output.budget().get_data(text="RIV")[0]["q"]
    return -float(q.sum())        # + = aquifer -> river


if __name__ == "__main__":
    ref = json.loads((model.HERE / "answer.json").read_text())
    out = {"reference": ref}
    # 1. RIV alternative with SFR stages from a dedicated reference run that keeps the stage file
    # rerun the reference keeping the SFR stage files (run() normally deletes binary output)
    def stages_of(pumping):
        orig = model.Path.unlink
        try:
            model.Path.unlink = lambda self, *a, **k: None
            model.run("reference", pumping)
        finally:
            model.Path.unlink = orig
        ws = model.RUNROOT / "MFW02" / f"reference_{'pump' if pumping else 'nopump'}"
        return flopy.utils.HeadFile(str(ws / "mfw02.sfr.stg"), text="STAGE").get_data().ravel()
    sp, sn = stages_of(True), stages_of(False)
    gp, gn = riv_variant(sp, True), riv_variant(sn, False)
    out["riv_alternative"] = {"stream_gain_with_pumping_L_per_s": gp / 86.4, "streamflow_depletion_L_per_s": (gn - gp) / 86.4,
                              "q_gauge_with_pumping_m3_per_s": (QIN + gp) / 86400.0}
    # 2. standard formulation (no Newton) of the SFR model
    orig = model.flopy.mf6.ModflowGwf
    def gwf_std(*a, **k):
        k.pop("newtonoptions", None)
        return orig(*a, **k)
    model.flopy.mf6.ModflowGwf = gwf_std
    try:
        a = model.answer("reference")
    finally:
        model.flopy.mf6.ModflowGwf = orig
    out["standard_formulation"] = {k: a[k] for k in ref}
    # 3. budget identity
    a = model.answer("reference")
    out["budget_identity"] = {"depletion_from_gauges": a["streamflow_depletion_L_per_s"],
                              "depletion_from_gain": (a["_nopump"]["sfr_gw_net_m3_per_d"] - a["_pump"]["sfr_gw_net_m3_per_d"]) / 86.4}
    print(json.dumps(out, indent=1))
    (model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
