"""XSU10 verification (grid of the delivered flow model; refinement in time only). Results go to verify.json.
1. Halved and doubled perturbation.
2. Time steps: 2.5 d and 1 d instead of 5 d. The UZF/SFR/MVR flow solution does not meet the delivered closure of 1e-5 m
   with shorter steps, so these runs use a flow closure of 1e-3 m; a 5 d run with that closure shows the effect of the
   closure alone.
4. Energy budget of the heat model (second review): MF6 6.8.1 books the rejected infiltration that goes to the mover at
   the infiltration temperature but takes it out of the soil cell at the cell temperature, so the listing budget of the
   heat model does not close in stress period 2. The discrepancy is recorded, and the keys are shown not to depend on
   the heat under the fields (initial temperature of soil and aquifer under the fields shifted by +0.3 and -0.3 K).
3. Independent energy balance of the brook: reach-by-reach mixing calculation (inflow, tile drains, mover water,
   groundwater exchange, streambed conduction) with the flows of the SFR budget and the aquifer temperatures of the
   GWE model, compared with the SFE reach temperatures at the last time step.
"""
import sys
import tempfile
import shutil
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import over_tol, save  # noqa: E402


def case(name, **kw):
    try:
        a = m.answer_from(m.sensitivities(**kw))
    except AssertionError:
        save(name, {"result": "flow solution did not converge"})
        print(name, "did not converge", flush=True)
        return
    save(name, {"answer": a, "change_over_tol": over_tol(a)})
    print(name, {k: round(v, 3) for k, v in over_tol(a).items()}, flush=True)


def brook_balance():
    th = m.read_thermal()
    w = tempfile.mkdtemp(prefix="xsu10v_")
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(m.INP / "model"), exe_name=m.MF6, verbosity_level=0)
    m.simulate(keep=w)
    sim = flopy.mf6.MFSimulation.load(sim_ws=w, exe_name=m.MF6, verbosity_level=0)
    gwf, gwe = sim.get_model("linton"), sim.get_model("heat")
    gwf.get_package("BROOK").budget_filerecord = "brook.bud"
    gwe.get_package("BROOKT").temperature_filerecord = "brookt.bin"
    gwe.get_package("BROOKT").budget_filerecord = "brookt.bud"
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    b = flopy.utils.CellBudgetFile(w + "/brook.bud")
    names = [n.decode().strip() for n in b.get_unique_record_names()]
    get = lambda t: b.get_data(text=t)[-1]
    nr = 40
    gw = get("GWF")["q"]                       # + into the reach
    ext_in = get("EXT-INFLOW")["q"]; runoff = get("RUNOFF")["q"]; frommvr = get("FROM-MVR")["q"]
    tsfe = flopy.utils.HeadFile(w + "/brookt.bin", text="TEMPERATURE").get_data().ravel()
    T = flopy.utils.HeadFile(w + "/heat.ucn", text="TEMPERATURE").get_data()[0]
    tcell = T[7, :]
    pk = gwf.get_package("BROOK").packagedata.get_data()
    area = pk["rlen"] * pk["rwid"]
    cond = th["streambed_kt"] * 86400.0 * area / th["streambed_thickness"]        # J/d/K
    rc = th["rho_w"] * th["cp_w"]
    tmix = np.zeros(nr)
    q_up, t_up = 0.0, 0.0
    for i in range(nr):
        qin = [(q_up, t_up), (ext_in[i], th["t_inflow"]), (runoff[i], th["t_drains"]), (frommvr[i], th["t_irrigation"]),
               (max(gw[i], 0.0), tcell[i])]
        num = sum(q * t for q, t in qin) * rc + cond[i] * tcell[i]
        den = sum(q for q, _ in qin) * rc + cond[i]
        tmix[i] = num / den
        q_up = sum(q for q, _ in qin) + min(gw[i], 0.0)
        t_up = tmix[i]
    shutil.rmtree(w, ignore_errors=True)
    return {"budget_terms": names, "sfe_temperature_gauge_C": float(tsfe[m.GAUGE_REACH - 1]),
            "mixing_calculation_gauge_C": float(tmix[m.GAUGE_REACH - 1]),
            "largest_difference_all_reaches_K": float(np.abs(tsfe - tmix).max())}


if __name__ == "__main__":
    what = sys.argv[1:] or ["pert", "dt", "balance", "budget"]
    if "pert" in what:
        case("halved_perturbation_0.5pct", frac=0.005)
        case("perturbation_2pct", frac=0.02)
    if "dt" in what:
        case("time_step_5d_flow_closure_1e-3", flow_dvclose=1e-3)
        case("time_step_2.5d_flow_closure_1e-3", nstp_mult=2, flow_dvclose=1e-3)
        case("time_step_1d_flow_closure_1e-3", nstp_mult=5, flow_dvclose=1e-3)
    if "balance" in what:
        r = brook_balance()
        save("brook_energy_balance_mixing_calculation", r)
        print(r)
    if "budget" in what:
        res = {}
        for name, kw in (("reference", {}), ("no_uze_infiltration_temperature", dict(uze_temps="none"))):
            w = tempfile.mkdtemp(prefix="xsu10e_")
            m.simulate(keep=w, **kw)
            lst = flopy.utils.Mf6ListBudget(w + "/heat.lst", budgetkey="ENERGY BUDGET FOR ENTIRE MODEL")
            inc, cum = lst.get_incremental(), lst.get_cumulative()
            res[name] = {"percent_discrepancy_first_step": float(inc[0]["PERCENT_DISCREPANCY"]),
                         "percent_discrepancy_last_step": float(inc[-1]["PERCENT_DISCREPANCY"]),
                         "percent_discrepancy_cumulative": float(cum[-1]["PERCENT_DISCREPANCY"]),
                         "in_minus_out_last_step_J_per_d": float(inc[-1]["IN-OUT"])}
            shutil.rmtree(w, ignore_errors=True)
        res["expected_J_per_d"] = "rejected 1,380 m3/d x 4.18e6 J/m3/K x (22 C - soil cell temperature of about 11.2 C) = 6.2e10"
        save("energy_budget_of_the_heat_model", res)
        print(res)
        case("initial_temperature_under_fields_plus_0.3K", dt_fields=0.3)
        case("initial_temperature_under_fields_minus_0.3K", dt_fields=-0.3)
