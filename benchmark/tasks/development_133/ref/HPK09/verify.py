import json, os, numpy as np, flopy
from model import run, clean, network
here = os.path.dirname(os.path.abspath(__file__))
vr = lambda n: os.path.join(here, "verify_runs", n)
out = {"reference": run(vr("ref")),
       "300yr_4steps_per_yr": run(vr("long"), nyears=300, steps_per_year=4),
       "TVD_advection": run(vr("tvd"), scheme="TVD")}
# solute mass balance on the stream network above the gauge (reach C10), from SFT budget of the reference
ws = vr("ref")
R = network(); idx = {r[0]: n for n, r in enumerate(R)}
cb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwt.sft.cbc"))
names = [n.decode().strip() for n in cb.get_unique_record_names()]
gwf = cb.get_data(text="GWF")[-1]
inf = cb.get_data(text="INFLOW")[-1]
above = [idx[n] for n in idx if (n[0] in "MWE") or (n[0] == "C" and int(n[1:]) <= 10)]
gw_load = float(sum(q for nd, q in zip(gwf["node"], gwf["q"]) if nd - 1 in above))
in_load = float(inf["q"].sum())
ref = out["reference"]
ditch = ref["_ditch_q"] * 86400 * ref["_c_W6"]
gauge = ref["gauge_flow_m3_per_s"] * 86400 * ref["gauge_nitrate_mgN_per_L"]
out["sft_mass_balance_g_per_d"] = {"inflows": in_load, "gw_exchange_above_gauge": gw_load, "ditch": ditch,
                                   "gauge_from_balance": in_load + gw_load - ditch, "gauge_from_Q_times_C": gauge,
                                   "budget_terms": names}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2, default=float)
print(json.dumps(out, indent=1, default=float))
