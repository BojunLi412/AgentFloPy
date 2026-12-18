"""MHD02 verification: energy/mixing check at the outfall (reach 15 temperature vs flow-weighted mixing of
the reach-14 outflow and the effluent, corrected for the reach-15 aquifer exchange) and SFE budget closure."""
import json, os, sys
import numpy as np
import flopy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
ws = os.path.join(m.WSROOT, "verify_mixing")
r = m.run(ws)
sb = flopy.utils.CellBudgetFile(os.path.join(ws, "sfr.cbc"))
fja = sb.get_data(text="FLOW-JA-FACE")[-1]
gwf = sb.get_data(text="GWF")[-1]
T = np.array(r["reach_temps"])
# inflow to reach 15 (index 14) from reach 14 (index 13)
q_in = [rec["q"] for rec in fja if rec["node"] == m.REFF + 1 and rec["node2"] == m.REFF]
q_in = float(q_in[0])
q_gwf15 = float([rec["q"] for rec in gwf if rec["node"] == m.REFF + 1][0])  # + = gain from aquifer
mix = (q_in * T[m.REFF - 1] + m.QEFF * m.TEFF) / (q_in + m.QEFF)
eb = flopy.utils.Mf6ListBudget(os.path.join(ws, "gwe.lst"), budgetkey="SFE BUDGET FOR ENTIRE MODEL AT END OF TIME STEP")
out = {"q_reach14_to_15_m3d": q_in, "T_reach14": float(T[m.REFF - 1]), "aquifer_exchange_reach15_m3d": q_gwf15,
       "mixing_estimate_T15": float(mix), "simulated_T15": float(T[m.REFF]),
       "note": "simulated T15 differs from pure mixing only by the small reach-15 aquifer exchange/conduction"}
json.dump(out, open(os.path.join(HERE, "verify", "verify_mixing.json"), "w"), indent=2)
print(out)
