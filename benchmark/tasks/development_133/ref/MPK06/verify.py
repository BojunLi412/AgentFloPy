"""MPK06 verification: grid refinement (50 m -> 25 m cells) and SFT mass balance at the gauge."""
import json, os, sys
import numpy as np, flopy
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import model
base = model.run(os.path.join(here, "verify", "base"))
fine = model.run(os.path.join(here, "verify", "fine"), refine=2)
# SFT budget mass balance (steady): sum of all SFT terms for the network = storage ~ 0
bf = flopy.utils.CellBudgetFile(os.path.join(here, "verify", "base", "gwt.sft.cbc"))
terms = {}
for t in bf.get_unique_record_names():
    t = t.decode().strip()
    if t in ("FLOW-JA-FACE",):
        continue
    terms[t] = float(bf.get_data(text=t)[-1]["q"].sum())
out = {"base": base, "refine2": fine,
       "rel_change_conc": (fine["nitrate_gauge_mg_per_L"] - base["nitrate_gauge_mg_per_L"]) / base["nitrate_gauge_mg_per_L"],
       "rel_change_load": (fine["nitrate_load_gauge_kg_per_d"] - base["nitrate_load_gauge_kg_per_d"]) / base["nitrate_load_gauge_kg_per_d"],
       "sft_budget_terms_g_per_d": terms}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=1)
