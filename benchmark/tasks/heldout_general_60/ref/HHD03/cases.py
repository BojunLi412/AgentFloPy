"""HHD03 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_nstp360": dict(nstp=360),
    "trap1_unit_weights_ignored_sg_defaults": dict(sg=(1.7, 2.0)),
    "trap2_preconsolidation_left_in_psi": dict(pcs0=m.PC_PSI),
    "trap3_lenses_lumped_48ft_rnb1": dict(lens=(48.0, 1.0)),
    "trap4_gpm_converted_as_m3d": dict(gpm_factor=5.450962, lo=10000.0, hi=100000.0),
    "trap5_deep_layer_compaction_only": dict(metric="sub_bldg_deep_only_ft"),
}
name = sys.argv[1]
out = m.solve(name, **CASES[name])
if name == "reference":
    json.dump({"q_max_gpm": round(out["q_max_gpm"], 1),
               "subsidence_well_at_qmax_ft": round(out["at_qmax"]["sub_well_ft"], 4)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    path = os.path.join(HERE, "run_details.json")
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.json")
json.dump(out, open(path, "w"), indent=2)
print(name, out["q_max_gpm"], out["at_qmax"])
