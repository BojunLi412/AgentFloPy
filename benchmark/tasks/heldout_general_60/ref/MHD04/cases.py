"""Run one MHD04 case (reference / verification / trap); write small JSON results only.
usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_dt_half_month_ndelay39": dict(nstp=480, ndelay=39),
    "verify_abs_preconsolidation_head": dict(pcs0=m.H_PC, pcs_opts=dict(initial_preconsolidation_head=True,
                                                                         specified_initial_preconsolidation_stress=True)),
    "trap1_sgm_sgs_defaults": dict(sgm=1.7, sgs=2.0),
    "trap2_delay_beds_lumped_10m_rnb1": dict(dly_thick=10.0, dly_rnb=1.0),
    "trap3_pc_head_88_as_stress_offset": dict(pcs0=m.H_PC),
}
name = sys.argv[1]
r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
if name == "reference":
    json.dump({"subsidence_well_20yr_cm": round(r["subsidence_well_20yr_cm"], 3),
               "subsidence_obs_20yr_cm": round(r["subsidence_obs_20yr_cm"], 3)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    out = os.path.join(HERE, "run_details.json")
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    out = os.path.join(d, f"{name}.json")
json.dump(r, open(out, "w"), indent=2)
print(name, r)
