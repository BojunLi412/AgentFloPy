"""EHD04 verification: closed-form compaction (linear head-based storage with preconsolidation),
alternative formulation (absolute preconsolidation head via SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS),
and time-step refinement."""
import json, os
import model as m
HERE = os.path.dirname(os.path.abspath(__file__))
c12, c20 = m.analytic()
out = {"reference": m.run(os.path.join(m.WSROOT, "ws_v1")),
       "absolute_pc_head_220ft": m.run(os.path.join(m.WSROOT, "ws_v2"), pcs0=250.0 - m.PCS_FT,
                                        extra_opts=dict(specified_initial_preconsolidation_stress=True)),
       "weekly_steps": m.run(os.path.join(m.WSROOT, "ws_v3"), nstep_per_yr=52),
       "analytic": {"yr12": [c12], "yr20": [c20]}}
json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
