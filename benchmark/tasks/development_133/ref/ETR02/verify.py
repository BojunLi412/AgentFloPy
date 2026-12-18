"""ETR02 verification: analytical third-type inlet solution with retardation, plus grid/time refinement."""
import json
from pathlib import Path
import model as m
from ana import third_type, first_type

HERE = Path(__file__).resolve().parent
q = m.K * (m.H_CANAL - m.H_DITCH) / m.LSTRIP
v = q / m.POR
D = m.ALPHA * v
R = 1 + m.RHOB * m.KOC * m.FOC * 1e-3 / m.POR
x = m.XWELL + 0.5  # inlet face of the canal cell is 0.5 m upstream of its centre
ana = m.C0 * third_type(x, m.TOUT, v, D, R)
ana_c = m.C0 * third_type(m.XWELL, m.TOUT, v, D, R)
ref = json.loads((HERE / "answer.json").read_text())["atrazine_well_540d_ug_per_L"]
fine = m.run(HERE / "verify_fine", dx=0.5, dt=1.0)["atrazine_well_540d_ug_per_L"]
coarse = m.run(HERE / "verify_coarse", dx=2.0, dt=4.0)["atrazine_well_540d_ug_per_L"]
out = {"reference": ref, "R": R, "v_m_per_d": v, "analytical_third_type_x40.5": ana, "analytical_third_type_x40": ana_c,
       "fine_dx0.5_dt1": fine, "coarse_dx2_dt4": coarse, "rel_err_vs_analytical": (ref - ana) / ana,
       "rel_change_fine": (fine - ref) / ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
