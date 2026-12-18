"""EPK01 verification: Thiem closed form + grid refinement + trap (cell head instead of well-bore head)."""
import json, os, math
from model import run, Q, K, TOP, BOT, H0, RISL, RW, XOBS
d = os.path.dirname(os.path.abspath(__file__))
T = K * (TOP - BOT)
ana = {"well_water_level_m": H0 - Q / (2 * math.pi * T) * math.log(RISL / RW),
       "drawdown_obs_100m_m": Q / (2 * math.pi * T) * math.log(RISL / XOBS)}
out = {"analytical_thiem": ana}
for dx in (20.0, 10.0, 5.0):
    out[f"dx{dx:g}"] = run(os.path.join(d, "verify", f"dx{dx:g}"), dx=dx)
out["trap_cell_head_dx10"] = run(os.path.join(d, "verify", "trap_cell"), trap="cell_head", dx=10.0)
out["trap_cell_head_dx20"] = run(os.path.join(d, "verify", "trap_cell20"), trap="cell_head", dx=20.0)
json.dump(out, open(os.path.join(d, "verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
