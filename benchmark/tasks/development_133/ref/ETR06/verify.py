"""ETR06 verification: steady mass balance (all water leaves through the well) and a longer run."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ans, chdq, qw = m.run(HERE / "verify_balance")
rch = m.RCH_MM_YR / 1000 / 365.25 * (m.LX - m.D) * m.LY   # recharge on the constant-head column is not applied by MF6
qin = chdq[chdq > 0].sum()
qout = -chdq[chdq < 0].sum()
mix = (qin * m.C_WEST + rch * m.C_RCH) / qw
longer, _, _ = m.run(HERE / "verify_long", years=600.0, nstp=200)
ref = json.loads((HERE / "answer.json").read_text())
k = "no3n_well_longterm_mg_per_L"
out = {"reference": ref[k], "chd_inflow_m3d": qin, "chd_outflow_m3d": qout, "recharge_m3d": rch, "well_m3d": qw,
       "mass_balance_mix_mg_per_L": mix, "rel_err_vs_mix": (ref[k] - mix) / mix, "longer_600yr": longer[k]}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
