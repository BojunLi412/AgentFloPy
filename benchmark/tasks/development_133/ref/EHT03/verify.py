"""EHT03 verification: exact steady finite-volume/analytical result T = T0 + (q/2) * 5 m / k_bulk,
longer run (steady check), and the trap (kts = 2.2, ktw = 0.6 W/m/K)."""
import json, os
from model import *
out = {
    "analytical": T0 + (Q_WM2 / 2) * 5.0 / KB_W,
    "ref": run(os.path.join(HERE, "v_ref"))["mat_layer_temp_steady_C"],
    "run_30yr": run(os.path.join(HERE, "v_long"), years=30.0, nstp=300)["mat_layer_temp_steady_C"],
    "trap_kts2.2_ktw0.6": run(os.path.join(HERE, "v_trap"), ktw_w=0.6)["mat_layer_temp_steady_C"],
    "trap_kts2.2_ktw0": run(os.path.join(HERE, "v_trap0"), ktw_w=0.0)["mat_layer_temp_steady_C"],
}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
