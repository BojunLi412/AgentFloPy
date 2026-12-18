"""Generate inputs of XTH04 (Utrecht Science Park building Z ATES doublet, May 2025 - Apr 2030).

Writes tasks/heldout_expert_24/inputs/XTH04/ates_operation_2025_2030.csv with monthly records:
  month, warm_well_net_injection_m3, warm_well_injection_temp_C, cold_well_injection_temp_C
warm_well_net_injection_m3 > 0: summer mode (cold well C pumps, warm well W injects the same volume);
< 0: winter mode (W pumps, C injects). The injection temperature column is filled only for the well that injects.
Planted issue: the summer 2027 warm-well injection temperatures are in degF (BMS unit switch), header says degC.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH04"

SUMMER = {5: 24000, 6: 41000, 7: 50000, 8: 44000, 9: 21000}          # m3 into W
WINTER = {11: 26000, 12: 41000, 1: 46000, 2: 39000, 3: 28000}        # m3 out of W
TW = {5: 16.2, 6: 16.9, 7: 17.6, 8: 17.4, 9: 16.5}
TC = {11: 8.1, 12: 7.2, 1: 6.6, 2: 6.8, 3: 7.6}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    rows = ["month,warm_well_net_injection_m3,warm_well_injection_temp_C,cold_well_injection_temp_C"]
    y, m = 2025, 5
    for _ in range(60):
        f = rng.uniform(0.92, 1.08)
        if m in SUMMER:
            t = TW[m] + rng.uniform(-0.3, 0.3)
            if y == 2027:
                t = t * 1.8 + 32.0              # planted: degF
            rows.append(f"{y}-{m:02d},{SUMMER[m] * f:.0f},{t:.1f},")
        elif m in WINTER:
            t = TC[m] + rng.uniform(-0.3, 0.3)
            rows.append(f"{y}-{m:02d},{-WINTER[m] * f:.0f},,{t:.1f}")
        else:
            rows.append(f"{y}-{m:02d},0,,")
        m += 1
        if m == 13:
            y, m = y + 1, 1
    (OUT / "ates_operation_2025_2030.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows[:16]))


if __name__ == "__main__":
    main()
