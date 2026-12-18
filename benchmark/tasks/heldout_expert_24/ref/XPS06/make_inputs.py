"""Generate XPS06 inputs: model grid widths (telescoping around the supply well) and the drill-stem test (DST)
record for the brine-bearing sandstone beneath the shale."""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS06")


def widths():
    half = [10.0] * 4                      # 10-m cells out to 45 m from the well centre
    w = 10.0
    while sum(half) < 2500.0:
        w = min(w * 1.3, 200.0)
        half.append(round(w, 2))
    return list(reversed(half)) + [10.0] + half


def main():
    os.makedirs(OUT, exist_ok=True)
    d = widths()
    pd.DataFrame({"index": np.arange(1, len(d) + 1), "width_m": d}).to_csv(os.path.join(OUT, "grid_widths.csv"),
                                                                          index=False)
    dst = pd.DataFrame([dict(test="DST-2", interval_top_elev_m=-90.0, interval_bottom_elev_m=-104.0,
                             gauge_elev_m=-90.0, shut_in_pressure_kPa=902.0, fluid_TDS_g_per_L=120.0,
                             fluid_density_kg_per_m3=1084.0, note="pressure is absolute minus atmospheric "
                             "(gauge pressure) at the gauge elevation; recovered fluid sampled for TDS")])
    dst.to_csv(os.path.join(OUT, "dst_brine_sandstone.csv"), index=False)
    print(len(d), sum(d), dst.T, sep="\n")


if __name__ == "__main__":
    main()
