"""Generate XPS04 inputs: model column/row widths (telescoping grid around the injection well) and the
injection schedule of the 30-day hot-water injection test."""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS04")


def widths():
    # centre cell 1 m, 1-m cells out to 6.5 m, then growth factor 1.2 up to 40 m, domain half-width > 1000 m
    half = [1.0] * 6
    w = 1.0
    while sum(half) < 1000.0:
        w = min(w * 1.2, 40.0)
        half.append(round(w, 3))
    return list(reversed(half)) + [1.0] + half


def main():
    os.makedirs(OUT, exist_ok=True)
    d = widths()
    pd.DataFrame({"index": np.arange(1, len(d) + 1), "width_m": d}).to_csv(
        os.path.join(OUT, "grid_widths.csv"), index=False)
    sched = pd.DataFrame({"start_day": [0.0, 10.0, 20.0], "end_day": [10.0, 20.0, 30.0],
                          "rate_m3_per_h": [45.0, 50.0, 50.0], "injection_temp_C": [58.0, 60.0, 60.0]})
    sched.to_csv(os.path.join(OUT, "injection_schedule.csv"), index=False)
    print(len(d), sum(d), sched, sep="\n")


if __name__ == "__main__":
    main()
