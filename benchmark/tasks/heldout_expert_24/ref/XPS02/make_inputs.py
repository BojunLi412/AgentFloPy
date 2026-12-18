"""Generate XPS02 input: annual production of the coastal wellfield (ML/yr) 1990-2024."""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS02")


def main():
    os.makedirs(OUT, exist_ok=True)
    years = np.arange(1990, 2025)
    base = np.interp(years, [1990, 2000, 2008, 2015, 2024], [420.0, 700.0, 860.0, 980.0, 1060.0])
    rng = np.random.default_rng(1990)
    prod = np.round(base * (1 + rng.normal(0, 0.04, len(years))), 0)
    df = pd.DataFrame({"year": years, "production_ML_per_yr": prod.astype(int)})
    df.to_csv(os.path.join(OUT, "wellfield_production.csv"), index=False)
    print(df)


if __name__ == "__main__":
    main()
