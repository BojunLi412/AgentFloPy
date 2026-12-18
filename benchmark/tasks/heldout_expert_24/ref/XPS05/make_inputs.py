"""Generate XPS05 inputs: hydrostratigraphy of the two fault blocks and the site features.
HIDDEN ISSUE (by design): the TCE source-zone concentration is labelled 5000 mg/L; TCE aqueous solubility is
about 1100 mg/L (stated in the task), so the label must be ug/L (5000 ug/L)."""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS05")


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    west = [("A", 45.0, 35.0, 15.0, 1.5, 0.25, "upper sand (water-table aquifer)"),
            ("B", 35.0, 30.0, 0.05, 0.005, 0.35, "silty clay"),
            ("C", 30.0, 10.0, 25.0, 2.5, 0.25, "lower sand"),
            ("D", 10.0, 0.0, 0.01, 0.001, 0.35, "basal clay")]
    east = [("A", 45.0, 17.0, 15.0, 1.5, 0.25, "upper sand (water-table aquifer), thickened"),
            ("B", 17.0, 12.0, 0.05, 0.005, 0.35, "silty clay"),
            ("C", 12.0, -8.0, 25.0, 2.5, 0.25, "lower sand"),
            ("D", -8.0, -18.0, 0.01, 0.001, 0.35, "basal clay")]
    for blk, units in (("west", west), ("east", east)):
        for u, t, b, kh, kv, n, d in units:
            rows.append(dict(block=blk, unit=u, top_m=t, bottom_m=b, kh_m_per_d=kh, kv_m_per_d=kv, porosity=n,
                             description=d))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "hydrostratigraphy.csv"), index=False)
    feats = pd.DataFrame([
        dict(feature="TCE_source_zone", block="west", x_min_m=575.0, x_max_m=625.0, y_min_m=475.0, y_max_m=525.0,
             unit="C", z_top_m=30.0, z_bottom_m=20.0, value=5000.0, value_units="mg/L",
             note="dissolved TCE concentration maintained in the source zone (DNAPL pool)"),
        dict(feature="supply_well_SW1", block="east", x_min_m=1512.5, x_max_m=1512.5, y_min_m=487.5,
             y_max_m=487.5, unit="C", z_top_m=12.0, z_bottom_m=-8.0, value=1500.0, value_units="m3/d",
             note="constant-rate pumping since 1998, screened through the whole lower sand"),
    ])
    feats.to_csv(os.path.join(OUT, "site_features.csv"), index=False)
    print(pd.DataFrame(rows), feats, sep="\n")


if __name__ == "__main__":
    main()
