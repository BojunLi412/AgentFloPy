"""HFW03 grid-refinement check on the 5/3 m DIS grid (40 m boundary columns kept): bisection restricted to a
bracket around the 5 m results (13.05-13.13 L/s) with a 0.2 % tolerance, because one evaluation of this
404k-cell Newton model takes ~13 min.  Appends 'dis_1p67m' to verify.json."""
import json
import model

grid = model.build_grid("dis", 5.0 / 3.0)
tag = "reference_dis1p67_fine"
lo, hi = 12.6 * 86.4, 13.6 * 86.4
hlo = model.evaluate(lo, "reference", grid, tag)[0]
hhi = model.evaluate(hi, "reference", grid, tag)[0]
print("bracket", lo, hlo, hi, hhi, flush=True)
assert hlo > model.TARGET > hhi
while hi - lo > 0.002 * hi:
    mid = 0.5 * (lo + hi)
    h = model.evaluate(mid, "reference", grid, tag)[0]
    print(mid / 86.4, h, flush=True)
    if h > model.TARGET:
        lo = mid
    else:
        hi = mid
q = 0.5 * (lo + hi)
hp12, wb12, _, _ = model.evaluate(model.Q12, "reference", grid, tag)
p = model.HERE / "verify.json"
v = json.loads(p.read_text())
v["dis_1p67m"] = {"Q_min_per_well_L_per_s": q / 86.4, "Q_bracket_L_per_s": [lo / 86.4, hi / 86.4],
                  "min_wellbore_level_12Lps_m": wb12, "pit_max_head_12Lps_m": hp12}
p.write_text(json.dumps(v, indent=1))
print(v["dis_1p67m"], flush=True)
