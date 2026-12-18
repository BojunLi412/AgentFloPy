"""HFW03 verification: alternative formulation and refinement on DIS grids with the task's 40 m river and
east-boundary columns and 5 m or 5/3 m cells elsewhere (no XT3D; with 5/3 m the wells stay at cell centres
and the wall and pit edges on cell faces), solved with the same bisection."""
import json
import model

out = {}
p = model.HERE / "verify.json"
for name, kind, d in (("reference_disu", "disu", 5.0), ("dis_5m", "dis", 5.0), ("dis_1p67m", "dis", 5.0 / 3.0)):
    out[name] = model.solve("reference", kind, d)
    p.write_text(json.dumps(out, indent=1))
    print(name, out[name], flush=True)
