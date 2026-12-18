"""MFW05 verification: alternative formulation (north-aligned 20 m DIS grid, staircase HFB with hydchr
scaled by true length / staircase length = 1/(cos30 + sin30)) and DISV refinement (20/3 m cells, so that the
well and both piezometers stay at cell centres)."""
import json
import model
out = {"reference_disv20": model.run_disv("reference", 20.0), "dis20_corrected": model.run_dis("dis_corrected", 20.0),
       "disv6p67": model.run_disv("reference", 20.0 / 3.0)}
print(json.dumps(out, indent=1, default=float))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
