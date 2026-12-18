"""XRD06: capture key on the refined grid with the stop zone on the 15 m footprint of the cells of the request
(added to verify.json).  Heavy: run on a compute node."""
import json
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent
r = model.simulate([12.0, 9.0], [5.0, 10.0], with_prt=True, refine=2, zone_footprint=True)
v = json.loads((HERE / "verify.json").read_text())
v["grid_7.5m_cells"]["fraction_to_fw2_with_stop_zone_on_the_15m_footprint"] = r["fraction_to_fw2"]
v["grid_7.5m_cells"]["note"] = ("the capture rule refers to the 15 m cells of the request; with 7.5 m cells the "
                                "count is comparable only if the stop zone covers the same 15 m footprint")
(HERE / "verify.json").write_text(json.dumps(v, indent=1, default=float))
print("fraction_to_fw2 on 7.5 m grid, 15 m footprint:", r["fraction_to_fw2"], r["_prt_status"])
