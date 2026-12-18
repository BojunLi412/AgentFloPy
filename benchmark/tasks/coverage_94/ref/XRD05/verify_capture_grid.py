"""XRD05: capture key on the refined grid with the stop zone on the 20 ft footprint of the EW-1 cells of the
handed-over grid (added to verify.json)."""
import json
import shutil
import tempfile
from pathlib import Path
import model
import site_model as S

HERE = Path(__file__).resolve().parent
tmp = Path(tempfile.mkdtemp(prefix="xrd05fine_", dir=model.tmp_base()))
sim = S.build_flow(tmp, refine=2, well_subcells="one")
sim.write_simulation(silent=True)
r = model.run(model_dir=tmp, well_subcells="one", zone_footprint=True)
shutil.rmtree(tmp, ignore_errors=True)
v = json.loads((HERE / "verify.json").read_text())
v["grid_10ft_cells"]["capture_fraction_with_stop_zone_on_the_20ft_footprint"] = r["capture_fraction_ew1"]
(HERE / "verify.json").write_text(json.dumps(v, indent=1, default=float))
print("capture on 10 ft grid, 20 ft footprint:", r["capture_fraction_ew1"], r["_prt_status"],
      {k: round(float(r[k]), 4) for k in model.KEYS})
