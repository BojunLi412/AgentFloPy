"""XSC06 trap runs. Usage: run_traps.py [name ...]. Shifts in units of the tolerance of each key; the reference is
read from ../answer.json. Traps 4 and 6 are extraction errors evaluated on a reference run (name 'extraction')."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"toe_base_m": ("abs", 10.0), "toe_advance_m": ("rel", 0.08), "drawdown_ow1_3months_m": ("rel", 0.10),
       "fw_head_mw3_m": ("abs", 0.03), "creek_salinity_change_kgm3": ("rel", 0.08), "sea_discharge_change_m3d": ("rel", 0.05)}
ref = json.loads((HERE.parent / "answer.json").read_text())


def record(name, what, ans, note=None):
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        if k not in ans:
            continue
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    if note:
        out["note"] = note
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, [v["trap"] for v in out["keys"].values()], flush=True)


TRAPS = {
    "trap1_existing_model_no_storage": (dict(sto=False), "flow model used as provided, without a storage package"),
    "trap2_storage_layer1_not_convertible": (dict(iconvert1=False), "storage package added with ICONVERT 0 everywhere (the default): the specific yield of layer 1 is not used"),
    "trap3_wel_block_without_town_well": (dict(repeat_town=False), "WEL block of stress period 3 lists only the six new well cells: the town well stops in 2028"),
    "trap5_unit_megalitre_as_m3": (dict(ml=1.0), "pumping rate in ML/d used as m3/d"),
    "clarification_0.5_MLd": (dict(q_mld=0.5), "spread over the plausible range of the missing value: 0.5 ML/d per well"),
    "clarification_1.2_MLd": (dict(q_mld=1.2), "spread over the plausible range of the missing value: 1.2 ML/d per well"),
}
for name in (sys.argv[1:] or list(TRAPS) + ["extraction"]):
    if name == "extraction":
        ans, ex = model.run()
        b, w = ex["base"], ex["wellfield"]
        record("trap4_native_head_reported_as_freshwater_head", "MF6 head of the MW-3 cell (head of the brackish water in the cell) reported as equivalent freshwater head",
               {"fw_head_mw3_m": w["h_mw3"]}, note={"concentration_at_mw3_kgm3": w["c_mw3"]})
        record("trap6_sea_discharge_from_all_ghb_records", "net GHB flow summed over both GHB packages (sea and inland) instead of the sea package only",
               {"sea_discharge_change_m3d": w["all_ghb_net_out"] - b["all_ghb_net_out"]})
        record("trap7_toe_without_interpolation", "toe taken as the centre of the first cell of row 8, layer 8 with less than 17.5 kg/m3 (no interpolation between cell centres)",
               {"toe_base_m": b["toe_first_cell_below"], "toe_advance_m": w["toe_first_cell_below"] - b["toe_first_cell_below"]},
               note={"centre_of_the_last_cell_above_17.5": b["toe_last_cell_above"]})
        continue
    kw, what = TRAPS[name]
    try:
        ans, ex = model.run(**kw)
        record(name, what, ans)
    except Exception as e:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(e)[:300]}, indent=1))
        print(name, "FAILED", str(e)[:200], flush=True)
