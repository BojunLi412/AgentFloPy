"""HSW02 trap runs: re-calibrate K_soil with each trap made wrong (in parallel) and compare."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
import model as m  # noqa: E402

KEY, TOL = "soil_vertical_K_m_per_d", ("rel", 0.05)
TRAPS = {
    "T1_no_olf_sto": dict(olf_sto=False),
    "T2_rain_not_stopped": dict(rain_stop=False),
    "T3_gwf_confined_storage": dict(gwf_iconvert=0),
    "T4_cfact_one_not_area": dict(cfact_mode="unit"),
}


def one(item):
    name, kw = item
    try:
        k, hist = m.calibrate(here / name, lo=0.01, scan=True, **kw)
    except Exception as e:  # non-convergence etc.
        return name, None, [], str(e)[-500:]
    return name, k, hist, ""


if __name__ == "__main__":
    ref = json.loads((here.parent / "answer.json").read_text())[KEY]
    summary = {}
    with ProcessPoolExecutor(len(TRAPS)) as ex:
        for name, k, hist, err in ex.map(one, TRAPS.items()):
            out = {"trap_fitted_K": k, "ref_K": ref, "history": hist, "error": err}
            if k is None:
                vs = [v for _, v in hist if v is not None]
                out["note"] = (f"no K in [0.01, 1e4] m/d (doubling scan, stopping at the first failed run) reproduces V_obs={m.V_OBS} m3; simulated volumes "
                               f"span {min(vs) if vs else None}..{max(vs) if vs else None}")
                out["shift_over_tol"] = float("inf")
            else:
                out["rel_shift"] = (k - ref) / ref
                out["shift_over_tol"] = abs(out["rel_shift"]) / TOL[1]
            (here / f"{name}.json").write_text(json.dumps(out, indent=2))
            summary[name] = {"fitted_K": k, "shift_over_tol": out["shift_over_tol"], "error": err[:200]}
            print(name, summary[name], flush=True)
    (here / "summary.json").write_text(json.dumps(summary, indent=2))
