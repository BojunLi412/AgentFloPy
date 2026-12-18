"""HSU05 verification. Usage: python verify.py [halved] [dt] [grid] [variants] [gradient] [balance]
Results are merged into verify.json."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import clean, over_tol  # noqa: E402

OUTF = HERE / "verify.json"


def save(key, val):
    out = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    out[key] = val
    OUTF.write_text(json.dumps(out, indent=1))


def case(name, frac=0.01, **kw):
    a = m.answer_from(m.sensitivities(frac, **kw))
    save(name, {"answer": clean(a), "change_over_tol": over_tol(a)})
    print(name, {k: round(v, 3) for k, v in over_tol(a).items()}, flush=True)


if __name__ == "__main__":
    what = sys.argv[1:] or ["halved", "dt", "variants", "gradient", "balance"]
    if "halved" in what:
        case("halved_perturbation_0.5pct", frac=0.005)
    if "dt" in what:
        case("time_step_halved", step_mult=2)
    if "variants" in what:
        case("absolute_temperature_with_inflow_at_11C", absolute=True)
    if "xt3d" in what:
        case("cnd_xt3d_off", xt3d_off=True)
    if "grid" in what:
        case("grid_x2_time_step_halved", refine=2, step_mult=2)
    if "gradient" in what:      # spread of the keys over the plausible range of the value the solver has to ask for
        for g in (0.001, 0.002, 0.005, 0.01):
            case(f"gradient_{g}", gradient=g)
    if "balance" in what:
        b = m.simulate(m.BASE)
        net = 24000.0 * 3.6e6 * m.NYEARS / 1e9
        save("energy_balance", {"net_extraction_10yr_GJ": net, "deficit_whole_model_GJ": b["e_all"],
                                "deficit_parcel_GJ": b["e_def"], "largest_cooling_in_field_K": b["dT_min_field"]})
        print("energy balance", net, b["e_all"], b["e_def"], b["dT_min_field"])
