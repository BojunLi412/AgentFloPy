"""ESW02 reference: rising hydrograph from an impervious plane (OLF, DIS2D one row), meters and seconds."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (ims_text, read_dv, run, write_dfw, write_dis2d, write_ic, write_list_pkg, write_sim,
                  write_sto_swf, write_swf_nam, write_swf_oc)

L, S, N_MAN = 150.0, 0.015, 0.015          # m, -, s m^-1/3
RAIN = 60.0 / 1000.0 / 3600.0              # m/s
TEND = 20 * 60.0                           # s


def build(ws, dx=1.0, dt=2.0, sto=True):
    import flopy
    ncol = int(round(L / dx))
    xc = (np.arange(ncol) + 0.5) * dx
    bot = 10.0 - S * xc
    nstp = int(round(TEND / dt))
    write_sim(ws, [("OLF6", "olf.nam", "olf")], solutions=[("sim.ims", ["olf"])],
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-7, rclose=1e-10, outer_maximum=200)},
              perioddata=((TEND, nstp, 1.0),))
    pk = [("DIS2D6", "olf.dis2d", "dis"), ("DFW6", "olf.dfw", "dfw"), ("IC6", "olf.ic", "ic"),
          ("OC6", "olf.oc", "oc"), ("PCP6", "olf.pcp", "pcp"), ("ZDG6", "olf.zdg", "zdg")]
    if sto:
        pk.append(("STO6", "olf.sto", "sto"))
        write_sto_swf(ws, "olf.sto", {1: "TRANSIENT"})
    write_swf_nam(ws, "olf", pk, newton=True)
    write_dis2d(ws, "olf.dis2d", 1, ncol, dx, 1.0, bot)
    write_dfw(ws, "olf.dfw", N_MAN)
    write_ic(ws, "olf.ic", bot)
    write_swf_oc(ws, "olf.oc", "olf")
    write_list_pkg(ws, "olf.pcp", {1: [f"1 {j + 1} {RAIN:.12g}" for j in range(ncol)]})
    write_list_pkg(ws, "olf.zdg", {1: [f"1 {ncol} 0 1.0 {S} {N_MAN}"]})
    run(ws)
    cb = flopy.utils.CellBudgetFile(str(Path(ws) / "olf.bud"), precision="double")
    t = np.array(cb.get_times())
    q = np.array([-r["q"].sum() for r in cb.get_data(text="ZDG")])   # m3/s per 1 m width
    return t, q


def answer_from(t, q):
    q_eq = RAIN * L
    i90 = np.argmax(q >= 0.9 * q_eq)
    # linear interpolation for the crossing time
    t90 = np.interp(0.9 * q_eq, [q[i90 - 1], q[i90]], [t[i90 - 1], t[i90]])
    return {"q_out_5min_L_per_s_per_m": float(np.interp(300.0, t, q) * 1000.0),
            "time_to_90pct_equilibrium_min": float(t90 / 60.0)}


if __name__ == "__main__":
    here = Path(__file__).parent
    ans = answer_from(*build(here / "run"))
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)
