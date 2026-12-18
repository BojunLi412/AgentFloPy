"""Trap runs for HSP08: each trap is a full bisection with that one input made wrong."""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model as m
TRAPS = {
    "pcs0_negative_head_based_sign": dict(pcs0=-m.PCS_OFFSET),
    "delay_beds_lumped_single_18m_bed": dict(nlens=1, blens=18.0),
    "coarse_ss_per_ft_used_as_per_m": dict(sscg=m.SS_CG * m.FT),
    "interbed_compaction_only": dict(output="interbed"),
}


def one(n):
    ws = os.path.join(here, n)
    os.makedirs(ws, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(os.path.dirname(here), "model.py"), json.dumps(dict(ws=ws, **TRAPS[n]))],
                   check=True, capture_output=True)
    return n, json.load(open(os.path.join(ws, "result.json")))


if __name__ == "__main__":
    with ThreadPoolExecutor(len(TRAPS)) as ex:
        res = dict(ex.map(one, TRAPS))
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
