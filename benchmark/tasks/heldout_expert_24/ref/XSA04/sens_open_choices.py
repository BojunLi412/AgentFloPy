"""Sensitivity of XSA04 keys to choices the task leaves open (should be < tol/2)."""
import json, os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
ref = json.load(open(os.path.join(HERE, "answer.json")))
root = os.path.join(HERE, "sens_runs")
out = {}
# 1) central-in-space weighting in DFW
orig_write = M.write
def patched(path, txt):
    if path.endswith("chf.dfw"):
        txt = txt.replace("  SAVE_FLOWS\n", "  SAVE_FLOWS\n  CENTRAL_IN_SPACE\n")
    if path.endswith("sim.ims") and os.environ.get("LOOSE"):
        txt = re.sub(r"outer_dvclose\s+\S+", "outer_dvclose  1.0e-3", txt, flags=re.I)
    orig_write(path, txt)
M.write = patched
out["central_in_space"] = M.compute_answer(os.path.join(root, "central"))[0]
M.write = orig_write
# 2) looser outer closure (1e-3 ft): rewrite ims after flopy writes it
import flopy
def loose_build(*a, **k):
    meta = M._build(*a, **k)
    ims = os.path.join(a[0], "sim.ims"); t = open(ims).read()
    t = re.sub(r"(?im)^(\s*outer_dvclose\s+)\S+", r"\g<1>1.0e-3", t); open(ims, "w").write(t)
    return meta
M._build = M.build; M.build = loose_build
out["outer_dvclose_1e-3"] = M.compute_answer(os.path.join(root, "loose"))[0]
M.build = M._build
rel = {c: {k: (v[k] - ref[k]) / abs(ref[k]) for k in ref} for c, v in out.items()}
print(json.dumps(rel, indent=1))
json.dump(dict(values=out, relative_change=rel), open(os.path.join(HERE, "sensitivity_open_choices.json"), "w"), indent=1)
