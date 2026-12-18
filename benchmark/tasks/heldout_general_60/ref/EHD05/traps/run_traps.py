"""EHD05 trap: the four 2.5-m interbeds lumped as ONE 10-m delay interbed (thick=10, rnb=1) instead of
thick=2.5 with rnb=4 (drainage path 4x too long). Also shown: thick=10 with rnb=4."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as m
res = {"trap1_one_10m_bed": m.run(os.path.join(m.WSROOT, "trap1_one_10m_bed"), thick=10.0, rnb=1.0),
       "trap1b_thick10_rnb4": m.run(os.path.join(m.WSROOT, "trap1b_thick10_rnb4"), thick=10.0, rnb=4.0)}
res = {k: {str(t): v for t, v in d.items()} for k, d in res.items()}
json.dump(res, open(os.path.join(HERE, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
