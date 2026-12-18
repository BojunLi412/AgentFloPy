import sys, os, time
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/HPK02")
from multiprocessing import Pool
from model import run
S = "/opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/HPK02/conv_tmp/"
cases = {"d5_m50": dict(dmin=5, dmax=50), "d5_m25": dict(dmin=5, dmax=25), "d5_m10": dict(dmin=5, dmax=10),
         "d2.5_m10": dict(dmin=2.5, dmax=10), "d5_m5": dict(dmin=5, dmax=5), "d10_m10": dict(dmin=10, dmax=10)}
def f(it):
    k, kw = it; t = time.time()
    b = run(S + k + "_b", 0.0, **kw); r = run(S + k + "_q", 56.2, **kw)
    return k, (b["gauge_Ls"] - r["gauge_Ls"], r["well_level"], r["ncell"], time.time() - t)
with Pool(6) as p:
    for k, v in p.map(f, list(cases.items())): print(k, v, flush=True)
