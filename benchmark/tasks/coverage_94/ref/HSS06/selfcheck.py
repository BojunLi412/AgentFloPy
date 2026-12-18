"""HSS06 self-review: rebuild every index set from the numbers in the task text by plain index arithmetic (no use of
model.py's geometry code), load the simulation that model.py wrote, and compare package by package.
Run:  python selfcheck.py"""
import sys, json
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M
import common as C

ws = C.scratch("HSS06", "selfcheck")
a = M.solve({}, ws); a.pop("_info")
sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), verbosity_level=0)
p, c = sim.get_model("parent"), sim.get_model("child")
res = {}

# grids
assert (p.dis.nlay.get_data(), p.dis.nrow.get_data(), p.dis.ncol.get_data()) == (3, 14, 17)
assert (c.dis.nlay.get_data(), c.dis.nrow.get_data(), c.dis.ncol.get_data()) == (9, 60, 25)
assert np.allclose(p.dis.botm.get_data()[:, 0, 0], [88, 70, 46]) and np.allclose(p.dis.delr.get_data(), 60)
assert np.allclose(c.dis.botm.get_data()[:, 0, 0], [97, 94, 91, 88, 83.5, 79, 74.5, 70, 46]) and np.allclose(c.dis.delc.get_data(), 12)
assert (c.dis.xorigin.get_data(), c.dis.yorigin.get_data()) == (660.0, 60.0)
idp = p.dis.idomain.get_data()
blk = np.ones((3, 14, 17), int); blk[:, 1:13, 11:16] = 0          # rows 2-13, columns 12-16, all layers
assert (idp == blk).all()
res["parent_inactive_cells"] = int((idp == 0).sum())

# K zones: abutments are rows 1-2 and 13-14 of the parent, rows 1-5 and 56-60 of the child
kp, kc = p.npf.k.get_data(), c.npf.k.get_data()
k33p, k33c = p.npf.k33.get_data(), c.npf.k33.get_data()
ep = np.zeros((3, 14, 17)); ep[0], ep[1], ep[2] = 2.0, 12.0, 0.25; ep[:, [0, 1, 12, 13], :] = 0.25
ec = np.zeros((9, 60, 25)); ec[0:4], ec[4:8], ec[8] = 2.0, 12.0, 0.25; ec[:, list(range(5)) + list(range(55, 60)), :] = 0.25
assert np.allclose(kp, ep) and np.allclose(kc, ec)
vp = np.where(ep == 2.0, 0.5, np.where(ep == 12.0, 1.2, 0.25)); vc = np.where(ec == 2.0, 0.5, np.where(ec == 12.0, 1.2, 0.25))
assert np.allclose(k33p, vp) and np.allclose(k33c, vc)

# reservoir: x < 780 = parent columns 1-13 (all rows, outside the block), child columns 1-10; leakance 0.0025/0.5
gp = p.get_package("RES").stress_period_data.get_data(0); gc = c.get_package("RES").stress_period_data.get_data(0)
want_p = {(0, i, j) for i in range(14) for j in range(13) if blk[0, i, j] == 1}
want_c = {(0, i, j) for i in range(60) for j in range(10)}
assert {tuple(x) for x in gp["cellid"]} == want_p and {tuple(x) for x in gc["cellid"]} == want_c
assert np.allclose(gp["bhead"], 118) and np.allclose(gc["bhead"], 118)
assert np.allclose(gp["cond"], 0.005 * 3600) and np.allclose(gc["cond"], 0.005 * 144)
res["reservoir_cells"] = [len(want_p), len(want_c)]

# trench: x = 990 is parent column 17; y 120-720 = rows 3-12; layers 1-2
ch = p.get_package("TRENCH").stress_period_data.get_data(0)
assert {tuple(x) for x in ch["cellid"]} == {(l, i, 16) for l in (0, 1) for i in range(2, 12)} and np.allclose(ch["head"], 97)
assert c.get_package("CHD") is None

# wall: x = 840 -> between child columns 15 and 16; y 180-540 -> rows 21-50; surface to 79 m -> layers 1-6
hf = c.hfb.stress_period_data.get_data(0)
want = {((l, i, 14), (l, i, 15)) for l in range(6) for i in range(20, 50)}
assert {(tuple(x["cellid1"]), tuple(x["cellid2"])) for x in hf} == want
assert np.allclose(hf["hydchr"], 2e-8 * 86400 / 0.8)
res["wall_faces"] = len(want)

# exchange: 2 x 60 x 9 + 2 x 25 x 9 records; cl1 30, cl2 6, width 12; ihc 2 in child layers 1-8, 1 in layer 9
ex = sim.get_exchange_file("dam.gwfgwf").exchangedata.get_data()
assert len(ex) == 1530 and np.allclose(ex["cl1"], 30) and np.allclose(ex["cl2"], 6) and np.allclose(ex["hwva"], 12)
for r in ex:
    kp_, ip_, jp_ = r["cellidm1"]; kc_, ic_, jc_ = r["cellidm2"]
    assert r["ihc"] == (2 if kc_ < 8 else 1) and kp_ == (0 if kc_ < 4 else 1 if kc_ < 8 else 2)
    assert blk[kp_, ip_, jp_] == 1 and (ic_ in (0, 59) or jc_ in (0, 24))
    assert ip_ in (1 + ic_ // 5 - 1, 1 + ic_ // 5, 1 + ic_ // 5 + 1) and jp_ in (11 + jc_ // 5 - 1, 11 + jc_ // 5, 11 + jc_ // 5 + 1)
res["exchange_records"] = len(ex)

# piezometer cells (1-based): PZ-A child (5, 31, 20); PZ-B child (1, 31, 5); PZ-C parent (2, 14, 14)
hc = flopy.utils.HeadFile(str(ws / "child.hds")).get_data(); hp = flopy.utils.HeadFile(str(ws / "parent.hds")).get_data()
assert abs(hc[4, 30, 19] - a["head_pz_a_m"]) < 1e-9 and abs(hc[0, 30, 4] - a["head_pz_b_m"]) < 1e-9 and abs(hp[1, 13, 13] - a["head_pz_c_m"]) < 1e-9
# cell centres of those cells are the piezometer coordinates
assert (660 + 12 * 19.5, 60 + 12 * (60 - 30.5), (88 + 83.5) / 2) == (894.0, 414.0, 85.75)
assert (660 + 12 * 4.5, 60 + 12 * (60 - 30.5), (100 + 97) / 2) == (714.0, 414.0, 98.5)
assert (60 * 13.5, 60 * (14 - 13.5), (88 + 70) / 2) == (810.0, 30.0, 79.0)

# flows recomputed from the listing files (independent of the budget-file reader in model.py)
def lst_terms(name):
    t = (ws / f"{name}.lst").read_text(); t = t[t.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
    i_in, i_out = t.index("IN:"), t.index("OUT:")
    def grab(block, key):
        for l in block.splitlines():
            if l.strip().startswith(key + " ="):
                return float(l.split("=")[2].split()[0])
        return 0.0
    return {k + s: grab(b, k) for s, b in (("_in", t[i_in:i_out]), ("_out", t[i_out:])) for k in ("GHB", "CHD", "FLOW-JA-FACE", "FLOW-JA-FACE-CHD")}
lp, lc = lst_terms("parent"), lst_terms("child")
seep = (lp["GHB_in"] + lc["GHB_in"]) * 1000 / 1440
trench = (lp["CHD_out"] + lp["FLOW-JA-FACE-CHD_out"]) * 1000 / 1440
assert abs(seep - a["reservoir_seepage_L_per_min"]) < 0.01 and abs(trench - a["trench_inflow_north_L_per_min"] - a["trench_inflow_south_L_per_min"]) < 0.01
res["listing"] = {"reservoir_seepage_L_per_min": seep, "trench_total_L_per_min": trench, "parent": lp, "child": lc}
print(json.dumps(res, indent=1))
print("selfcheck passed")
(Path(__file__).resolve().parent / "selfcheck.json").write_text(json.dumps(res, indent=1))
C.clean_binaries(ws)
