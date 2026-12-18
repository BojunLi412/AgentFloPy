"""XSS11 - self-review rebuild: the request solved a second time, from the task text and the input files only.

This script shares no code with model.py.  It does not load the model with flopy: it parses the text files of
inputs/XSS11/model itself, derives every index set and quantity from the numbers that the request states (copied
below from the text), edits the files as text (1-based numbers, as in the files), runs plain mf6 (no API; the liner
uses the "equivalent K33" route) and reads the results.  The answers must agree with answer.json.

    python selfcheck.py     -> selfcheck.json
"""
import csv, json, re, shutil, subprocess, sys
from datetime import date
from pathlib import Path
import numpy as np
import flopy  # only to read the binary output files

BENCH = Path("/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94")
SRC = BENCH / "inputs" / "XSS11"
WS = BENCH / "drafts" / "special_sites" / "scratch" / "XSS11" / "selfcheck"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- numbers copied from the request -------------------------------------------------------------------------
START, END = date(2027, 3, 1), date(2027, 11, 1)          # 00:00 1 March .. 24:00 31 October
STORAGE0_ACFT = 60.0
RECT = (2400.0, 3500.0, 2500.0, 3000.0); RECT_AREA = 550000.0
LINER_DATE = date(2027, 7, 1); K_LINER = 0.003; LINER_THICKNESS = 2.0
DVCLOSE, RCLOSE = 0.001, 1.0
PZ_XY = (2925.0, 3075.0); PZ_SCREEN = (5180.0, 5190.0)
WEIR = (5230.0, 12.0)
ACFT, GAL = 43560.0, 7.4805


# ---- a small reader for MF6 text input ---------------------------------------------------------------------------
def blocks(path):
    out, name, cur = {}, None, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.upper().startswith("BEGIN"):
            name = " ".join(s.split()[1:]).lower(); cur = []
        elif s.upper().startswith("END"):
            out[name] = cur; name = None
        elif name is not None:
            cur.append(s)
    return out


def arrays(lines, n_per_layer, nlay):
    """griddata block -> {name: array (nlay or 1, n)} for CONSTANT / INTERNAL FACTOR records."""
    out, i = {}, 0
    while i < len(lines):
        f = lines[i].split(); name = f[0].lower(); layered = len(f) > 1 and f[1].upper() == "LAYERED"; i += 1
        vals = []
        for _ in range(nlay if layered else 1):
            f = lines[i].split(); i += 1
            if f[0].upper() == "CONSTANT":
                vals.append(np.full(n_per_layer, float(f[1])))
            else:
                assert f[0].upper() == "INTERNAL"
                fac = float(f[2]) if len(f) > 2 else 1.0
                v = []
                while len(v) < n_per_layer:
                    v += [float(x) for x in lines[i].split()]; i += 1
                vals.append(fac * np.array(v))
        out[name] = np.array(vals)
    return out


m = SRC / "model"
b = blocks(m / "lark.disv")
dim = {l.split()[0].upper(): int(l.split()[1]) for l in b["dimensions"]}
nlay, ncpl = dim["NLAY"], dim["NCPL"]
g = arrays(b["griddata"], ncpl, nlay)
top, botm = g["top"][0], g["botm"]
vx = {int(l.split()[0]): (float(l.split()[1]), float(l.split()[2])) for l in b["vertices"]}
xc, yc, area = np.zeros(ncpl + 1), np.zeros(ncpl + 1), np.zeros(ncpl + 1)      # index = cell2d number of the files
poly = {}
for l in b["cell2d"]:
    f = l.split(); i = int(f[0]); nv = int(f[3]); p = np.array([vx[int(j)] for j in f[4:4 + nv]])
    xc[i], yc[i] = float(f[1]), float(f[2]); poly[i] = p
    area[i] = 0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(p[:, 1], np.roll(p[:, 0], -1)))
top1 = np.concatenate([[np.nan], top]); bot1 = np.concatenate([[np.nan], botm[0]]); bot2 = np.concatenate([[np.nan], botm[1]])
npf = blocks(m / "lark.npf")
assert any(l.upper() == "K33OVERK" for l in npf["options"])
kk = arrays(npf["griddata"], ncpl, nlay)
k33_layer1 = np.concatenate([[np.nan], kk["k"][0] * kk["k33"][0]])              # the ratio times K
info = {}

# ---- the reservoir: connections, geometry, starting stage ------------------------------------------------------------
lak = blocks(m / "lark.lak")
conn = [l.split() for l in lak["connectiondata"]]
assert all(c[4].upper() == "VERTICAL" and c[2] == "1" and float(c[5]) > 1e29 for c in conn)       # layer 1, no bed layer
lake_cells = np.array([int(c[3]) for c in conn])
a, z = area[lake_cells], top1[lake_cells]
info["floor_area_ft2"] = float(a.sum()); info["floor_levels_ft"] = {str(v): float(a[z == v].sum()) for v in np.unique(z)}
v0 = STORAGE0_ACFT * ACFT
lo, hi = z.min(), z.max() + 100.0                              # bisection on V(stage) = sum(a * max(stage - z, 0))
for _ in range(200):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if np.sum(a * np.clip(mid - z, 0, None)) < v0 else (lo, mid)
stage0 = 0.5 * (lo + hi)
info["start_stage_ft"] = stage0
o = lak["outlets"][0].split()
assert o[3].upper() == "WEIR" and float(o[4]) == WEIR[0] and float(o[5]) == WEIR[1]
assert not any("CONVERSION" in l.upper() for l in lak["options"])               # the delivered file has none

# ---- the lined cells and the piezometer cell (1-based numbers) ------------------------------------------------------------
lined = np.array([c for c in lake_cells if RECT[0] < xc[c] < RECT[1] and RECT[2] < yc[c] < RECT[3]])
assert abs(area[lined].sum() - RECT_AREA) < 1.0
for c in lined:                                                # the rectangle follows cell edges
    p = poly[c]; assert p[:, 0].min() >= RECT[0] - 1e-6 and p[:, 0].max() <= RECT[1] + 1e-6
    assert p[:, 1].min() >= RECT[2] - 1e-6 and p[:, 1].max() <= RECT[3] + 1e-6
assert np.allclose(top1[lined] - bot1[lined], LINER_THICKNESS)
info["lined_cells"] = int(len(lined))
inside = [i for i in range(1, ncpl + 1) if poly[i][:, 0].min() < PZ_XY[0] < poly[i][:, 0].max()
          and poly[i][:, 1].min() < PZ_XY[1] < poly[i][:, 1].max()]
assert len(inside) == 1
pz = inside[0]
assert bot1[pz] >= PZ_SCREEN[1] and bot2[pz] <= PZ_SCREEN[0]   # the screen lies in layer 2
info["piezometer_cell2d"] = pz

# ---- the schedule -> stress periods --------------------------------------------------------------------------------
rows = list(csv.DictReader(open(SRC / "operation_schedule_2027.csv")))
d0 = [date(*map(int, r["from_date"].split("-"))) for r in rows]
assert d0[0] == START and LINER_DATE in d0
lengths = [(b_ - a_).days for a_, b_ in zip(d0, d0[1:] + [END])]
assert sum(lengths) == 245
iper_liner = d0.index(LINER_DATE) + 1                           # period number of the files
info["periods_days"] = lengths; info["liner_period"] = iper_liner

# ---- write the 2027 model by editing the text files ---------------------------------------------------------------------
if WS.exists():
    shutil.rmtree(WS)
shutil.copytree(m, WS)
(WS / "lark.tdis").write_text("BEGIN options\n  TIME_UNITS days\n  START_DATE_TIME 2027-03-01\nEND options\n\nBEGIN dimensions\n"
                              f"  NPER {len(lengths)}\nEND dimensions\n\nBEGIN perioddata\n"
                              + "".join(f"  {n}.0 {n} 1.0\n" for n in lengths) + "END perioddata\n")
(WS / "lark.ims").write_text("BEGIN options\n  PRINT_OPTION summary\nEND options\n\nBEGIN nonlinear\n"
                             f"  OUTER_DVCLOSE {DVCLOSE / 10}\n  OUTER_MAXIMUM 200\nEND nonlinear\n\nBEGIN linear\n  INNER_MAXIMUM 300\n"
                             f"  INNER_DVCLOSE {DVCLOSE / 100}\n  INNER_RCLOSE {RCLOSE / 10} strict\n  LINEAR_ACCELERATION bicgstab\nEND linear\n")
txt = (WS / "lark.lak").read_text()
txt = txt.replace("  MOVER\nEND options", "  MOVER\n  LENGTH_CONVERSION 3.28084\n  TIME_CONVERSION 86400.0\nEND options")
txt = re.sub(r"(BEGIN packagedata\n\s+1\s+)([-\d.Ee+]+)", lambda mm: mm.group(1) + f"{stage0:.6f}", txt)
head, per = txt.split("BEGIN period", 1)
keep = [l for l in lak["period 1"] if l.split()[1].upper() in ("RAINFALL", "EVAPORATION")]
assert len(keep) == 2
for ip, r in enumerate(rows, 1):
    head += f"BEGIN period {ip}\n" + ("".join(f"  {l}\n" for l in keep) if ip == 1 else "")
    head += f"  1 INFLOW {float(r['diversion_acft_per_day']) * ACFT:.3f}\n  1 WITHDRAWAL {float(r['release_acft_per_day']) * ACFT:.3f}\nEND period {ip}\n\n"
(WS / "lark.lak").write_text(head)
# liner: K = 0.003; LAK keeps the conductance of the upper half of the cell (A * K33_old / 1 ft), so the lower half
# gets the K33 that makes the whole 2-ft layer as resistant as 2 ft of liner; K33 is given as a ratio (K33OVERK)
tv = "BEGIN options\n  PRINT_INPUT\nEND options\n\n" + f"BEGIN period {iper_liner}\n"
for c in lined:
    k33_low = (LINER_THICKNESS / 2) / (LINER_THICKNESS / K_LINER - (LINER_THICKNESS / 2) / k33_layer1[c])
    tv += f"  1 {c} K {K_LINER}\n  1 {c} K33 {k33_low / K_LINER:.10f}\n"
(WS / "lark.npf.tvk").write_text(tv + f"END period {iper_liner}\n")
txt = (WS / "lark.npf").read_text().replace("  K33OVERK\n", "  K33OVERK\n  TVK6 FILEIN lark.npf.tvk\n")
(WS / "lark.npf").write_text(txt)
(WS / "lark.oc").write_text("BEGIN options\n  BUDGET FILEOUT lark.cbc\n  HEAD FILEOUT lark.hds\nEND options\n\nBEGIN period 1\n"
                            "  SAVE HEAD ALL\n  SAVE BUDGET ALL\n  PRINT BUDGET ALL\nEND period 1\n")
p = subprocess.run([MF6], cwd=str(WS), capture_output=True, text=True)
assert "Normal termination" in p.stdout and "did not converge" not in (WS / "mfsim.lst").read_text()
pdv = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.Ee+]+)", (WS / "lark.lst").read_text())]
info["max_percent_discrepancy"] = max(pdv)

# ---- results ------------------------------------------------------------------------------------------------------
day = lambda d: float((d - START).days)                        # time at 00:00 of a date = end of the day before
stg = flopy.utils.HeadFile(str(WS / "lark.lak.stg"), text="STAGE")
t = np.array(stg.get_times())
stage = {x: float(stg.get_data(totim=x).ravel()[0]) for x in (day(date(2027, 5, 16)), day(date(2027, 10, 1)))}
lb = flopy.utils.CellBudgetFile(str(WS / "lark.lak.cbc"))
seep = 0.0
for kk_, tt in zip(lb.get_kstpkper(), lb.get_times()):
    if day(date(2027, 7, 1)) < tt <= day(date(2027, 10, 1)) + 1e-6:
        seep -= lb.get_data(text="GWF", totim=tt)[0]["q"].sum() * 1.0          # one-day steps, + = out of the reservoir
cb = flopy.utils.CellBudgetFile(str(WS / "lark.cbc"))
peak = max(-(cb.get_data(text="DRN", totim=tt)[0]["q"].sum() + cb.get_data(text="DRN-TO-MVR", totim=tt)[0]["q"].sum())
           for tt in cb.get_times())
hd = flopy.utils.HeadFile(str(WS / "lark.hds")).get_data(totim=day(date(2027, 9, 1)))
ans = {"stage_15may_ft": stage[day(date(2027, 5, 16))], "stage_30sep_ft": stage[day(date(2027, 10, 1))],
       "seepage_jul_sep_acft": seep / ACFT, "toe_drain_peak_gpm": peak * GAL / 1440.0,
       "head_pzn2_31aug_ft": float(hd[1, 0, pz - 1])}
ref = json.loads((BENCH / "ref" / "XSS11" / "answer.json").read_text())
tol = {"stage_15may_ft": 0.10, "stage_30sep_ft": 0.10, "seepage_jul_sep_acft": 0.05 * ref["seepage_jul_sep_acft"],
       "toe_drain_peak_gpm": 0.04 * ref["toe_drain_peak_gpm"], "head_pzn2_31aug_ft": 0.05}
cmp_ = {k: dict(selfcheck=ans[k], reference=ref[k], diff_over_tol=abs(ans[k] - ref[k]) / tol[k]) for k in ref}
(BENCH / "ref" / "XSS11" / "selfcheck.json").write_text(json.dumps(dict(derived_from_text=info, comparison=cmp_), indent=1))
print(json.dumps(info, indent=1)); print(json.dumps(cmp_, indent=1))
for f in WS.iterdir():
    if f.suffix in (".hds", ".cbc", ".stg", ".grb"):
        f.unlink()
assert max(v["diff_over_tol"] for v in cmp_.values()) < 0.25
