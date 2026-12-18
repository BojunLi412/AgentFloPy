"""XSS13 self-review as a solver would work: no use of model.py or make_inputs.py. Starts from the delivered files in
bench5/inputs/XSS13/, writes every new MF6 input file as plain text (the transport models reuse the DIS files of the
flow models, the GWT-GWT exchange copies the EXCHANGEDATA block of nested.gwfgwf), runs MF6 and reads the answers with
the binary grid files. Compares with answer.json.   Run:  python selfcheck.py   (about 10 s)"""
import json, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

HERE = Path(__file__).resolve().parent
INP = C.INPUTS / "XSS13"
ws = C.scratch("XSS13", "selfcheck")
shutil.copytree(INP / "model", ws, dirs_exist_ok=True)
POROSITY = 0.22          # the answer to the question about the effective porosity

# 1. what the delivered model does as it is: budget error of the flow models
subprocess.run([str(C.MF6)], cwd=ws, capture_output=True)
disc = {m: [l for l in (ws / f"{m}.lst").read_text().splitlines() if "PERCENT DISCREPANCY" in l][-1].split("=")[-1].strip() for m in ("regional", "wellfield")}
print("delivered model, water-budget discrepancy period 2 (%):", disc)

# 2. flow solver tightened; period 2 (pumping) made long
(ws / "flow.ims").write_text("""BEGIN options
  COMPLEXITY simple
END options
BEGIN nonlinear
  OUTER_DVCLOSE 1.0e-7
  OUTER_MAXIMUM 500
END nonlinear
BEGIN linear
  INNER_MAXIMUM 500
  INNER_DVCLOSE 1.0e-8
  INNER_RCLOSE 1.0e-4 STRICT
  LINEAR_ACCELERATION bicgstab
END linear
""")
(ws / "cedarflats.tdis").write_text("""BEGIN options
  TIME_UNITS days
END options
BEGIN dimensions
  NPER 2
END dimensions
BEGIN perioddata
  1.0 1 1.0
  7.305e9 1 1.0
END perioddata
""")
# 3. transport models
for g, t in (("regional", "age_reg"), ("wellfield", "age_wf")):
    (ws / f"{t}.nam").write_text(f"""BEGIN options
  SAVE_FLOWS
END options
BEGIN packages
  DIS6 {g}.dis
  IC6 {t}.ic
  ADV6 {t}.adv
  DSP6 {t}.dsp
  MST6 {t}.mst
  SSM6 {t}.ssm
  OC6 {t}.oc
END packages
""")
    (ws / f"{t}.ic").write_text("BEGIN griddata\n  strt\n    CONSTANT 0.0\nEND griddata\n")
    (ws / f"{t}.adv").write_text("BEGIN options\n  SCHEME upstream\nEND options\n")
    (ws / f"{t}.dsp").write_text("BEGIN options\nEND options\nBEGIN griddata\n  alh\n    CONSTANT 100.0\n  alv\n    CONSTANT 100.0\n"
                                 "  ath1\n    CONSTANT 10.0\n  ath2\n    CONSTANT 1.0\n  atv\n    CONSTANT 1.0\nEND griddata\n")
    (ws / f"{t}.mst").write_text(f"BEGIN options\n  ZERO_ORDER_DECAY\nEND options\nBEGIN griddata\n  porosity\n    CONSTANT {POROSITY}\n"
                                 "  decay\n    CONSTANT -1.0\nEND griddata\n")
    (ws / f"{t}.ssm").write_text("BEGIN options\nEND options\nBEGIN sources\nEND sources\n")
    (ws / f"{t}.oc").write_text(f"BEGIN options\n  CONCENTRATION FILEOUT {t}.ucn\nEND options\nBEGIN period 1\n  SAVE CONCENTRATION LAST\n  PRINT BUDGET LAST\nEND period\n")
    (ws / f"{t}.gwfgwt").write_text("")
(ws / "age.ims").write_text("""BEGIN options
END options
BEGIN nonlinear
  OUTER_DVCLOSE 1.0e-5
  OUTER_MAXIMUM 100
END nonlinear
BEGIN linear
  INNER_MAXIMUM 500
  INNER_DVCLOSE 1.0e-6
  INNER_RCLOSE 1.0e-4 STRICT
  LINEAR_ACCELERATION bicgstab
END linear
""")
gg = (ws / "nested.gwfgwf").read_text()
block = gg[gg.lower().index("begin exchangedata"):]
nexg = [l.split()[1] for l in gg.splitlines() if l.strip().upper().startswith("NEXG")][0]
(ws / "nested.gwtgwt").write_text(f"""BEGIN options
  GWFMODELNAME1 regional
  GWFMODELNAME2 wellfield
  AUXILIARY ANGLDEGX CDIST
  ADV_SCHEME upstream
END options
BEGIN dimensions
  NEXG {nexg}
END dimensions
{block}""")
(ws / "mfsim.nam").write_text("""BEGIN options
END options
BEGIN timing
  TDIS6 cedarflats.tdis
END timing
BEGIN models
  GWF6 regional.nam regional
  GWF6 wellfield.nam wellfield
  GWT6 age_reg.nam age_reg
  GWT6 age_wf.nam age_wf
END models
BEGIN exchanges
  GWF6-GWF6 nested.gwfgwf regional wellfield
  GWF6-GWT6 age_reg.gwfgwt regional age_reg
  GWF6-GWT6 age_wf.gwfgwt wellfield age_wf
  GWT6-GWT6 nested.gwtgwt age_reg age_wf
END exchanges
BEGIN solutiongroup 1
  IMS6 flow.ims regional wellfield
  IMS6 age.ims age_reg age_wf
END solutiongroup
""")
p = subprocess.run([str(C.MF6)], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in p.stdout, p.stdout[-2000:]
disc2 = {m: [l for l in (ws / f"{m}.lst").read_text().splitlines() if "PERCENT DISCREPANCY" in l][-1].split("=")[-1].strip()
         for m in ("regional", "wellfield", "age_reg", "age_wf")}
print("budget discrepancies after the changes (%):", disc2)
assert all(abs(float(x)) <= 0.05 for x in disc2.values())

# 4. answers
age = {t: flopy.utils.HeadFile(str(ws / f"{t}.ucn"), text="CONCENTRATION").get_data() / 365.25 for t in ("age_reg", "age_wf")}
wel, in_block = [], False
for l in (ws / "wellfield.wel").read_text().splitlines():
    s = l.split()
    if l.strip().lower().startswith("begin period"):
        in_block = int(s[2]) == 2
    elif l.strip().lower().startswith("end period"):
        in_block = False
    elif in_block and len(s) >= 5:
        wel.append((int(s[0]) - 1, int(s[1]) - 1, int(s[2]) - 1, float(s[3]), s[4]))
assert len(wel) == 10 and abs(sum(w[3] for w in wel) + 590 * 192.5) < 1.0
csv = {l.split(",")[0]: (float(l.split(",")[3]), ) for l in (INP / "wells.csv").read_text().splitlines()[1:]}
for n, (gpm,) in csv.items():      # the CSV rates and the WEL file agree (1 gpm = 192.5 ft3/d)
    assert abs(sum(-w[3] for w in wel if w[4].upper() == n) - gpm * 192.5) < 0.5
fw = lambda rows: sum(w[3] * age["age_wf"][w[0], w[1], w[2]] for w in rows) / sum(w[3] for w in rows)
ans = {"age_wellfield_yr": fw(wel), "age_pw3_yr": fw([w for w in wel if w[4].upper() == "PW-3"])}
cells = {}
for l in (INP / "monitoring_wells.csv").read_text().splitlines()[1:]:
    n, x, y, z = l.split(","); x, y, z = float(x), float(y), float(z)
    for g, t in (("regional", "age_reg"), ("wellfield", "age_wf")):
        grb = flopy.mf6.utils.MfGrdFile(str(ws / f"{g}.dis.grb"))
        mg = grb.modelgrid
        x0, y0 = mg.xoffset, mg.yoffset
        if not (x0 < x < x0 + mg.delr.sum() and y0 < y < y0 + mg.delc.sum()):
            continue
        j = int((x - x0) // mg.delr[0]); i = int((y0 + mg.delc.sum() - y) // mg.delc[0])
        if np.asarray(mg.idomain).reshape(mg.nlay, mg.nrow, mg.ncol)[0, i, j] < 1:
            continue                                   # the regional grid is inactive where the wellfield grid sits
        tops = np.concatenate(([mg.top[i, j]], mg.botm[:-1, i, j]))
        k = int(np.where((mg.botm[:, i, j] <= z) & (z < tops))[0][0])
        cells[n] = (g, k + 1, i + 1, j + 1)
        ans["age_mw_r7_yr" if n == "MW-R7" else "age_mw_w2_yr"] = float(age[t][k, i, j])
        # the screen centre is the centre of that cell
        assert abs(z - (tops[k] + mg.botm[k, i, j]) / 2) < 0.06 and abs((x - x0) / mg.delr[0] - (j + 0.5)) < 1e-3
ref = json.loads((HERE / "answer.json").read_text())
print("cells:", cells)
for k in ref:
    print(f"{k:18s} hand-written files {ans[k]:10.4f}   reference {ref[k]:10.4f}   difference {100 * (ans[k] / ref[k] - 1):+.3f} %")
    assert abs(ans[k] / ref[k] - 1) < 2e-3
assert cells == {"MW-R7": ("regional", 6, 12, 14), "MW-W2": ("wellfield", 6, 9, 11)}
(HERE / "selfcheck.json").write_text(json.dumps({"answers_from_hand_written_files": ans, "cells": cells, "delivered_flow_budget_discrepancy_percent": disc,
                                                  "budget_discrepancy_after_changes_percent": disc2}, indent=1))
C.clean_binaries(ws)
print("selfcheck passed")
