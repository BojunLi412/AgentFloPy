"""XSS14 self-review: the task solved a second time, written from the task text and the delivered files only,
on a route that shares no code with model.py:

  - the delivered text files are edited as text (no flopy for input): the WEL line is taken out of the flow name
    file, the IMS file is replaced by tight closure criteria;
  - the DISU file is parsed by hand (IAC is not needed; top, bot, vertices and cell2d give the cell of each well);
  - flow is run first with the delivered time discretisation; the age model is a second simulation that reads the
    saved heads and budget (FMI) and reuses the DISU file of the flow model;
  - the 9000-yr inflow age is given with an SPC file of the SSM package (not with an auxiliary variable);
  - a single time step of 1e12 years gives the steady state.

Prints the five answers next to answer.json and writes selfcheck_from_text.json.
"""
import csv, json, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np

BENCH = Path("/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94")
INP = BENCH / "inputs" / "XSS14"
WS = BENCH / "drafts" / "special_sites" / "scratch" / "XSS14" / "selfcheck"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def blocks(path):
    """{block name: list of lines} of an MF6 text input file."""
    out, cur = {}, None
    for line in Path(path).read_text().splitlines():
        t = line.strip()
        if not t or t.startswith("#"):
            continue
        u = t.upper()
        if u.startswith("BEGIN"):
            cur = t.split()[1].lower()
            out.setdefault(cur, [])
        elif u.startswith("END"):
            cur = None
        elif cur:
            out[cur].append(t)
    return out


def read_array(lines, name, n, start=0):
    """Values of the array 'name' (keyword line, then INTERNAL/CONSTANT) from a griddata-type block."""
    i = next(k for k in range(start, len(lines)) if lines[k].split()[0].lower() == name)
    head = lines[i + 1].split()
    if head[0].upper() == "CONSTANT":
        return np.full(n, float(head[1])), i + 2
    assert head[0].upper() == "INTERNAL"
    vals, k = [], i + 2
    while len(vals) < n:
        vals += [float(x) for x in lines[k].split()]
        k += 1
    assert len(vals) == n
    return np.array(vals), k


def run(ws):
    p = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in p.stdout, p.stdout[-2000:]


def main():
    import flopy                                             # only to read the binary output
    if WS.exists():
        shutil.rmtree(WS)
    flow = WS / "flow"
    shutil.copytree(INP / "model", flow)

    # ---- the grid, from the DISU text file
    b = blocks(flow / "alkali.disu")
    dims = {l.split()[0].lower(): int(l.split()[1]) for l in b["dimensions"]}
    nodes, nvert = dims["nodes"], dims["nvert"]
    assert nodes == 2796                                                         # stated in the text
    top, k = read_array(b["griddata"], "top", nodes)
    bot, k = read_array(b["griddata"], "bot", nodes)
    area, k = read_array(b["griddata"], "area", nodes)
    vx = {int(l.split()[0]): (float(l.split()[1]), float(l.split()[2])) for l in b["vertices"]}
    assert len(vx) == nvert
    cells = []
    for l in b["cell2d"]:
        t = l.split()
        cells.append([vx[int(v)] for v in t[4:4 + int(t[3])]])
    assert len(cells) == nodes and np.allclose(area, 1.0e6)                      # 1 km squares

    def node_of(xm, ym, z):
        hit = []
        for n, poly in enumerate(cells):
            xs, ys = [p[0] for p in poly], [p[1] for p in poly]
            if min(xs) <= xm < max(xs) and min(ys) <= ym < max(ys) and bot[n] <= z < top[n]:   # rectangles
                hit.append(n)
        assert len(hit) == 1, (xm, ym, z, hit)
        return hit[0]

    wells = {r["well"]: node_of(float(r["x_km"]) * 1000, float(r["y_km"]) * 1000, float(r["screen_mid_elev_m"]))
             for r in csv.DictReader(open(INP / "sample_wells.csv"))}
    units = {int(r["node"]): r["unit"] for r in csv.DictReader(open(INP / "hydrogeologic_units.csv"))}
    por_u = {"upper_fill": 0.25, "playa_clay": 0.40, "lower_fill": 0.18, "carbonate": 0.02}
    por = np.array([por_u[units[n + 1]] for n in range(nodes)])

    # ---- package lists as text (entry order = order of the budget records)
    def plist(name):
        return [l.split() for l in blocks(flow / f"alkali.{name}")["period"]]
    ghb, evt, drn, wel = plist("ghb"), plist("evt"), plist("drn"), plist("wel")
    inflow = [i for i, r in enumerate(ghb) if r[-1] == "underflow_in"]
    assert len(inflow) == 18 and len(ghb) == 36
    pumping = -sum(float(r[1]) for r in wel)

    # ---- natural flow system: no WEL package; tight closure
    nam = (flow / "alkali.nam").read_text().splitlines()
    assert sum("WEL6" in l.upper() for l in nam) == 1
    (flow / "alkali.nam").write_text("\n".join(l for l in nam if "WEL6" not in l.upper()) + "\n")
    (flow / "alkali.ims").write_text(
        "BEGIN options\n  PRINT_OPTION summary\nEND options\n\nBEGIN nonlinear\n  OUTER_DVCLOSE 1.0e-7\n  OUTER_MAXIMUM 500\n"
        "  UNDER_RELAXATION dbd\n  UNDER_RELAXATION_THETA 0.7\n  UNDER_RELAXATION_KAPPA 0.1\n  UNDER_RELAXATION_GAMMA 0.2\n"
        "  UNDER_RELAXATION_MOMENTUM 0.0\nEND nonlinear\n\nBEGIN linear\n  INNER_MAXIMUM 300\n  INNER_DVCLOSE 1.0e-9\n"
        "  INNER_RCLOSE 1.0e-3 strict\n  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    run(flow)
    lst = (flow / "alkali.lst").read_text()
    disc = float(lst[lst.rfind("PERCENT DISCREPANCY"):].split("=")[1].split()[0])
    assert abs(disc) < 0.005

    # ---- age model (second simulation, FMI)
    tr = WS / "age"
    tr.mkdir()
    shutil.copy(flow / "alkali.disu", tr / "age.disu")
    (tr / "mfsim.nam").write_text("BEGIN options\nEND options\n\nBEGIN timing\n  TDIS6 age.tdis\nEND timing\n\nBEGIN models\n"
                                  "  gwt6 age.nam age\nEND models\n\nBEGIN exchanges\nEND exchanges\n\n"
                                  "BEGIN solutiongroup 1\n  ims6 age.ims age\nEND solutiongroup\n")
    (tr / "age.tdis").write_text("BEGIN options\n  TIME_UNITS years\nEND options\n\nBEGIN dimensions\n  NPER 1\nEND dimensions\n\n"
                                 "BEGIN perioddata\n  1.0e12 1 1.0\nEND perioddata\n")
    (tr / "age.ims").write_text("BEGIN options\nEND options\n\nBEGIN nonlinear\n  OUTER_DVCLOSE 1.0e-6\n  OUTER_MAXIMUM 50\nEND nonlinear\n\n"
                                "BEGIN linear\n  INNER_MAXIMUM 500\n  INNER_DVCLOSE 1.0e-8\n  INNER_RCLOSE 1.0e-10 relative_rclose\n"
                                "  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    (tr / "age.nam").write_text("BEGIN options\nEND options\n\nBEGIN packages\n  DISU6 age.disu disu\n  IC6 age.ic ic\n  ADV6 age.adv adv\n"
                                "  DSP6 age.dsp dsp\n  MST6 age.mst mst\n  SSM6 age.ssm ssm\n  FMI6 age.fmi fmi\n  OC6 age.oc oc\n"
                                "END packages\n")
    (tr / "age.ic").write_text("BEGIN griddata\n  strt\n    CONSTANT 0.0\nEND griddata\n")
    (tr / "age.adv").write_text("BEGIN options\n  SCHEME upstream\nEND options\n")
    # alpha_L -> ALH (ALV = ALH by default), alpha_TH -> ATH1, alpha_TV -> ATH2 (ATV = ATH2 by default); XT3D is the default
    (tr / "age.dsp").write_text("BEGIN options\nEND options\n\nBEGIN griddata\n  alh\n    CONSTANT 200.0\n  ath1\n    CONSTANT 20.0\n"
                                "  ath2\n    CONSTANT 2.0\nEND griddata\n")
    (tr / "age.mst").write_text("BEGIN options\n  ZERO_ORDER_DECAY\nEND options\n\nBEGIN griddata\n  porosity\n    INTERNAL FACTOR 1.0\n" +
                                "\n".join("    " + " ".join(f"{v:.2f}" for v in por[i:i + 20]) for i in range(0, nodes, 20)) +
                                "\n  decay\n    CONSTANT -1.0\nEND griddata\n")
    (tr / "age.ssm").write_text("BEGIN options\nEND options\n\nBEGIN sources\nEND sources\n\nBEGIN fileinput\n  ghb SPC6 FILEIN age_ghb.spc\nEND fileinput\n")
    (tr / "age_ghb.spc").write_text("BEGIN options\nEND options\n\nBEGIN dimensions\n  MAXBOUND 36\nEND dimensions\n\nBEGIN period 1\n" +
                                    "\n".join(f"  {i + 1} CONCENTRATION 9000.0" for i in inflow) + "\nEND period\n")
    (tr / "age.fmi").write_text("BEGIN options\nEND options\n\nBEGIN packagedata\n  GWFHEAD FILEIN ../flow/alkali.hds\n"
                                "  GWFBUDGET FILEIN ../flow/alkali.cbc\nEND packagedata\n")
    (tr / "age.oc").write_text("BEGIN options\n  CONCENTRATION FILEOUT age.ucn\nEND options\n\nBEGIN period 1\n  SAVE CONCENTRATION LAST\nEND period\n")
    run(tr)

    # ---- answers
    age = flopy.utils.HeadFile(str(tr / "age.ucn"), text="CONCENTRATION").get_data().ravel()
    cbc = flopy.utils.CellBudgetFile(str(flow / "alkali.cbc"), precision="double")
    qd, qe = cbc.get_data(text="DRN")[-1], cbc.get_data(text="EVT")[-1]
    assert len(qd) == len(drn) and len(qe) == len(evt)
    assert all(int(r["node"]) == int(e[0]) for r, e in zip(qd, drn)) and all(int(r["node"]) == int(e[0]) for r, e in zip(qe, evt))
    ws_ = [(int(r["node"]) - 1, float(r["q"])) for r, e in zip(qd, drn) if e[-1] == "warm_springs"]
    ans = {"age_mw3_yr": float(age[wells["MW-3"]]), "age_mw9_yr": float(age[wells["MW-9"]]),
           "age_mw10_yr": float(age[wells["MW-10"]]),
           "mean_age_warm_springs_yr": sum(q * age[n] for n, q in ws_) / sum(q for n, q in ws_),
           "playa_et_m3_per_yr": -sum(float(r["q"]) for r, e in zip(qe, evt) if e[-1] == "playa")}
    ref = json.loads((BENCH / "ref" / "XSS14" / "answer.json").read_text())
    out = {"answer": ans, "reference": ref, "rel_diff": {k: ans[k] / ref[k] - 1 for k in ref},
           "counts": {"nodes": nodes, "underflow_in": len(inflow), "warm_springs": len(ws_),
                      "playa": sum(e[-1] == "playa" for e in evt), "wells_removed": len(wel),
                      "pumping_removed_m3_per_yr": pumping, "sampled_wells": len(wells),
                      "nodes_of_key_wells_1based": {w: wells[w] + 1 for w in ("MW-3", "MW-9", "MW-10")}},
           "flow_budget_discrepancy_percent": disc}
    print(json.dumps(out, indent=1))
    assert max(abs(v) for v in out["rel_diff"].values()) < 1e-5
    (BENCH / "ref" / "XSS14" / "selfcheck_from_text.json").write_text(json.dumps(out, indent=1))
    for p in WS.rglob("*"):
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb"):
            p.unlink()


if __name__ == "__main__":
    main()
