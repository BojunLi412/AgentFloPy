"""Triggers of the formulation check of converge.py: may this run's answer depend on MF6's GWF formulation?

Read from a simulation folder that holds its own output (converge.py calls it on the baseline copy, after the
baseline run), no MF6 run. A GWF model run WITHOUT the NEWTON option triggers when
  dry     a convertible cell (NPF ICELLTYPE not 0, IDOMAIN > 0) whose starting head (IC STRT) was above its bottom
          ends dry (head HDRY in the last saved record). The standard formulation removes such a cell from the
          solution for good (no rewetting), so the answer can depend on the iteration path and the starting head
          (MF6 GWF documentation, NPF "Applicability and Limitations": "These types of issues with wetting and
          drying can normally be eliminated by using the Newton-Raphson formulation"). Cells in the column of a
          pumping well (WEL with Q < 0, a MAW connection), or next to that column, are named first.
  maw     a MAW connection in a convertible cell whose top is above the cell head or the well-bore head (MAW HEAD
          FILEOUT; not saved: the cell head alone). MF6 6.8.1 scales the well-to-cell conductance by a saturation
          that the standard formulation takes from the MEAN of the cell and well-bore heads and the Newton
          formulation from the higher of the two (the cell head when pumping) (gwf-maw.f90,
          maw_calculate_saturation); the documentation (tm6a55, eq. 7-40) gives the cell saturation. So a pumping
          well whose well-bore head is below the top of a full convertible cell already differs.
Models that use NEWTON, have no convertible cell, or saved no heads do not trigger. (Development task HPK01: one
layer-1 cell above the pumping well dries and the MAW cell is 93 % saturated; Picard 14.09 m, Newton 14.70 m.)

  newton_triggers(sim_dir) -> {"triggered": bool, "text": str, "models": [GWF model names to switch],
                               "newton": [models already on NEWTON], "per_model": {name: details}, "why": str}
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import audit_defaults as AD                       # same folder: the MF6 text readers of the toolkit

HDRY = -1e29                                      # MF6 writes HDRY = -1e30 for a dry cell (inactive: +1e30)


def _last_heads(m) -> np.ndarray | None:
    f = AD.oc_file(m, "HEAD")
    if f is None:
        return None
    import flopy
    try:
        hf = flopy.utils.HeadFile(str(f), precision="double")
        h = np.asarray(hf.get_data(idx=len(hf.recordarray) - 1), float).ravel()
        hf.close()
    except Exception:                              # noqa: BLE001  an unreadable file: no trigger
        return None
    return h


def _label(g, n: int) -> str:
    k = n // g.ncpl
    if g.kind == "DIS6":
        i, j = divmod(n % g.ncpl, g.ncol)
        return f"({k + 1}, {i + 1}, {j + 1})"
    if g.kind == "DISV6":
        return f"(layer {k + 1}, cell2d {n % g.ncpl + 1})"
    return f"node {n + 1}"


def _maw_heads(m, p) -> dict:
    """{well number (text): last well-bore head} from the MAW HEAD FILEOUT file ({} if not saved)."""
    o = p.text.options().get("HEAD")
    if not o or len(o) < 2 or o[0].upper() != "FILEOUT":
        return {}
    f = m.ws / o[1]
    if not f.is_file() or f.stat().st_size == 0:
        return {}
    import flopy
    try:
        hf = flopy.utils.HeadFile(str(f), text="HEAD", precision="double")
        h = np.asarray(hf.get_data(idx=len(hf.recordarray) - 1), float).ravel()
        hf.close()
    except Exception:                              # noqa: BLE001
        return {}
    return {str(i + 1): float(x) for i, x in enumerate(h)}


def _wells(m, g) -> tuple[set, dict]:
    """(nodes of pumping WEL cells and MAW connections, {node: [(MAW package, well, connection)]})."""
    nc = g.ncid()
    pump, maw = set(), {}
    for p in m.pkgs("WEL6"):
        for rows in AD.period_rows(p.text, m.ws).values():
            for r in rows:
                if len(r) <= nc:
                    continue
                n = g.node(r[:nc])
                q = AD._num(r[nc])
                if n is not None and (q is None or q < 0):          # a time-series rate counts as pumping
                    pump.add(n)
    for p in m.pkgs("MAW6"):
        for r in p.text.rows("CONNECTIONDATA"):
            if len(r) < 2 + nc:
                continue
            n = g.node(r[2:2 + nc])
            if n is not None:
                pump.add(n)
                maw.setdefault(n, []).append((p.pname, r[0], r[1], _maw_heads(m, p).get(str(int(float(r[0]))))))
    return pump, maw


def _near(g, n: int, cols: set) -> str:
    """'in' when the cell is in the column of a well, 'next to' when beside it (DIS), '' otherwise."""
    c = n % g.ncpl
    if c in cols:
        return "in"
    if g.kind == "DIS6":
        i, j = divmod(c, g.ncol)
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ii, jj = i + di, j + dj
            if 0 <= ii < g.nrow and 0 <= jj < g.ncol and ii * g.ncol + jj in cols:
                return "next to"
    return ""


def model_triggers(m) -> dict:
    """Details of one GWF model (AD.Model of a folder with output)."""
    out = {"newton": "NEWTON" in AD.Text(m.nam).options(), "dry": [], "maw": [], "why": ""}
    if out["newton"]:
        return out
    g = m.grid
    npf = m.pkg("NPF6")
    if g is None or g.bot is None or g.top is None or npf is None:
        out["why"] = "grid or NPF not readable"
        return out
    icell = AD.griddata(npf.text, ("icelltype",), g, m.ws).get("icelltype")
    conv = np.zeros(g.nodes, bool) if icell is None else (np.nan_to_num(np.asarray(icell, float)) != 0)
    out["convertible"] = int(conv.sum())
    if not conv.any():
        out["why"] = "no convertible cell"
        return out
    h = _last_heads(m)
    if h is None or h.size != g.nodes:
        out["why"] = "no saved heads"
        return out
    ic = m.pkg("IC6")
    strt = AD.griddata(ic.text, ("strt",), g, m.ws).get("strt") if ic is not None else None
    strt = np.full(g.nodes, np.nan) if strt is None or strt.size != g.nodes else np.asarray(strt, float)
    active = np.ones(g.nodes, bool) if g.idomain is None else np.nan_to_num(g.idomain) > 0
    wet0 = ~(strt <= g.bot)                        # unknown starting head: counted as wet
    dry = (h < HDRY) & conv & active & wet0
    pump, maw = _wells(m, g)
    cols = {n % g.ncpl for n in pump}
    rows = []
    for n in np.flatnonzero(dry):
        rows.append((0 if _near(g, n, cols) == "in" else 1 if _near(g, n, cols) else 2, int(n)))
    out["dry"] = [{"cell": _label(g, n), "near": ("in", "next to", "")[r]} for r, n in sorted(rows)]
    for n, conns in sorted(maw.items()):
        if not conv[n] or not h[n] > HDRY:
            continue
        for pname, well, icon, hw in conns:
            low = min(h[n], hw) if hw is not None and abs(hw) < 1e29 else h[n]
            if low < g.top[n]:
                sat = (min(h[n], g.top[n]) - g.bot[n]) / (g.top[n] - g.bot[n])
                out["maw"].append({"well": f"{pname} well {well}", "cell": _label(g, n), "saturation": float(sat),
                                   "well_head": hw, "below": "cell" if h[n] < g.top[n] else "well bore"})
    return out


def newton_triggers(sim_dir: Path) -> dict:
    sim = AD.load_sim(Path(sim_dir))
    res = {"triggered": False, "text": "", "models": [], "newton": [], "per_model": {}, "why": ""}
    reasons, whys = [], []
    for name, m in sim.models.items():
        if m.mtype != "GWF6":
            continue
        d = model_triggers(m)
        res["per_model"][m.name] = d
        if d["newton"]:
            res["newton"].append(m.name)
            continue
        if d.get("convertible"):
            res["models"].append(m.name)
        if d["why"]:
            whys.append(f"{m.name}: {d['why']}")
        if d["dry"]:
            near = [x for x in d["dry"] if x["near"]]
            where = {"in": " in the column of a pumping well", "next to": " next to a pumping well column", "": ""}
            cells = ", ".join(f"{x['cell']}{where[x['near']]}" for x in (near or d["dry"])[:3])
            more = ", ..." if len(d["dry"]) > 3 else ""
            reasons.append(f"{len(d['dry'])} convertible cell(s) of model {m.name!r} that started wet end dry "
                           f"({cells}{more})")
        if d["maw"]:
            conns = ", ".join(f"{x['well']} at {x['cell']}: cell {x['saturation']:.0%} saturated"
                              + (f", well-bore head {x['well_head']:.4g}" if x["well_head"] is not None else "")
                              for x in d["maw"][:3])
            more = ", ..." if len(d["maw"]) > 3 else ""
            reasons.append("MAW connection(s) in convertible cells whose top is above the cell or well-bore head "
                           f"({conns}{more})")
    res["triggered"] = bool(reasons)
    res["text"] = "; ".join(reasons)
    if not res["per_model"]:
        res["why"] = "no GWF model"
    elif not res["models"] and res["newton"]:
        res["why"] = "the GWF model(s) use NEWTON"
    elif not res["models"] and all(d.get("convertible") == 0 for d in res["per_model"].values() if not d["newton"]):
        res["why"] = "no convertible cell (ICELLTYPE 0 everywhere): the formulation does not change the solution"
    elif not res["triggered"]:
        res["why"] = ("no convertible cell that started wet ends dry and no MAW connection in a convertible cell "
                      "below the cell or well-bore head" + (f" ({'; '.join(whys)})" if whys else ""))
    return res
