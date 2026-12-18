"""Shared helpers of the statement checks (provenance.py, placement_statement.py, estimate_check.py): the solver's
one-line explanations in WS/trace.json, the request text WS/.request.md, MF6 grids read from the binary grid files
(.grb), list-package input (PERIOD / PACKAGEDATA / CONNECTIONDATA blocks, OPEN/CLOSE files), units, and the
[FAIL] / [WARN] / [INFO] / [SKIP] report with exit code 1 only on FAIL (as finish_gate.py).
"""
from __future__ import annotations

import json
import math
import re
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
import mf6_read as R  # noqa: E402
import units as UN  # noqa: E402

TRACE_FILE = "trace.json"
REQUEST_FILE = ".request.md"
MIN_ANSWER = 8                 # a trace.json line counts with at least this many characters (as finish_gate.py)


# ------------------------------------------------------------------------------------------------ trace.json
def norm_key(s) -> str:
    """A trace.json key as compared (as finish_gate.py and trace_request.py: no case, single spaces, no quotes)."""
    return re.sub(r"\s+", " ", str(s).replace("−", "-").replace("×", "x").strip().strip("\"'`")).lower()


def read_trace(ws, path=None) -> tuple[dict, str]:
    """({compared key: answer}, problem text or "") of WS/trace.json (or path)."""
    f = Path(path) if path else Path(ws) / TRACE_FILE
    if not f.exists():
        return {}, ""
    try:
        d = json.loads(f.read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as e:
        return {}, f"{f.name} is not valid JSON ({e}): none of its lines count"
    if not isinstance(d, dict):
        return {}, f"{f.name} holds a {type(d).__name__}, not a JSON object of key: one-line reason"
    return {norm_key(k): str(v).strip() for k, v in d.items()}, ""


def answer_for(trace: dict, key: str) -> str:
    a = trace.get(norm_key(key), "")
    return a if len(a) >= MIN_ANSWER else ""


# ------------------------------------------------------------------------------------------------ request
def read_request(ws, path=None) -> str | None:
    f = Path(path) if path else Path(ws) / REQUEST_FILE
    try:
        return f.read_text(errors="replace")
    except OSError:
        return None


FEATURE_RE = re.compile(
    r"\b(wells?|wellfield|boreholes?|galler(?:y|ies)|rivers?|streams?|creeks?|canals?|channels?|drains?|ditch(?:es)?|"
    r"trench(?:es)?|lakes?|ponds?|reservoirs?|basins?|pits?|lagoons?|springs?|inlet|outlet|"
    r"(?:west|east|north|south|left|right|inland|upstream|downstream)(?:ern)?\s+(?:boundary|boundaries|edges?|sides?|"
    r"columns?|faces?|ends?)|(?:constant|specified|fixed)[- ]heads?|sources?|spills?|leaks?|landfills?|barriers?|"
    r"faults?|(?:slurry |cutoff )?walls?|zones?|(?:observation|monitoring) (?:wells?|points?)|piezometers?)\b", re.I)


def request_features(text: str | None) -> list[str]:
    """Words of the request that name a placed feature ("creek", "west boundary", "observation well"), in order."""
    if not text:
        return []
    body = re.split(r"\n-{3,}\s*\n", text)[0]
    return list(dict.fromkeys(" ".join(m.group(1).lower().split()) for m in FEATURE_RE.finditer(body)))


def feature_sentences(text: str | None) -> dict:
    """{feature word: the first request sentence that names it} (the placement.json template's "request")."""
    out = {}
    if not text:
        return out
    body = re.split(r"\n-{3,}\s*\n", text)[0]
    for sent in re.split(r"(?<=[.;:!?])\s+|\n\s*\n", body):
        for m in FEATURE_RE.finditer(sent):
            w = " ".join(m.group(1).lower().split())
            out.setdefault(w, " ".join(sent.split())[:300])
    return out


def year_days(text: str | None) -> float | None:
    """The length of the year the request states (365, 365.25, 360: "use 365 days per year", "years of 365.25 d",
    "a 365-day year"), None if it does not say (as trace_request.year_days_of)."""
    if not text:
        return None
    s = request_body(text).replace("\u00a0", " ")
    m = re.search(r"\b(36[0-6](?:\.\d+)?)\s?-?\s?(?:d|days?)\b\s?(?:/|per|in a|a|-)?\s?(?:yr|years?)\b", s, re.I) or \
        re.search(r"(?:yr|years?)\b[^.;\n]{0,25}?\b(36[0-6](?:\.\d+)?)\s?-?\s?(?:d|days?)\b", s, re.I)
    return float(m.group(1)) if m else None


def request_body(text: str) -> str:
    """The request without the answer-key footer (a part after a line '---' that only lists the keys)."""
    parts = re.split(r"\n-{3,}\s*\n", text)
    while len(parts) > 1 and re.search(r"answer\.json|exactly these keys", parts[-1]):
        parts.pop()
    s = "\n---\n".join(parts)
    return (s.replace("−", "-").replace("–", "-").replace("—", " - ").replace(" ", " ")
            .replace(" ", " ").replace(" ", " ").replace("×", "x"))


# ------------------------------------------------------------------------------------------------ simulations
def find_sims(root, depth: int = 3) -> list[Path]:
    out = []

    def walk(d: Path, level: int):
        if (d / "mfsim.nam").is_file():
            out.append(d)
        if level >= depth:
            return
        try:
            subs = sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith((".", "__")))
        except OSError:
            return
        for s in subs:
            walk(s, level + 1)

    walk(Path(root), 0)
    return out


def sim_of(path) -> Path | None:
    """The nearest folder at or above path that holds mfsim.nam."""
    p = Path(path).resolve()
    for d in [p] + list(p.parents) if p.is_dir() else list(p.parents):
        if (d / "mfsim.nam").is_file():
            return d
    return None


def models(sim) -> list:
    """[(mtype, mname, [(ftype, fname, pname)])] of a simulation folder."""
    return R._models(sim)


def output_owner(sim, file) -> tuple[str, str] | None:
    """(mtype, mname) of the model whose OC (or a package) writes `file`."""
    name = Path(file).name.lower()
    for mt, mn, pk in models(sim):
        for ft, fn, pn in pk:
            for k, v in R._fileout(sim, fn).items():
                if k != "FLOW_PACKAGE_NAME" and Path(v).name.lower() == name:
                    return mt, mn
    return None


def output_package(sim, file) -> tuple[str, str, str, str] | None:
    """(mtype, mname, ftype, pname) of the package whose FILEOUT writes `file` (OC6 for the model's head /
    concentration / budget files; LAK6, SFR6, MAW6, LKE6, ... for a package's own output: a feature value)."""
    name = Path(file).name.lower()
    for mt, mn, pk in models(sim):
        for ft, fn, pn in pk:
            for k, v in R._fileout(sim, fn).items():
                if k != "FLOW_PACKAGE_NAME" and Path(v).name.lower() == name:
                    return mt, mn, ft, pn
    return None


def flow_partner(sim, mname) -> str | None:
    """The GWF model a GWT / GWE / PRT model is coupled to (an exchange of mfsim.nam, else the only GWF)."""
    for name, hdr, lines in R.pp_blocks(Path(sim) / "mfsim.nam"):
        if name == "EXCHANGES":
            for l in lines:
                t = [x.strip("'\"") for x in l.split()]
                if len(t) >= 4 and t[0].upper().startswith("GWF6-") and t[3].upper() == str(mname).upper():
                    return t[2]
    gw = [mn for t, mn, _ in models(sim) if t == "GWF6"]
    return gw[0] if len(gw) == 1 else None


def grb_of(sim, mname) -> Path | None:
    """Binary grid file of a model (GWT / GWE / PRT: the flow model's)."""
    mt = None
    for t, mn, pk in models(sim):
        if mn.upper() != str(mname).upper():
            continue
        mt = t
        for ft, fn, pn in pk:
            if ft in ("DIS6", "DISV6", "DISU6"):
                for g in (Path(sim) / f"{fn}.grb", Path(sim) / f"{mn}.{ft[:-1].lower()}.grb"):
                    if g.exists():
                        return g
    if mt is not None and mt != "GWF6":
        gw = flow_partner(sim, mname)
        if gw and gw.upper() != str(mname).upper():
            return grb_of(sim, gw)
    return None


def grid_of(sim, mname) -> "Grid | None":
    """The grid of a model: from its (or its flow model's) .grb, else from the DIS / DISV input (a GWE or GWT model
    without a flow model writes no .grb)."""
    g = grb_of(sim, mname)
    if g is not None:
        return grid(g)
    try:
        mg = modelgrid_from_input(sim, mname)
    except Exception:  # noqa: BLE001
        return None
    return Grid(mg=mg) if mg is not None else None


def modelgrid_from_input(sim, mname):
    """A flopy StructuredGrid / VertexGrid built from the DIS / DISV input file of a model (None for DISU)."""
    import flopy
    files = model_files(sim, mname)
    dis = next(((ft, p) for ft, p, pn in files if ft in ("DIS6", "DISV6")), None)
    if dis is None:
        return None
    ft, p = dis
    dims, opts = {}, {}
    bl = R.pp_blocks(p)
    for name, hdr, lines in bl:
        if name == "DIMENSIONS":
            for l in lines:
                t = l.split()
                if len(t) >= 2:
                    dims[t[0].upper()] = int(t[1])
        elif name == "OPTIONS":
            for l in lines:
                t = l.split()
                if t:
                    opts[t[0].upper()] = t[1:]
    off = dict(xoff=float((opts.get("XORIGIN") or [0])[0]), yoff=float((opts.get("YORIGIN") or [0])[0]),
               angrot=float((opts.get("ANGROT") or [0])[0]))
    gd = next((lines for name, hdr, lines in bl if name == "GRIDDATA"), [])
    nlay = dims.get("NLAY", 1)

    def arr(nm, shape):
        a = R._pp_named_arrays(gd, shape, Path(p).parent, [nm]).get(nm)
        return None if a is None else np.asarray(a, float)
    if ft == "DIS6":
        nr, nc = dims["NROW"], dims["NCOL"]
        top, botm = arr("top", (nr, nc)), arr("botm", (nlay, nr, nc))
        idom = arr("idomain", (nlay, nr, nc))
        return flopy.discretization.StructuredGrid(delc=arr("delc", (nr,)), delr=arr("delr", (nc,)),
                                                   top=top.reshape(nr, nc), botm=botm.reshape(nlay, nr, nc),
                                                   idomain=None if idom is None else idom.astype(int).reshape(nlay, nr, nc),
                                                   nlay=nlay, nrow=nr, ncol=nc, **off)
    ncpl = dims["NCPL"]
    verts, cell2d = [], []
    for name, hdr, lines in bl:
        if name == "VERTICES":
            verts = [[int(l.split()[0]) - 1, float(l.split()[1]), float(l.split()[2])] for l in lines if l.split()]
        elif name == "CELL2D":
            for l in lines:
                t = l.split()
                if t:
                    cell2d.append([int(t[0]) - 1, float(t[1]), float(t[2]), int(t[3])] + [int(v) - 1 for v in t[4:]])
    top, botm = arr("top", (ncpl,)), arr("botm", (nlay, ncpl))
    idom = arr("idomain", (nlay, ncpl))
    return flopy.discretization.VertexGrid(vertices=verts, cell2d=cell2d, top=top, botm=botm.reshape(nlay, ncpl),
                                           idomain=None if idom is None else idom.astype(int).reshape(nlay, ncpl),
                                           nlay=nlay, ncpl=ncpl, **off)


def model_units(sim, mname) -> tuple[str, str]:
    """(length unit, time unit) short names: ('m', 'd'); undefined: ('m?', 'd?')."""
    import mf6_units as MU
    try:
        tu = {"DAYS": "d", "SECONDS": "s", "MINUTES": "min", "HOURS": "h", "YEARS": "yr"}.get(MU.time_units(sim), "d?")
    except Exception:  # noqa: BLE001
        tu = "d?"
    try:
        lu = {"METERS": "m", "FEET": "ft", "CENTIMETERS": "cm"}.get(MU.length_units(sim, mname), "m?")
    except Exception:  # noqa: BLE001
        lu = "m?"
    return lu, tu


def period_starts(sim) -> list[float]:
    try:
        return [float(x) for x in R.tdis_info(sim)["starts"]] + [float(R.tdis_info(sim)["tend"])]
    except Exception:  # noqa: BLE001
        return [0.0]


def first_transient_start(sim) -> float:
    """Start time of the first transient stress period of a simulation (STO, or MST / EST of a transport model:
    converge.transient_periods); 0.0 when the first period is transient or nothing can be read."""
    try:
        import converge as C
        info = R.tdis_info(sim)
        flags = C.transient_periods(C.read_layout(Path(sim)), len(info["perioddata"]))
        k = next((i for i, f in enumerate(flags) if f), None)
        return float(info["starts"][k]) if k else 0.0
    except Exception:  # noqa: BLE001
        return 0.0


# ------------------------------------------------------------------------------------------------ grids
class Grid:
    """A DIS / DISV grid from its .grb (DISU: only node counts). Cells are (k, i): k the 0-based layer, i the
    0-based cell of a layer (DIS: row * ncol + col; DISV: icell2d). Ids printed for people are 1-based."""

    def __init__(self, grb=None, mg=None):
        import flopy
        self._polys = None
        if grb is None:                                      # a flopy modelgrid built from the input files
            self.path, self.mg = None, mg
            self.type = "DIS" if mg.grid_type == "structured" else "DISV"
            self.nlay = int(mg.nlay)
            if self.type == "DIS":
                self.nrow, self.ncol = int(mg.nrow), int(mg.ncol)
                self.ncpl = self.nrow * self.ncol
            else:
                self.nrow, self.ncol, self.ncpl = 1, int(mg.ncpl), int(mg.ncpl)
            self.bots = np.asarray(mg.botm, float).reshape(self.nlay, self.ncpl)
            self.tops = np.vstack([np.asarray(mg.top, float).reshape(1, -1), self.bots[:-1]])
            idom = mg.idomain
            self.idomain = (np.asarray(idom, int).reshape(self.nlay, self.ncpl) if idom is not None
                            else np.ones((self.nlay, self.ncpl), int))
            self.xc = np.asarray(mg.xcellcenters, float).ravel()
            self.yc = np.asarray(mg.ycellcenters, float).ravel()
            return
        self.path = Path(grb)
        gf = flopy.mf6.utils.MfGrdFile(str(grb), verbose=False)
        self.type = gf.grid_type.upper()
        self.mg = R._grid(grb)
        self.nlay = int(gf.nlay) if self.type != "DISU" else 1
        if self.type == "DIS":
            self.nrow, self.ncol = int(gf.nrow), int(gf.ncol)
            self.ncpl = self.nrow * self.ncol
        elif self.type == "DISV":
            self.nrow, self.ncol, self.ncpl = 1, int(gf.ncpl), int(gf.ncpl)
        else:
            self.nrow, self.ncol, self.ncpl = 1, int(gf.nodes), int(gf.nodes)
        n = self.nlay * self.ncpl
        top = np.asarray(gf.top, float).ravel()
        bot = np.asarray(gf.bot, float).ravel()
        if self.type == "DISU":
            self.tops, self.bots = top.reshape(1, -1), bot.reshape(1, -1)
        else:
            self.bots = bot.reshape(self.nlay, self.ncpl)
            self.tops = np.vstack([top.reshape(1, -1)[:, :self.ncpl], self.bots[:-1]])
        idom = getattr(gf, "idomain", None)
        self.idomain = (np.asarray(idom, int).reshape(self.nlay, self.ncpl) if idom is not None and np.size(idom) == n
                        else np.ones((self.nlay, self.ncpl), int))
        if self.type != "DISU":
            self.xc = np.asarray(self.mg.xcellcenters, float).ravel()
            self.yc = np.asarray(self.mg.ycellcenters, float).ravel()
        self._polys = None

    # ids
    def cellid(self, k, i) -> tuple:
        if self.type == "DIS":
            return (k + 1, i // self.ncol + 1, i % self.ncol + 1)
        if self.type == "DISV":
            return (k + 1, i + 1)
        return (i + 1,)

    def from_cellid(self, cid) -> tuple[int, int]:
        c = [int(v) for v in (cid if isinstance(cid, (list, tuple)) else [cid])]
        if self.type == "DIS" and len(c) == 3:
            return c[0] - 1, (c[1] - 1) * self.ncol + c[2] - 1
        if self.type == "DISV" and len(c) == 2:
            return c[0] - 1, c[1] - 1
        if len(c) == 1:
            return self.from_node(c[0])
        raise ValueError(f"cell id {cid} does not fit a {self.type} grid")

    def node(self, k, i) -> int:
        return k * self.ncpl + i + 1

    def from_node(self, n) -> tuple[int, int]:
        n = int(n) - 1
        return n // self.ncpl, n % self.ncpl

    # geometry
    def cell_at(self, x, y) -> int | None:
        if self.type == "DISU":
            return None
        try:
            r = self.mg.intersect(float(x), float(y))
        except Exception:  # noqa: BLE001
            return None
        if self.type == "DIS":
            if r is None or any(v is None or (isinstance(v, float) and math.isnan(v)) for v in r):
                return None
            return int(r[0]) * self.ncol + int(r[1])
        if r is None or (isinstance(r, float) and math.isnan(r)):
            return None
        return int(r)

    def centre(self, k, i) -> tuple[float, float, float]:
        return float(self.xc[i]), float(self.yc[i]), 0.5 * float(self.tops[k, i] + self.bots[k, i])

    def size(self, i) -> float:
        """Typical horizontal size of cell i (square root of its area)."""
        try:
            return math.sqrt(self.polygons()[i].area)
        except Exception:  # noqa: BLE001
            return 0.0

    def half_widths(self, i) -> tuple[float, float]:
        """Half the extent of cell i along x and along y."""
        try:
            x0, y0, x1, y1 = self.polygons()[i].bounds
            return 0.5 * (x1 - x0), 0.5 * (y1 - y0)
        except Exception:  # noqa: BLE001
            h = 0.5 * self.size(i)
            return h, h

    def layers_holding(self, i, z, tol=1e-6) -> list[int]:
        """0-based layers whose [bottom, top] at cell i holds z (two at a face)."""
        out = []
        for k in range(self.nlay):
            t, b = float(self.tops[k, i]), float(self.bots[k, i])
            e = tol * max(1.0, abs(t - b))
            if b - e <= z <= t + e:
                out.append(k)
        return out

    def layers_bracketing(self, i, z) -> list[int]:
        """0-based layers whose centres at cell i are the nearest above and below z (interpolation between centres)."""
        zc = 0.5 * (self.tops[:, i] + self.bots[:, i])
        above = [k for k in range(self.nlay) if zc[k] >= z]
        below = [k for k in range(self.nlay) if zc[k] <= z]
        out = []
        if above:
            out.append(min(above, key=lambda k: zc[k] - z))
        if below:
            out.append(min(below, key=lambda k: z - zc[k]))
        return sorted(set(out))

    def polygons(self):
        if self._polys is None:
            from shapely.geometry import Polygon
            self._polys = [Polygon(self.mg.get_cell_vertices(i // self.ncol, i % self.ncol) if self.type == "DIS"
                                   else self.mg.get_cell_vertices(i)) for i in range(self.ncpl)]
        return self._polys

    def boundary_cells(self) -> tuple[list[int], object, float]:
        """(cells with an edge on the outline of the active domain, that outline as lines, typical cell size). An edge
        is on the outline when no other active cell has it (v2.6.3)."""
        if getattr(self, "_outline", None) is None:
            from shapely.geometry import MultiLineString
            act = (np.asarray(self.idomain) > 0).any(axis=0) if self.idomain is not None else np.ones(self.ncpl, bool)
            polys = self.polygons()
            idx = [i for i in range(self.ncpl) if act[i]]
            size = float(np.median([math.sqrt(max(polys[i].area, 0.0)) for i in idx])) if idx else 1.0
            q = max(size * 1e-6, 1e-9)
            key = lambda xy: (round(xy[0] / q), round(xy[1] / q))  # noqa: E731
            count, owner = {}, {}
            for i in idx:
                c = list(polys[i].exterior.coords)[:-1]
                for a, b in zip(c, c[1:] + c[:1]):
                    e = tuple(sorted((key(a), key(b))))
                    if e[0] == e[1]:
                        continue
                    count[e] = count.get(e, 0) + 1
                    owner.setdefault(e, (i, (a, b)))
            edges = [(owner[e][0], owner[e][1]) for e, n in count.items() if n == 1]
            self._outline = (sorted({i for i, _ in edges}), MultiLineString([ab for _, ab in edges]) if edges else None,
                             size)
        return self._outline

    def boundary_line_cells(self, ln) -> list[int] | None:
        """The cells a polyline on the outline of the active domain stands for: the boundary cells within half a cell
        of it (v2.6.3: a shoreline drawn on the domain boundary, e.g. a circle the DISV outline follows, clips the
        interior cells next to it, which a fixed-head line must not hold). None when the line is not on the outline
        (a point further than half a cell from it)."""
        from shapely.geometry import Point
        cells, outline, size = self.boundary_cells()
        if outline is None or not cells:
            return None
        tol = 0.5 * size
        n = max(int(math.ceil(ln.length / (0.5 * size))), 1)        # the whole line, not only its vertices (a
        pts = [ln.interpolate(j / n, normalized=True) for j in range(n + 1)]   # line across the domain ends on it)
        if any(outline.distance(Point(xy)) > tol for xy in ln.coords) or any(outline.distance(q) > tol for q in pts):
            return None
        polys = self.polygons()
        out = [i for i in cells if polys[i].distance(ln) <= tol]
        return out or None

    def line_gaps(self, ln, cells) -> tuple[int, float]:
        """(number of stretches, total length) of a polyline with none of cells (plane indices) within half a cell:
        the coverage of a boundary line by a package's cells (v2.6.3)."""
        from shapely.geometry import Point
        from shapely.ops import unary_union
        _, _, size = self.boundary_cells()
        tol = 0.5 * size
        polys = self.polygons()
        near = unary_union([polys[i] for i in cells]).buffer(tol) if cells else None
        n = max(int(math.ceil(ln.length / (0.25 * size))), 1)
        cov = [near is not None and near.contains(ln.interpolate(j / n, normalized=True)) for j in range(n + 1)]
        gaps, run, length = 0, False, 0.0
        for c in cov:
            if not c and not run:
                gaps += 1
            run = not c
            length += 0.0 if c else ln.length / n
        return gaps, length

    def cells_on_line(self, pts) -> list[int]:
        """Cells (i) a polyline crosses (a piece of positive length inside the cell)."""
        from shapely.geometry import LineString
        ln = LineString([(float(a), float(b)) for a, b in pts])
        out = []
        for i, p in enumerate(self.polygons()):
            if p.intersects(ln) and p.intersection(ln).length > 1e-9 * max(1.0, ln.length):
                out.append(i)
        if not out:                                           # a line on cell edges: cells touching it
            out = [i for i, p in enumerate(self.polygons()) if p.intersects(ln)]
        return out

    def cells_in_polygon(self, pts) -> list[int]:
        """Cells (i) whose centre lies inside the polygon (or on its edge)."""
        from shapely.geometry import Point, Polygon
        pg = Polygon([(float(a), float(b)) for a, b in pts])
        return [i for i in range(self.ncpl) if pg.buffer(1e-9 * math.sqrt(max(pg.area, 1e-30))).contains(
            Point(self.xc[i], self.yc[i]))]

    def side_cells(self, side, k) -> list[int]:
        """Cells (i) of layer k on a side of the active domain: west = the first active cell of each row, east the
        last, north the first of each column, south the last (DIS); DISV: active cells touching that edge of the
        active cells' bounding box."""
        act = self.idomain[k] > 0
        side = side.lower()
        if self.type == "DIS":
            a = act.reshape(self.nrow, self.ncol)
            out = []
            if side in ("west", "east"):
                for r in range(self.nrow):
                    cs = np.flatnonzero(a[r])
                    if cs.size:
                        out.append(r * self.ncol + int(cs[0] if side == "west" else cs[-1]))
            elif side in ("north", "south"):
                for c in range(self.ncol):
                    rs = np.flatnonzero(a[:, c])
                    if rs.size:
                        out.append(int(rs[0] if side == "north" else rs[-1]) * self.ncol + c)
            return sorted(out)
        polys = self.polygons()
        idx = [i for i in range(self.ncpl) if act[i]]
        if not idx:
            return []
        b = np.array([polys[i].bounds for i in idx])
        lim = {"west": b[:, 0].min(), "east": b[:, 2].max(), "south": b[:, 1].min(), "north": b[:, 3].max()}[side]
        col = {"west": 0, "east": 2, "south": 1, "north": 3}[side]
        tol = 1e-6 * max(1.0, float(np.ptp(b)))
        return sorted(i for i, bb in zip(idx, b) if abs(bb[col] - lim) <= tol)


@lru_cache(maxsize=16)
def _grid_cached(path, mtime):
    return Grid(path)


def grid(grb) -> Grid:
    p = Path(grb)
    return _grid_cached(str(p.resolve()), p.stat().st_mtime)


# ------------------------------------------------------------------------------------------------ input files
def _lines(path) -> list[str]:
    return R._pp_lines(Path(path))


def blocks(path) -> list:
    """[(NAME, header tokens, [lines])] of an MF6 input file, OPEN/CLOSE list files expanded in place."""
    out = []
    for name, hdr, lines in R.pp_blocks(path):
        ex = []
        for l in lines:
            t = l.split()
            if t and t[0].upper() in ("OPEN/CLOSE", "OPEN_CLOSE") and len(t) > 1 and name not in ("GRIDDATA",):
                f = Path(path).parent / t[1].strip("'\"")
                ex += [x for x in _lines(f) if x.split()]
            else:
                ex.append(l)
        out.append((name, hdr, ex))
    return out


def options(path) -> dict:
    return R.pp_options(path)


def model_files(sim, mname) -> list[tuple[str, Path, str]]:
    """[(FTYPE, path, PNAME upper)] of a model's packages."""
    for mt, mn, pk in models(sim):
        if mn.upper() == str(mname).upper():
            return [(ft, Path(sim) / fn, pn.upper()) for ft, fn, pn in pk]
    return []


# ------------------------------------------------------------------------------------------------ units and numbers
def unit_factor(src, dst):
    """Factor converting unit src into dst (None if not convertible)."""
    if not src or not dst:
        return None
    if src == dst:
        return 1.0
    try:
        fs, ds = UN._parse_unit(src)[:2]
        fd, dd = UN._parse_unit(dst)[:2]
    except Exception:  # noqa: BLE001
        return None
    if tuple(float(x) for x in ds) != tuple(float(x) for x in dd):
        return None
    return fs / fd


def to_model(value, unit, model_unit, year_days=(365.25, 365.0)) -> list[float]:
    """The value in model units (two readings when a year or month is involved); [value] without a unit."""
    if not unit or not model_unit:
        return [float(value)]
    if model_unit.endswith("?"):                     # units not labelled: the number as given, or in the default unit
        return sorted({float(value)} | set(to_model(value, unit, model_unit.rstrip("?"), year_days)))
    out = []
    for yd in year_days:
        try:
            fs = UN._parse_unit(unit, yd)[0]
            fd = UN._parse_unit(model_unit.rstrip("?"), yd)[0]
            out.append(float(value) * fs / fd)
        except Exception:  # noqa: BLE001
            return [float(value)]
    return sorted(set(out))


def num(s: str) -> float:
    """A number as written: '1,500', '-14.5', '1p5' (key names), '2.9e-4'."""
    s = str(s).replace(",", "").replace("−", "-").strip()
    if re.fullmatch(r"\d+p\d+", s):
        s = s.replace("p", ".")
    return float(s)


def close(a, b, rel=1e-6, abs_=1e-12) -> bool:
    return abs(float(a) - float(b)) <= max(abs_, rel * max(abs(float(a)), abs(float(b))))


# ------------------------------------------------------------------------------------------------ report
class Report:
    """Tagged lines; exit code 1 only when a [FAIL] is present."""

    def __init__(self, title: str):
        self.lines = [title]
        self.items = []                 # dicts: tag, aspect, key, message, answer

    def add(self, tag, msg, **kw):
        self.lines.append(f"[{tag}] {msg}")
        self.items.append(dict(tag=tag, message=msg, **kw))

    def info(self, msg):
        self.lines.append(msg)

    def count(self, tag) -> int:
        return sum(1 for x in self.items if x["tag"] == tag)

    def text(self) -> str:
        return "\n".join(self.lines)

    def code(self) -> int:
        return 1 if self.count("FAIL") else 0
