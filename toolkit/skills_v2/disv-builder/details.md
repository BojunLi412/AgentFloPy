# DISV builder: details

Evidence for every pitfall in SKILL.md §2, and the longer notes (grid generators, choices with
their test results, check commands). All numbers were tested on MF6 6.8.1 / flopy 3.11.0 unless
marked "mf6io rule". The template `reference/disv_template.py` has three modes: uniform (a DIS
twin), refined (a Gridgen quadtree around a well) and voronoi (a Voronoi or triangle grid + well);
each passes `scripts/check_disv.py` against a DIS reference or Thiem. `scripts/selftest.py` runs
all of them, the hand-built quadtree fallback, and three cases that must FAIL (~40 s).

**Units:** m and DAYS, as in gwf-builder. **Numbering:** flopy takes 0-based `icell2d` and
vertex numbers and writes 1-based files; MF6 messages are 1-based.

## Grid generator routes (all tested on this env)

The env has shapely 2.1.2, pyshp 3.1.6 and geopandas 1.2.0. The `triangle` and `gridgen`
binaries sit in the env's `bin` (next to `python`); find them with the template's `find_exe()`
and pass `exe_name` explicitly (P18).

| Route | flopy tool | Status here |
|---|---|---|
| quadtree refinement | `flopy.utils.gridgen.Gridgen` + `get_gridprops_disv()` | works: `add_refinement_features` -> `build()` -> `get_gridprops_disv()` (P19) |
| triangles | `flopy.utils.triangle.Triangle`: `add_polygon`, `add_region`, `build`, `get_vertices`, `get_cell2d` | works; `get_cell2d` is clockwise, centre = centroid; keep `maximum_area=None` with regions (P20) |
| Voronoi | `flopy.utils.voronoi.VoronoiGrid(tri).get_disv_gridprops()` | works; centre = generator |
| nested DIS grids | `flopy.utils.cvfdutil.gridlist_to_verts` + `get_disv_gridprops` | works at ratio 2 and 3 (hanging vertices correct); each grid needs `idomain`, parent 0 under the child |
| wells / rivers / zones -> cells | `flopy.utils.gridintersect.GridIntersect(mg).intersect(shape, geo_dataframe=False)` | works; points, lines (lengths), polygons (areas); pass `geo_dataframe` explicitly (P17); P6, P21 |
| fallback, no binary | template `quadtree_boxes` + `boxes_to_disv` (hand-built) | same answers (`--grid handmade`) |

## Choice notes with test results

- Local refinement around wells: Gridgen with nested square/circle **polygon** features at levels
  1-2-3 (`gridgen_quadtree`, `--mode refined`), not a single `point` feature (P19). Output is 2:1
  balanced (tested: max neighbour side ratio 2); XT3D on (P3, P4, P9).
- Refinement along a river: Gridgen `line` features (or a buffered polygon); RIV cells + lengths
  from `GridIntersect` (`cells_along_line`); conductance = C'·length; default
  `return_all_intersections=False` (P21).
- Nested / inset grid: `cvfdutil.gridlist_to_verts([parent, child])` -> `get_disv_gridprops`,
  tested at ratios 2 and 3. The child must be large enough: Thiem 5.5 % (ratio 2), 2.0 % (ratio 3)
  at r = 400 m in 80 m parent cells.
- Voronoi / triangular / irregular outline: `Triangle` (domain `add_polygon`, zone polygons +
  `add_region` areas, a node at each well via `nodes=`) -> `voronoi_disv` (preferred) or
  `triangle_disv` (`--mode voronoi`). Order: domain, holes, zones (VoronoiGrid relies on it);
  Voronoi keeps generator centres (P5).
- DISV or a telescoping DIS? One well, smooth problem: graded DIS (gwf-builder) is fine. Tested,
  same resolution (10 m at the well, 80 m far, 2 km domain): 1 well: quadtree 1246 (hand-built) /
  1378 (Gridgen) vs DIS 48x48 = 2304 cells; 5 wells: 3643 vs 97x90 = 8730 cells (aspect up to 8).
  Both within 1.4 % of Thiem. DISV wins with several wells, lines at an angle, or an irregular outline.
- Anisotropic / rotated K: NPF `xt3doptions=True` on every DISV grid with slanted faces (P4); IMS
  COMPLEX (P13).
- GWT on DISV: `ModflowGwtdisv` with the same vertices/cell2d; keep DSP XT3D (P10). GWE on DISV:
  `ModflowGwedisv`, same rule for CND `xt3d_off` (mf6io rule, not tested here).
- PRT on DISV: `ModflowPrtdisv` identical to the GWF grid; release cellid `(k, icell2d)` from
  `GridIntersect`/`intersect`; FMI `gwf.disv.grb` (P9, P16); verify with a uniform-flow
  travel-time test first.
- Layers: DISV `top` (ncpl), `botm` (nlay, ncpl); cellid `(k, icell2d)`; `intersect(x, y, z)` ->
  `(k, icell2d)` (P1).

## Pitfalls


## Silent: the run finishes normally and the answer is wrong

### P1 A DIS-style `(k, i, j)` cellid is silently truncated

On DISV the cellid is
`(k, icell2d)`. Tested (uniform twin, well at `(1, 7, 12)` meaning row 7, col 12):
flopy wrote `2 8` (layer 2, icell2d 7) and dropped the column. The run had Normal
termination and a 0 % budget. The head at the intended cell was +0.434 m off (max |Δh| 0.670 m).
Map `icell2d = i*ncol + j` yourself, or better, `modelgrid.intersect(x, y)`.

### P2 A coarse cell must list its neighbours' hanging (mid-edge) vertex

MF6 connects
cells that share an edge (two consecutive vertices). Tested: one 20 m cell next to two
10 m cells, corners only. Normal termination, 0 % budget. Heads changed by up to 0.101 m, and the Thiem
error went from 0.33 % to 4.40 %, which still passes a 5 % check. In the selftest case, the Thiem result
did not change at all (1.22 %). Only `check_disv.py`'s hanging-vertex test catches
it. With every hanging vertex missing, the refined island around the well was cut off:
MF6 crashed with `forrtl: error (72): floating overflow` and **no** ERROR REPORT.

### P3 Non-orthogonal grids bias heads without NPF XT3D (isotropic K)

"Non-orthogonal"
means the centre-to-centre line is not normal to the face. Examples are triangles with
centroid centres (38° here) and quadtree coarse/fine faces (18°). Tested, linear head field (exact answer,
CHD on all edge cells), max |error| XT3D off vs on: quadtree 0.0086 vs 1e-9 m; triangle 0.027 vs 0.0027 m;
Voronoi with generator centres 3e-10 vs 3e-10 m (orthogonal: no gain). Tilted gradient + well vs a 10 m DIS:
triangle max 0.051 / RMSE 0.016 m (off) vs 0.033 / 0.0071 m (on); the check fails the first.
Quadtree radial well: both within 1 % of a uniform 10 m DIS. h(100)−h(50) = 0.5534 (off),
0.5583 (on) and 0.5539 (DIS); XT3D is not a free gain there, but P4 and P9 still favour it.
`check_disv.py` WARNs when the angle is over 5° and XT3D is off.

### P4 Anisotropic K on a DISV grid needs XT3D

Tested with k = 10, k22 = 1, angle1 = 30°
and a linear field, max error off vs on: Voronoi 0.092 m (3 % of the 3 m range) vs 2e-10;
triangle 0.049 m vs (did not converge, P13 → COMPLEX: 0.0044); quadtree 0.0081 vs 2e-10.
On the axis-aligned uniform grid the heads were exact either way (1e-10), so heads alone
do not show missing cross terms. `check_disv.py` FAILs k22 ≠ k with XT3D off unless all faces are axis-aligned and angle1 = 0.

### P5 Keep the Voronoi generator as the CELL2D centre

MF6 uses (xc, yc) for connection
lengths and does not check them. Tested: replacing the generators with polygon centroids
made the grid 17.3° non-orthogonal, and the linear-field error went from 3e-10 to 0.0078 m (XT3D off).

### P6 A point on a shared edge or vertex goes to one cell without a warning

Tested on
the quadtree: (1000, 1005) on an edge and (1000, 1000), the corner of cells 585/596/607/618:
`GridIntersect.intersect(Point)` and `modelgrid.intersect` both gave 585, the lowest icell2d.
(Same on a Voronoi edge: 99 of 99/100; DIS: (4, 4).) `return_all_intersections=True` lists all
touching cells. A point **outside** the grid: GridIntersect returns an empty result (a well
would silently vanish if you loop over results), `modelgrid.intersect` raises ValueError. The
template's `cell_of_point` raises on empty. GridIntersect was 9x faster for 500 points
(0.14 vs 1.23 s) and agreed on all. Keep wells and release points off faces.

### P7 The well-cell head is the Thiem head at r_eq, and r_eq depends on the cell shape

Tested (`check_disv.py --thiem` prints it): square 0.199·√A (= 0.20·Δx, hand-built and Gridgen);
Voronoi hexagon 0.180-0.181·√A; triangle 0.244·√A (XT3D) / 0.256·√A (off). Using 0.20·√A for the triangle
shifts the well-bore head by |Q|/(2πT)·ln(1.22) = 0.095 m at Q = 300 m³/d, T = 100 m²/d.
Compare drawdown differences at r ≥ 5 cells, as in gwf-builder P7.

### P8 A CHD fixes the head at the cell centre, not at the domain edge

Triangle centroids
sit inside the domain; Voronoi generators on the outline sit on it. Evaluate boundary
heads at (xc, yc) (the template does). mf6io rule; the tests above rely on it.

### P9 PRT on DISV: check travel times on your grid

Uniform flow (v = 0.2 m/d, 25
particles over 699 m, one path through the well node), max travel-time error / max lateral drift:
quadtree XT3D off 1.83 % / 0.18 m, on 0.00 % / 0; triangle off 7.8 % / 10.6 m (template
Triangle-region grid: 7.4 % / 5.8 m), on 0.00 %; Voronoi from Triangle regions (template) 0.00 %
with or without XT3D, also plain Voronoi and paths exactly through generators.
**Voronoi graded with rings of `nodes` around a well: up to 46.8 %** (path along the ring
axis; 10.9 % 2 m off it), with or without XT3D, although the heads were exact (3e-10):
grade with `add_region` areas, not node rings. With GWF XT3D on, particles in CHD edge cells ended with
istatus 9 instead of 5 and on Voronoi crawled along the boundary (end t = 16549 vs 4425 d).
Read travel times at a line (interpolate `x` in the track CSV), not at termination.

### P10 GWT/GWE on DISV: never set DSP `xt3d_off`

XT3D is the DSP default. Tested
(Gaussian plume, flow at 45°, αL = 10, αT = 1 m, 700 d; spread added by DSP beyond a
no-DSP run vs 2αvt): XT3D on: L −1.9 / +2.6 / +3.1 %, T −5.5 / −15.0 / +1.3 %
(Voronoi / triangle / 20 m squares). `xt3d_off`: L −27 / −31 / −48 %, T **+193 / +138 / +431 %**,
and σL²/σT² = 2.5 / 2.9 / 0.98 instead of 10. Runtime cost of XT3D: 7.5 vs 5.1 s (Voronoi).
TVD numerical dispersion was larger than the physical transverse term at 20-30 m cells
(no-DSP runs spread σ² by +840 to +2650 m² vs 560 m² physical transverse): refine or report the grid Péclet number (gwt-builder).

### P18 `import flopy` appends its get-modflow folder to `os.environ["PATH"]`

(`flopy/mbase.py` line 38, `flopy.mbase.flopy_bin`). Tested: before the import
`shutil.which("triangle")` gave None (env bin not on this shell's PATH), after it a stale
binary in that folder, and Gridgen/Triangle's default `exe_name="gridgen"/"triangle"` use it
silently. It is appended, so the env's bin wins when it is on PATH. `find_exe()` searches PATH
without that folder, then the env's bin next to `sys.executable`; pass `exe_name` always.

### P19 Gridgen: refine with polygons, not one point; give `model_ws`

A single `point` feature
at level 3 refined only the cell holding the well: 652 cells, the 10 m well cell among 20-40 m
cells, r_eq 0.158·√A (off) / 0.125·√A (XT3D), Thiem error 4.05 % / 8.16 % (FAIL). Nested square
polygons at 400/160/60 m (levels 1/2/3): 1378 cells, r_eq 0.199·√A, Thiem 0.82 % / 1.15 %.
`model_ws` defaults to "." : the build wrote 28 files (shapefiles, .dfn, .dat) into the cwd.
Relative `model_ws` and `exe_name` worked. Gridgen cells are closed polygons (5 vertices
for a square): accepted by MF6 and `check_disv.py`.

### P20 Triangle: a global `maximum_area` overrides `add_region` areas

flopy passes
`-a<maximum_area>` when it is set and a bare `-a` (read region areas) only when it is None.
Tested (regions 40 and 8 m² around the well, global 800): 2142 cells, well triangle 193.6 m²,
Thiem 7.21 % (FAIL, XT3D off) / 1.30 %; with `maximum_area=None` and an area on every region
(including the far field): 6138 cells, well triangle 5.2 m², Thiem 1.53 % / 0.25 %. No warning.

### P21 `GridIntersect` line lengths: keep `return_all_intersections=False`

A river along
cell edges (x = 1040 m, 1600 m long) gave 48 cells / 1600 m by default and 95 cells / 3200 m
with `True` (each edge segment in both neighbours). Tested as RIV (C' = 0.5 m²/d per m):
inflow 663.5 → 871.4 m³/d (+31 %), well-cell head +0.45 m, Normal termination. Also check
`r.lengths.sum()` against the line length (diagonal river: 2408.32 = 2408.32 m).

### P22 XT3D + HFB on non-orthogonal faces leaks through the wall (from hfb-builder P9)

This conflicts with the XT3D advice of P3/P4 wherever an HFB wall lies on skewed faces. hfb-builder
mode disv (flopy Triangle mesh, wall on mesh edges at x = 500 m, 1D series setup in a 1000 × 100 m
channel, K 10 m/d, HYDCHR 2e-3 1/d, CHD at the exact 1D heads), re-run for this entry (MF6 6.8.1):

| NPF | wall flux vs (HL − HR)/(L/K + 1/HYDCHR) | max head error vs the exact 1D profile |
|---|---|---|
| XT3D off | +0.27 % (0.0167118 vs 0.0166667 m/d) | 0.023 m |
| XT3D on | **+4.64 %** (0.0174394 m/d) | **1.07 m** at the wall (45 of 1058 cells > 0.1 m) |

MF6 applies HFB to the two-point part of the conductance only; the XT3D cross terms carry flow past
the barrier on faces whose centre line is not normal to the face (6.7-23.4° here). Without a wall
XT3D is exact on this mesh, and on orthogonal faces (DIS) XT3D + HFB is exact. Rule: with HFB walls
on non-orthogonal faces turn XT3D off (accept the small P3 error, 0.023 m here) or build the cells
next to the wall orthogonal; with anisotropic K (P4 needs XT3D) make the wall faces orthogonal.
`check_hfb.py` FAILs XT3D with a barrier face skewed > 1°; check_disv WARNs "XT3D off" on such a
mesh, which is the intended setting here: justify it in the report.

### P23 GNC is an alternative to XT3D at coarse-fine faces on DISV too (from disu-builder)

Ghost-node correction is not DISU-only. disu-builder, same Gridgen quadtree as DISV
(`get_gridprops_gnc6()`, whose default dis_type is "disv": (layer, icell2d) cellids), linear head
field: max error 0.0185 m without GNC, 3.6e-15 m with GNC (XT3D: 3.6e-15 m). Re-run for this
entry on a DISV Gridgen quadtree (disu template Q_* constants, 1378 cells, 216 ghost nodes, CHD on
the edge cells at h = 50 + 0.01 x + 0.005 y): 0.0924 m without GNC, 1.6e-12 m with
`ModflowGwfgnc(gwf, **g.get_gridprops_gnc6())`. For a nested or hand-built DISV grid build the ghost
nodes with `flopy.utils.gnc` (`get_gnc`, `get_gridprops_gnc6(..., dis_type="disv")`). GNC fixes the
coarse-fine offset only: it does not help triangles or anisotropic K (P3, P4: XT3D), and GNC and
XT3D cannot be combined in one model (MF6 stops, disu-builder P18; implicit GNC also needs
BICGSTAB, explicit GNC runs with CG). With isotropic K on a quadtree it is the lighter alternative,
and it keeps HFB walls exact where XT3D would leak (P22).

## Loud: MF6 or Python stops with an error

### P11 Counter-clockwise vertices

(even one cell): "Calculated CELL2D area less than
zero for cell 13 ... Negative areas often mean vertices are not listed in clockwise order."
A closed polygon (first vertex repeated) is accepted, with identical heads.

### P12 1-based numbers passed to flopy

Vertex ids + 1: the same "area less than zero"
error (tested on structured, quadtree, triangle and Voronoi grids), so the message points
at the order, not the numbering. icell2d starting at 1: "ICELL2D input sequence violation".

### P13 XT3D + anisotropy on triangles needs IMS COMPLEX

MODERATE + BICGSTAB: "Simulation
convergence failure" (also with outer 200 / inner 2000 iterations and with XT3D RHS);
COMPLEX converged. The template uses COMPLEX + BICGSTAB (XT3D is non-symmetric).

### P14 A 2-tuple that is not `(k, icell2d)`

`(2, 2)` in a 1-layer grid → "cellid (3,3)
but this cellid is invalid for model with shape (1,25)".

### P15 Python helpers that assume DIS

Tested before mf6_read gained DISV support: `tools/mf6_read.py` `value_at` → IndexError,
`icell` → TypeError on a `.disv.grb`. **mf6_read now handles DISV** (`value_at`, `series_at`,
`time_to_reach`, `drawdown_at`, `icell`, `cellid` → `(layer, icell2d)`); its DISV interpolation is
taken from `tools_disv.interp`, and `tools/test_mf6_read.py` checks that both give the same values,
icell and cellid. Use mf6_read. `check_gwf.py` still reads only `gwf.dis.grb`; `check_all.py` runs
`check_disv.py` on DISV grids instead. Heads are `(nlay, 1, ncpl)`. `VertexGrid(vertices=,
cell2d=, nlay=1)` without `ncpl` (or top/botm) has `ncpl=None`, so `intersect` raises TypeError.
numpy 2.5 rejects `np.cross` on 2-vectors.

### P16 PRT on DISV

a release point outside its icell2d → "release point (x=101.0,
y=503.0) is not in cell 1". FMI GWFGRID must be `gwf.disv.grb` (else "Could not find file
../gwf/gwf.dis.grb"). `ModflowPrtdisv` must repeat the GWF grid (prt-builder P6).

### P17 GridIntersect: pass `geo_dataframe` explicitly

shapely, pyshp and geopandas are all
present, so every route above imports and runs (tested: `Gridgen.build()` 0.5 s, the same
1378-cell grid as before). `GridIntersect.intersect()` with no `geo_dataframe` argument emits a
DeprecationWarning: "In the future this function will return a GeoDataFrame by default". The
return type will change under you: a recarray (`r.cellids`, `r.lengths`) today, a GeoDataFrame
(`r["cellids"]`, `r["lengths"]`) later. Both were tested and give the same answers (river: 48 cells,
1600 m; point: icell2d 698). The template uses `geo_dataframe=False` (recarray);
`geo_dataframe=True` is fine when you want the geometry column. `ModflowGwtssm(sources=[])`
raises IndexError in flopy 3.11: give CHD a CONCENTRATION aux and list it, or omit `sources`.

## Note

Always call `run_simulation(silent=True, report=True)`. P2's crash appears only in the buffer.

## Check commands

`check_all.py WS` runs `check_disv.py` on every DISV flow model (it replaces check_gwf.py there).
Direct calls, with the analytical options:
```bash
python scripts/check_disv.py WS --ref WS/ref --ref-tol 1e-6                     # DIS twin
python scripts/check_disv.py WS --thiem -500 100 50 100 200 400 --xt3d on       # Q T r1 r...
python scripts/check_disv.py WS --ref WS/ref --exclude-r 50 --thiem -300 100 50 100 200
python scripts/selftest.py --exe ./.bin/mf6                                     # whole skill, ~40 s
```
The geometry checks (clockwise, hanging vertices, centre inside, MF6 connections vs shared edges)
run even when MF6 failed. For a model with no analytical twin, build a fine DIS twin in `WS/ref`
(the template's `build_voronoi_ref`) and use `--ref`.

## Reading results: mf6_read and tools_disv.py

`skills_v2/tools/mf6_read.py` handles DISV: `value_at`, `series_at`, `time_to_reach`,
`drawdown_at` (piecewise-linear on the Delaunay triangulation of the wet cell centres; exact at
centres), `icell` (1-based node) and `cellid` (0-based `(layer, icell2d)`). Use it.
`tools_disv.py` in this folder is kept: `check_disv.py` and `scripts/selftest.py` import it, and
mf6_read's DISV interpolation was merged from it (`tools/test_mf6_read.py` checks they agree).
