---
name: disv-builder
description: Build, run and check MODFLOW 6 models on DISV (vertex / unstructured-in-plane) grids in FloPy — local refinement around wells or rivers (quadtree, nested grids), triangular and Voronoi grids, irregular domain outlines, XT3D, and GWT/GWE/PRT on DISV. Use when the user asks for local refinement, an unstructured/Voronoi/triangular grid, or a DISV model; the physics (heads, wells, boundaries) still follows gwf-builder, and transport/particles follow gwt-/prt-builder.
---

# DISV builder

Start from `reference/disv_template.py` (MF6 6.8.1, flopy 3.11; modes uniform = DIS twin, refined =
Gridgen quadtree + well, voronoi = Voronoi/triangle + well; each passes `scripts/check_disv.py`).
Read gwf-builder for the flow physics. Evidence, the grid-generator route table and test results:
`details.md`. **Units:** m and days. flopy takes 0-based `icell2d`/vertex ids; files and MF6 messages
are 1-based. Gridgen and Triangle binaries: the env's `bin`, found by the template's `find_exe()` (P18).

## 1. Choose

| The user says | Implement as | Pitfalls |
|---|---|---|
| "refine around the well(s)", "local grid refinement" | Gridgen nested **polygon** features, levels 1-2-3 (`--mode refined`); XT3D on, or GNC (isotropic K) | P19, P3, P4, P9, P23 |
| "refine along a river / canal / line" | Gridgen `line` features; RIV cells + lengths from `GridIntersect`; conductance = C'·length | P21 |
| "nested grid", "inset / child grid" | `cvfdutil.gridlist_to_verts([parent, child])` -> `get_disv_gridprops`; child large enough | details: nested |
| "unstructured", "Voronoi", "triangular mesh", "irregular outline" | `Triangle` (domain, holes, zones with `add_region` areas, a node at each well) -> `voronoi_disv` (preferred) or `triangle_disv` (`--mode voronoi`) | P5, P20 |
| one well, smooth problem | graded DIS (gwf-builder) is fine; DISV wins with several wells, slanted lines, irregular outlines | details: DISV vs DIS |
| "anisotropic K", "K rotated", k22 != k | NPF `xt3doptions=True`; IMS COMPLEX | P4, P13 |
| "concentration / plume" on DISV | `ModflowGwtdisv` same grid; DSP XT3D on (never `xt3d_off`); then gwt-builder | P10 |
| "heat" on DISV | `ModflowGwedisv`, same rule for CND `xt3d_off` (mf6io rule, untested) | P10 |
| "pathlines / travel time" on DISV | `ModflowPrtdisv` identical grid; release `(k, icell2d)`; FMI `gwf.disv.grb` | P9, P16 |
| wells, rivers, zones -> cells | `GridIntersect(mg).intersect(shape, geo_dataframe=False)` or `modelgrid.intersect(x, y, z)` -> `(k, icell2d)` | P1, P6, P17, P21 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule)

- **P1 Silent. A DIS-style `(k, i, j)` cellid is silently truncated.** `(1, 7, 12)` was written as layer 2, icell2d 7: head +0.434 m off; use `(k, icell2d)` from `intersect` (details.md P1).
- **P2 Silent. A coarse cell must list its neighbours' hanging (mid-edge) vertex.** Missing one: heads up to 0.101 m off, Thiem 0.33 → 4.40 %; only check_disv's hanging-vertex test sees it (details.md P2).
- **P3 Silent. Non-orthogonal grids bias heads without NPF XT3D (isotropic K).** Triangle linear-field error 0.027 vs 0.0027 m with XT3D; check WARNs above 5° with XT3D off (details.md P3).
- **P4 Silent. Anisotropic K on a DISV grid needs XT3D.** Voronoi error 0.092 m (3 % of range) vs 2e-10; check FAILs k22 ≠ k with XT3D off (details.md P4).
- **P5 Silent. Keep the Voronoi generator as the CELL2D centre.** Centroids instead: 17.3° non-orthogonal, error 3e-10 → 0.0078 m (details.md P5).
- **P6 Silent. A point on a shared edge or vertex goes to one cell without a warning.** Lowest icell2d wins; a point outside the grid returns empty from GridIntersect; keep wells off faces (details.md P6).
- **P7 Silent. The well-cell head is the Thiem head at r_eq, which depends on the cell shape.** Square 0.199·√A, hexagon 0.18·√A, triangle 0.244–0.256·√A; wrong r_eq: 0.095 m (details.md P7).
- **P8 Silent. A CHD fixes the head at the cell centre, not the domain edge.** Evaluate boundary heads at (xc, yc) (mf6io rule; details.md P8).
- **P9 Silent. PRT on DISV: check travel times on your grid.** Triangle without XT3D 7.8 %; Voronoi graded with node rings up to 46.8 % with exact heads (details.md P9).
- **P10 Silent. GWT/GWE on DISV: never set DSP `xt3d_off`.** Transverse spread +138 to +431 %, longitudinal −27 to −48 % (details.md P10).
- **P18 Silent. `import flopy` appends its get-modflow folder to PATH.** A stale `triangle`/`gridgen` there is used silently; always pass `exe_name` from `find_exe()` (details.md P18).
- **P19 Silent. Gridgen: refine with polygons, not one point; give `model_ws`.** Point feature: Thiem 4.05 / 8.16 % (FAIL); nested polygons 0.82 / 1.15 %; default ws litters the cwd (details.md P19).
- **P20 Silent. Triangle: a global `maximum_area` overrides `add_region` areas.** Well triangle 193.6 vs 5.2 m², Thiem 7.21 % vs 1.53 % (details.md P20).
- **P21 Silent. `GridIntersect` line lengths: keep `return_all_intersections=False`.** True: river on cell edges doubled to 3200 m, RIV inflow +31 % (details.md P21).
- **P22 Silent. XT3D + HFB on non-orthogonal faces leaks through the wall (from hfb-builder P9).** Triangles: wall flux +4.64 %, head error 1.07 m; XT3D off +0.27 %, 0.023 m: turn XT3D off (or make the wall faces orthogonal) where HFB walls cross skewed faces (details.md P22).
- **P23 Silent. GNC is an alternative to XT3D at coarse-fine faces on DISV too (from disu-builder).** Same quadtree, linear field 0.0185 m without GNC, 3.6e-15 m with it; Gridgen `get_gridprops_gnc6()` / `flopy.utils.gnc` (details.md P23).
- **P11 Loud. Counter-clockwise vertices.** "Calculated CELL2D area less than zero" (details.md P11).
- **P12 Loud. 1-based numbers passed to flopy.** Vertex ids + 1 give the same "area less than zero" error; icell2d from 1 "ICELL2D input sequence violation" (details.md P12).
- **P13 Loud. XT3D + anisotropy on triangles needs IMS COMPLEX.** MODERATE + BICGSTAB: convergence failure (details.md P13).
- **P14 Loud. A 2-tuple that is not `(k, icell2d)`.** "cellid ... is invalid for model with shape" (details.md P14).
- **P15 Loud. Python helpers that assume DIS.** mf6_read now handles DISV (value_at, series_at, time_to_reach, drawdown_at, icell, cellid); check_gwf.py reads only `gwf.dis.grb`; `VertexGrid` without ncpl breaks `intersect` (details.md P15).
- **P16 Loud. PRT on DISV.** Release point outside its icell2d, or FMI pointing to `gwf.dis.grb`, stops MF6 (details.md P16).
- **P17 Loud. GridIntersect: pass `geo_dataframe` explicitly.** Omitted: DeprecationWarning, return type will change; `ModflowGwtssm(sources=[])` raises IndexError (details.md P17).

## 3. Workflow

1. **Restate** as in gwf-builder, plus the grid: generator (Gridgen / Triangle / Voronoi / nested /
   hand-built), cell size at each feature and far field, number of cells, XT3D on/off and why,
   how boundary cells are selected.
2. **Build the grid first and look at it.** Count cells (≤ ~10k for PRT or GWT). Put wells at cell
   centres. Find cellids with `GridIntersect` (`geo_dataframe=False`) or `modelgrid.intersect`;
   check sums of lengths/areas.
3. **Copy the template** (`--mode refined` quadtree, `--mode voronoi` unstructured, `--mode uniform`
   DIS twin) and keep the PITFALL comments that apply. Always `run_simulation(silent=True, report=True)`.
4. **Check:** `python skills_v2/tools/check_all.py WS` runs `check_disv.py` on DISV flow models
   (geometry checks run even when MF6 failed). Options:
   `--pass "disv:--ref REFWS [--ref-tol M] [--exclude-r R]"` (DIS/DISV twin; no analytical answer →
   build a fine DIS twin in `WS/ref`), `--pass "disv:--thiem Q T R1 R2 ..."`, `--pass disv:--xt3d on|off`.
   Selftest: `python skills_v2/disv-builder/scripts/selftest.py --exe ./.bin/mf6` (~40 s).
   A FAIL is a finding to report or fix; justify every WARN.
5. **Read results with `skills_v2/tools/mf6_read.py`, which handles DISV:** `value_at`, `series_at`,
   `time_to_reach`, `drawdown_at` (pass `gwf.disv.grb`), `icell` (1-based node, PRT), `cellid` →
   `(layer, icell2d)`. `tools_disv.py` stays: check_disv.py imports it and mf6_read's DISV
   interpolation comes from it.
6. **Report** as gwf-builder, plus cell size at the answer location, XT3D, and for wells the r_eq
   of that cell shape (P7).

## 4. Hand-offs

- Flow physics → gwf-builder; transport → gwt-builder; heat → gwe-builder; particles →
  prt-builder. Keep the DISV grid and the P9/P10 rules (check_prt.py and check_gwe.py read DIS only).
- Fully unstructured 3D (DISU) and GWF-GWF exchanges / LGR: not covered or tested here.
