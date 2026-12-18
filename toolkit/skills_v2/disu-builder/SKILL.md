---
name: disu-builder
description: Build, run and check MODFLOW 6 models on DISU (fully unstructured) grids in FloPy, with ghost-node correction (GNC) — refinement that differs by layer (Gridgen per-layer quadtree), pinched-out layers, nested/quadtree grids with GNC, a DIS model converted to DISU, hand-built connection lists (IAC/JA/IHC/CL12/HWVA/ANGLDEGX). Use when the user asks for DISU, GNC, or a grid DIS/DISV cannot hold; the physics still follows gwf-builder, and same-in-every-layer refinement belongs to disv-builder.
---

# DISU builder

Start from `reference/disu_template.py` (MF6 6.8.1, flopy 3.11; modes dis2disu = DIS twin, quadtree =
Gridgen + GNC + well (`--grid nested`: cvfdutil parent/child), layered = refinement by layer, pinchout;
each passes `scripts/check_disu.py`). Read gwf-builder for the flow physics. Evidence, the route table
and the GNC comparison: `details.md`. **Units:** m and days. A DISU cellid is `(node,)`, 0-based in
flopy; files and MF6 messages are 1-based. Gridgen: the env's `bin`, found by `find_exe()`.

## 1. Choose

| The user says | Implement as | Pitfalls |
|---|---|---|
| "refine only the pumped aquifer", refinement that differs by layer | Gridgen `add_refinement_features(..., layers=[k])` -> `get_gridprops_disu6()` + `get_gridprops_gnc6(dis_type="disu")` (`--mode layered`); layers in contact within ~1 level | P5, P17, P4 |
| same refinement in every layer | DISV (disv-builder); GNC also works on DISV | P4 |
| "pinched-out layer", "layer missing in part of the area" | DIS/DISV IDOMAIN −1 (identical heads, tested); on DISU drop the cells and connect above to below: `disv_to_disu(active=...)` (`--mode pinchout`) | P2, P16 |
| "convert my DIS model to DISU", DISU asked for | `get_disu_kwargs(..., return_vertices=True)` (`--mode dis2disu`); compare with the DIS twin | P12, P10 |
| "quadtree / nested grid around a well", "ghost node correction" | Gridgen (`--mode quadtree`) or `cvfdutil` nested -> `disv_to_disu` + `flopy.utils.gnc.get_gnc` (`--grid nested`); GNC implicit + BICGSTAB | P3, P4, P18 |
| "XT3D" or anisotropic K on DISU | NPF `xt3doptions=True`, ANGLDEGX required, no GNC | P8, P13, P18 |
| hand-built DISU / custom connections | template `disv_to_disu()`; run check_disu before trusting it | P1, P6, P7, P8, P15, P19, P20 |
| "concentration" on DISU | `ModflowGwtdisu` with the same arrays incl. ANGLDEGX; then gwt-builder | P13 |
| "pathlines / travel time" on DISU | not possible: build the grid as DISV (prt-builder) | P21 |
| heads/values at (x, y, z), cellid of a well | `mf6_read` (`value_at(..., z=)`, `cellid(..., z=)` → `(node,)`) or `tools_disu.py` | P9, P10, P11 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0)

- **P1 Silent. HWVA is the face width for IHC=1 and the horizontal AREA for IHC=0.** Vertical HWVA = width 50 m: max |dh| 0.379 m, normal run (details.md P1).
- **P2 Silent. A removed (pinched-out) cell needs a direct connection above-below.** Without it: max |dh| 0.464 m; with it = DIS IDOMAIN −1 (0 m) (details.md P2).
- **P3 Silent. MF6 does not check GNC weights or the n/m order.** Σα = 1.0: linear-field error 0.053 m (correct 4e-15), Thiem still 1.17 %; n/m swapped 0.053 m (details.md P3).
- **P4 Silent. Coarse-fine faces without GNC or XT3D bias heads.** Linear field 0.0185 m (quadtree) / 0.0246 m (nested) vs ~1e-10; Thiem 0.82 / 0.34 (GNC) / 1.15 % (XT3D) (details.md P4).
- **P5 Silent. Refinement that differs by layer: keep layers in contact within ~1 level.** 10 m under 80 m: 0.034 m vs a 10 m DIS (GNC no help, XT3D 0.0088); 10 m under 20 m: 0.0024 m (details.md P5).
- **P6 Silent. AREA is per node and feeds RCH/EVT/STO.** AREA = 1: max |dh| 0.350 m, normal run (details.md P6).
- **P7 Silent. CL12 = node centre to the shared face; vertical CL12 is ignored.** Horizontal CL12 × 2: 0.510 m; vertical × 1e-6 to × 10: 0.0 m (TOP/BOT decide) (details.md P7).
- **P8 Silent. ANGLDEGX = outward normal from +x, counter-clockwise (0 E, 90 N).** 90/270 swapped: heads identical, qy sign flipped; with XT3D convergence failure (details.md P8).
- **P9 Silent. IDOMAIN 0 keeps user node numbers; the grb holds the reduced connections.** Heads (1, 1, 945) with 1e30; NJA 5769 → 5756: index FLOW-JA-FACE with the grb IA/JA (details.md P9).
- **P10 Silent. A 2-tuple cellid on DISU is cut to its first number.** `(2, 159)` was written as node 3: max |dh| 1.953 m; use `(node,)` (details.md P10).
- **P11 Silent. Readers that assume layers: old mf6_read `cellid(layer=k)` gave a wrong 2-tuple on DISU.** `(2, 159)`; fixed: now `(node,)` with z=/nodelay=, else ValueError (details.md P11).
- **P12 Loud. Give VERTICES and CELL2D.** Without them MF6 runs, but grb modelgrid is None: no plot (AssertionError), no intersect, no lookups (details.md P12).
- **P13 Loud. ANGLDEGX is required for XT3D, specific discharge and GWT/GWE dispersion.** "ANGLDEGX not provided ... required for calculation of specific discharge" (details.md P13).
- **P14 Loud. HWVA must be symmetric.** "HWVA. Array is not symmetric in positions: 18 and 122"; keep Gridgen `repair_asymmetry=True` (details.md P14).
- **P15 Loud. JA: own node first, then neighbours ascending, and symmetric.** "must have its first connection be itself" (also 1-based JA), "Entries not sorted for row" (details.md P15).
- **P16 Loud. DISU has no IDOMAIN −1.** "Invalid idomain value -1 specified for node 468"; connect through yourself (P2) (details.md P16).
- **P17 Loud. Gridgen `get_gridprops_gnc6()` defaults to dis_type="disv".** `(0, node)` cellids: ModflowGwfgnc raises MFDataException; pass `dis_type="disu"` (details.md P17).
- **P18 Loud. GNC + XT3D is rejected; implicit GNC needs BICGSTAB.** "XT3D option cannot be used with the GNC Package"; CG: "ASYMMETRIC COEFFICIENT MATRIX" (details.md P18).
- **P19 Loud. TOP/BOT are per node, and a lower node's top may not be above its upper node.** Scalar top: "Top elevation ... for cell 316 is above bottom elevation ... cell 1" (details.md P19).
- **P20 Loud. IHC=1 on a vertical connection crashes MF6.** "forrtl: error (65): floating invalid", no ERROR REPORT; check_disu names the pairs (details.md P20).
- **P21 Loud. PRT has no DISU.** No `ModflowPrtdisu`; DISU6 in a PRT name file: "Programming error in memory manager ... NCELLDIM" (details.md P21).

## 3. Workflow

1. **Restate** as in gwf-builder, plus the grid: route (get_disu_kwargs / Gridgen per layer / nested /
   `disv_to_disu`), cell size at each feature and far field per layer, nodes per layer, pinched cells,
   GNC (implicit/explicit/none) or XT3D and why.
2. **Build the grid first and look at it** (VERTICES/CELL2D always, P12). Keep the node map of the
   builder (`node[k, icell]`) for cellids; wells at node centres; `node_of_point(kw, x, y, z)`.
3. **Copy the template** (`--mode quadtree|layered|pinchout|dis2disu`) and keep the PITFALL
   comments that apply. Always `run_simulation(silent=True, report=True)`.
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs `check_disu.py`; direct call
   `python skills_v2/disu-builder/scripts/check_disu.py WS`). Options: `--ref REFWS [--ref-tol M]
   [--exclude-r R]` (DIS/DISV/DISU twin; no analytical answer → build a fine DIS twin in `WS/ref`),
   `--thiem Q T R1 R2 ...` (r1 ≥ 4 cells), `--gnc on|off`, `--xt3d on|off`. The connectivity and
   geometry checks run even when MF6 failed. Selftest: `python skills_v2/disu-builder/scripts/selftest.py
   --exe ./.bin/mf6` (~2 min). A FAIL is a finding to fix or report; justify every WARN.
5. **Read results with `skills_v2/tools/mf6_read.py`** (DISU branch; `tools_disu.py` wraps it): `value_at`,
   `series_at`, `drawdown_at` with `z=` (elevation slice), `nodes=` or `layer=` + `nodelay=`;
   `cellid` → `(node,)`, `icell` 1-based; `budget_term` on the cbc (P11).
6. **Report** as gwf-builder, plus nodes per layer, cell size at the answer location, GNC/XT3D, the
   DIS-twin or Thiem error, and for wells r_eq = 0.20·Δx of the square well cell.

## 4. Hand-offs

- Flow physics → gwf-builder; same-in-every-layer refinement, Voronoi/triangles, GridIntersect →
  disv-builder; transport on DISU → gwt-builder (`ModflowGwtdisu`, ANGLDEGX, P13; check_gwt on DISU not tested).
- Particles: DISV only (P21) → prt-builder. LGR / GWF-GWF exchanges: not covered here.
