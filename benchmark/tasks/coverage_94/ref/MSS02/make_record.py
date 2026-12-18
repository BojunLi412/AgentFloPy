"""MSS02: the one source of the task text, the record and the key entry.  python make_record.py"""
import sys, json
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, answer_paragraph, write_record, write_key

TID = "MSS02"
KEYS = ["seepage_gpm_per_100ft", "uplift_head_p1_ft", "uplift_force_kip_per_ft"]
TOL = {"seepage_gpm_per_100ft": ["rel", 0.03], "uplift_head_p1_ft": ["abs", 0.3], "uplift_force_kip_per_ft": ["rel", 0.025]}

TEXT = """Our utility owns Harlan Mill Dam, a concrete gravity weir. The state dam-safety office has asked for an updated underseepage analysis of the spillway section, and I would like you to do it with a steady-state MODFLOW 6 model of the cross-section.

The section, with stations x in feet along the river (increasing downstream) and elevations in feet:
- The river bed and the base of the dam are at El. 500. The base slab is impervious and runs from the heel at x = 200 to the toe at x = 260. Model the foundation from x = 0 to x = 460 and from El. 500 down to the rock surface at El. 420. The rock and the two ends of the section pass no water.
- El. 500 to 475: silty sand in horizontal beds, hydraulic conductivity 2 x 10^-3 cm/s horizontally and 5 x 10^-4 cm/s vertically.
- El. 475 to 420: delta sand with foreset bedding that dips 25 degrees below the horizontal toward downstream. Its hydraulic conductivity is 1 x 10^-2 cm/s along the bedding (down the dip and along the strike, which runs across the valley) and 5 x 10^-4 cm/s perpendicular to the bedding.
- A steel sheet-pile cutoff stands at the heel (x = 200) and reaches from the base of the dam down to El. 480. It is not watertight: treat it as a barrier 0.5 in thick with a hydraulic conductivity of 2 x 10^-6 cm/s.
- Design pool: headwater at El. 532 on the river bed upstream of the heel, tailwater at El. 506 on the river bed downstream of the toe.

Use square cells of 0.5 ft by 0.5 ft in the plane of the section (920 columns, 160 layers, one row), and apply the headwater and tailwater levels as fixed heads in the top cells of the river bed (columns 1 to 400 and columns 521 to 920). The dam-safety office expects the water balance of the model to close within 0.1 % (inflow through the upstream bed against outflow through the downstream bed).

Please report:
- `seepage_gpm_per_100ft`: the seepage under the dam in US gallons per minute per 100 ft of dam length;
- `uplift_head_p1_ft`: the piezometric level (an elevation in feet) at piezometer P1 under the base slab, 5.25 ft downstream of the sheet pile: the head in the top cell at x = 205.25 (column 411);
- `uplift_force_kip_per_ft`: the uplift force on the base slab per foot of dam length, in kips (1 kip = 1,000 lbf), taken as the sum over the 120 top cells under the slab of (head - 500 ft) x 0.5 ft x 62.4 lbf/ft3.

""" + answer_paragraph([
    ("seepage_gpm_per_100ft", "US gal/min per 100 ft of dam"),
    ("uplift_head_p1_ft", "elevation in ft"),
    ("uplift_force_kip_per_ft", "kip per ft of dam")])

TRAPS = [
    ("unit_conversion",
     "Conductivities in cm/s, lengths in feet, the pile thickness in inches, the seepage wanted in gpm per 100 ft and "
     "the uplift in kips: K x 2834.65 gives ft/d, the pile is 0.5/12 ft thick, ft3/d x 7.48052/1440 gives gpm. With "
     "the thickness left as 0.5 (ft) the pile is 12 times too tight: seepage -10 %, head at P1 -4.5 ft, uplift -15 %."),
    ("package_geometry",
     "The sheet pile is an HFB on the face between columns 400 and 401 in the 40 half-foot layers from El. 500 to "
     "El. 480, and its HYDCHR is conductivity divided by thickness (0.136 per day), not the conductivity. Entering K "
     "(0.00567) gives seepage -11 %, P1 -4.9 ft, uplift -16 %; a barrier in only 20 layers gives +3.9 %, +1.0 ft, +4.4 %."),
    ("mf6_behavior",
     "A dipping (rotated) conductivity tensor takes effect in MF6 only with the XT3D option; ANGLE2 also needs ANGLE1 "
     "and ANGLE3. Without XT3D the run ends normally, but horizontal flow uses K11 unrotated (or, if K22 is given, a "
     "directional 'effective' K), vertical flow uses an effective K and there are no cross terms: the seepage is "
     "46 % too high (or 5.6 % too low with K22 given), and the result does not depend on the dip direction at all."),
    ("solver_convergence",
     "The text asks for a water balance within 0.1 %. With XT3D the matrix is asymmetric (CG is refused, BICGSTAB is "
     "needed) and the 147,200 cells need many iterations. The IMS preset COMPLEX (head closure 0.1 ft) ends with "
     "normal termination after a few iterations with a balance error of 5 % and a seepage 109 % too high; the "
     "MODERATE preset leaves a 2 % balance error."),
]


def main():
    ans = json.loads((REF / TID / "answer.json").read_text())
    ver = json.loads((REF / TID / "verify.json").read_text())
    rec = {
        "id": TID, "tier": "M", "split": "test",
        "application": ["dam_seepage"],
        "models": ["GWF"], "couplings": ["none"],
        "packages": ["NPF", "HFB", "CHD"],
        "grid": ["DIS", "multilayer"],
        "category": ["steady_flow"],
        "output": ["head", "flux_or_budget"],
        "features": ["anisotropic", "heterogeneous", "mixed_units"],
        "trap_types": [t for t, _ in TRAPS], "traps": [s for _, s in TRAPS],
        "text": TEXT, "keys": KEYS, "tol": TOL,
        "why_unambiguous": (
            "Geometry, grid (0.5 ft cells, 920 x 160), both conductivity tensors (including the dip, its direction and "
            "the strike direction), the pile (position, toe level, conductivity and thickness), the boundary cells and "
            "levels, and the closed ends and base are prescribed; steady state, fully saturated. Each key is defined "
            "as a formula on named cells (P1 = top cell of column 411; uplift = sum over the 120 top cells under the "
            "slab with 62.4 lbf/ft3). An independent finite-element solution of the same boundary-value problem with "
            "the river levels on the bed surface agrees within 1.1 % (seepage), 0.02 ft (P1) and 0.5 % (uplift). "
            "Choices the text leaves open (river level through the half-cell resistance instead of a fixed head in "
            "the cell, a 100 ft wide row, K22 given or not, any solver setting that meets the stated 0.1 % balance) "
            "stay below half the tolerance; "
            "the direction of the dip moves no key by more than 0.3 tol, so its sign convention is not a pitfall here."),
    }
    write_record(rec)
    fem, rf, oc = ver["independent_fem"], ver["refinement"], ver["open_choices"]
    f = fem["fem_node_spacing_0.25ft"]
    verification = (
        "Reference: DIS 160 layers x 1 row x 920 columns (0.5 ft), feet and days, NPF with ANGLE1 = 0, ANGLE2 = -25 "
        "(lower unit), ANGLE3 = 0 and XT3D, HFB in layers 1-40 between columns 400 and 401 with HYDCHR = "
        "0.13606 per day, CHD in the top cells of the bed; tight closure; budget discrepancy 0.00 %. "
        f"Answers: seepage {ans[KEYS[0]]:.3f} gpm per 100 ft, P1 {ans[KEYS[1]]:.3f} ft, uplift {ans[KEYS[2]]:.3f} kip/ft. "
        "State: heads between tailwater and headwater everywhere (no overshoot), inflow = outflow = 59.529 ft3/d per ft, "
        "of which 14.63 through the pile and 44.90 below it; head drop across the pile at the base 10.1 ft. "
        "Independent check of all three keys: finite-element solution written in Python (fem_check.py: bilinear "
        "squares, full tensor, leaky interface with doubled nodes for the pile, river levels on the bed surface): "
        f"node spacing 0.25 ft {f[KEYS[0]]['value']:.3f} / {f[KEYS[1]]['value']:.3f} / {f[KEYS[2]]['value']:.3f} "
        f"({f[KEYS[0]]['diff_over_tol']:.2f} / {f[KEYS[1]]['diff_over_tol']:.2f} / {f[KEYS[2]]['diff_over_tol']:.2f} tol; "
        "1.0 and 0.5 ft spacing within 0.2 % of that). "
        "Analytical limit: evidence/xt3d_rotation_patch.py (plane head field in a rotated medium: XT3D reproduces "
        "the exact Darcy flux; without XT3D the flux is wrong and the same for +20 and -20 degrees). "
        "Balance: inflow through the upstream bed equals outflow through the downstream bed to 6 digits. "
        "Grid refinement of the MF6 model (the 0.5 ft grid is prescribed): " +
        "; ".join(f"{k.replace('cells_', '')} cells {d[KEYS[0]]['value']:.3f} / {d[KEYS[1]]['value']:.3f} / "
                  f"{d[KEYS[2]]['value']:.3f} ({d['max_diff_over_tol']:.2f} tol)" for k, d in rf.items()) + ". "
        "Open choices: " + "; ".join(f"{k} {d['max_diff_over_tol']:.2f} tol" for k, d in oc.items()) + ". "
        "Solver settings: " + "; ".join(
            f"{k}: " + (f"{d['max_diff_over_tol']:.2f} tol, balance error {d['budget_pct']} %" if "max_diff_over_tol" in d
                        else d["ends"]) for k, d in ver["solver_settings"].items()) + ". "
        "Traps (traps/): pile thickness in inches taken as feet 15 tol; HYDCHR = K 16 tol; no XT3D 15 tol on the "
        "seepage (1.9 tol if K22 is also given); COMPLEX preset 36 tol; dip direction reversed with XT3D 0.26 tol "
        "(not a trap). "
        "Design note: the pile ends inside the upper unit on purpose, because HFB next to cells with a rotated tensor "
        "is not accurate under XT3D (evidence/hfb_xt3d_findings.txt).")
    write_key(TID, {"answer": {k: ans[k] for k in KEYS}, "verification": verification, "runtime_s": 25})
    print("record and key entry written;", len(TEXT.split()), "words")


if __name__ == "__main__":
    main()
