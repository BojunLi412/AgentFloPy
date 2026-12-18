I need the position of the seawater wedge in a confined coastal aquifer, as a vertical cross-section 1 m wide in MODFLOW 6 (GWF + GWT with density coupling). The aquifer lies between -5 m and -45 m (sea level = 0 m), beneath an impermeable clay, and extends from an inland boundary at x = 0 to the coast at x = 300 m, where its vertical face is in direct contact with the sea (sea level 0.0 m, seawater 35 g/L TDS, density 1025 kg/m3; density varies linearly with TDS from 1000 kg/m3 for fresh water). Intrinsic permeability is 3.0e-11 m2 horizontally and 6.0e-12 m2 vertically (use fresh water at 20 C: 1000 kg/m3, 1.002e-3 Pa s, g = 9.80665 m/s2). Effective porosity 0.30, longitudinal dispersivity 2.0 m, transverse dispersivity 0.2 m, molecular diffusion 1e-9 m2/s. Fresh groundwater (0 g/L) enters across the inland face at 30 L/s per kilometre of coastline, uniformly over the aquifer thickness. Use 2.5 m columns and 1 m layers (120 x 40 cells), represent the sea with specified-head cells in the last column (water entering from the sea is seawater), start with the aquifer full of seawater, run 25 years with 20-day (or shorter) time steps and TVD advection; the wedge is steady by then. Report toe_distance_m: the distance inland from the sea face (x = 300 m) to where the 17.5 g/L isochlor meets the aquifer base, from the bottom-layer cell-centre concentrations with linear interpolation; and inland_head_m: the head at the inland boundary at mid-depth (mean of the two first-column cells centred at -24.5 m and -25.5 m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `toe_distance_m`
- `inland_head_m`

Compute every value from MODFLOW 6 output written by your own model run.
