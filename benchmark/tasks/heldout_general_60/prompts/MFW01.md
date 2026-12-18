A municipal well is screened in two sand/gravel units separated by a clay, and we need its pumping water level and how much of its yield comes from the deeper unit. Layering (elevations in m), all units isotropic:
1. upper sand, 60 to 40 m: water-table aquifer, K = 12 m/d, specific yield 0.20, specific storage 1e-5 1/m;
2. silty clay, 40 to 34 m: K = 0.02 m/d, specific storage 1e-4 1/m;
3. gravel, 34 to 10 m: confined, K = 35 m/d, specific storage 4e-6 1/m.
Before pumping the head is 55.0 m everywhere.

The well (radius 0.20 m) is screened over the full thickness of the upper sand and of the gravel, with blank casing through the clay. Drilling damaged the formation around the screens: a skin zone extends to 0.60 m from the well axis and has a hydraulic conductivity of 5 m/d in both screened units. The head loss between each unit and the well is therefore the usual radial-flow (Thiem) loss in the formation plus the additional loss across the damaged zone. The well pumps 30 L/s for 20 days starting at t = 0.

Model it in MODFLOW 6 with three layers (one per unit) and a uniform grid of 201 x 201 cells of 25 m, with the well in the centre cell. Hold the outermost ring of cells in layers 1 and 3 at 55.0 m (constant head). Use a multi-aquifer well so that the model computes how the pumping is split between the two units, the standard (non-Newton) MODFLOW 6 formulation, and time steps fine enough that the results are converged.

Report, at the end of day 20, the drawdown of the water level inside the well (m) and the percentage of the pumped water that comes from the gravel. The percentage is the instantaneous split at t = 20 d (the flow entering the well from the gravel as a percentage of the total flow entering the well at that time), not the share of the cumulative volume pumped over the 20 days.

Write answer.json with exactly these keys: "wellbore_drawdown_20d_m", "pct_from_lower_aquifer_20d", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
