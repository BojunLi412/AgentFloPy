A water utility will pump 30 L/s from a well in a leaky confined aquifer and wants to know the pumping water level inside the well. Hydrostratigraphy (elevations in m): an upper sand from 50 to 40 m (K = 15 m/d) whose water table is held at 48.0 m everywhere by a dense network of drainage ditches; a clay aquitard from 40 to 34 m with hydraulic conductivity 3e-8 m/s; and the pumped sand from 34 to 14 m with K = 20 m/d, underlain by impermeable bedrock. All units are isotropic. The well has a radius of 0.15 m and is screened over the full thickness of the lower sand; there are no well losses other than radial flow in the aquifer (no skin). Steady state.

Use MODFLOW 6 with three layers (upper sand, aquitard, pumped sand) over a 20 km x 20 km square centred on the well, with no-flow outer edges; the water table in the upper sand stays at 48.0 m everywhere. Make the grid fine enough near the well that the result is converged to within 1 %.

Report the drawdown of the water level inside the pumping well relative to the static level of 48.0 m (m).

Write answer.json with exactly these keys: "wellbore_drawdown_m", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
