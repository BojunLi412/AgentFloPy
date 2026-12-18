When will the cannery wells put our bridge approach out of tolerance?

We operate a short-line railroad across the valley floor. A food-processing company holds permits for three wells in the deep aquifer and will pump them year-round. Our track crosses the old lake bed, which is known for thick, slowly draining clay lenses, and the bridge approach there tolerates no more than 0.20 ft of settlement before it must be re-levelled. Please model the subsidence caused by the three wells and tell us when that limit is reached, together with the other numbers listed at the end. Work in feet and days.

Model area and grid. A rectangle 6 miles east-west by 4.5 miles north-south, 48 columns by 36 rows of 660-ft square cells; rows are counted from the north, columns from the west. Three flat layers: land surface (top of layer 1) at 400 ft above datum, layer bottoms at 275 ft, 250 ft and -350 ft.

Layer 1, upper sand (unconfined): hydraulic conductivity 30 ft/d horizontal and 3 ft/d vertical, specific yield 0.12, porosity 0.32, incompressible skeleton.
Layer 2, blue clay (confined, 25 ft): hydraulic conductivity 1e-3 ft/d horizontal and 1.6e-4 ft/d vertical, porosity 0.45. This stiff clay is taken as incompressible (no compaction).
Layer 3, lower aquifer system (confined, 600 ft): horizontal hydraulic conductivity 9 ft/d in columns 1 to 24 and 5.5 ft/d in columns 25 to 48, vertical conductivity one tenth of the horizontal value. The sand has an elastic skeletal specific storage of 3e-7 1/ft and a porosity of 0.32.

Clay lenses in layer 3. Inside the old lake bed (rows 10 to 27, columns 19 to 40) the drillers' logs show six lenses, 8, 12, 20, 14, 10 and 26 ft thick. Everywhere else there are four lenses, 6, 10, 9 and 15 ft thick. Lens clay: vertical hydraulic conductivity 1e-5 ft/d, elastic skeletal specific storage 1.5e-6 1/ft, inelastic skeletal specific storage 2.0e-4 1/ft, porosity 0.45. The lenses drain slowly to the sand above and below them, so simulate them as delay interbeds. In each of the two areas replace the N lenses of thickness b_i by an equivalent system of n_eq identical beds of thickness b_eq, with b_eq = sqrt(sum(b_i^2) / N) and n_eq = sum(b_i) / b_eq. The preconsolidation head of the lens clay is 365 ft everywhere.

Water: unit weight 62.4 lb/ft3, compressibility 2.2e-8 ft2/lb; include the compressibility of water.

Boundaries and starting state. An irrigation canal along the south edge holds the head in layer 1 at 380 ft in all 48 cells of row 36 (fixed head). All other edges and the base are no-flow, and there is no recharge. Before pumping the head is level at 380 ft in all three layers and the clay lenses are in pressure equilibrium with the aquifer.

Wells, all in layer 3 (US gallons): well A in row 8, column 22 pumps 360 gal/min; well B in row 16, column 14 pumps 280 gal/min; well C in row 27, column 26 pumps 320 gal/min. All three start at time zero and pump continuously for 25 years of 365.25 days.

Compaction model. Use the CSUB package with the head-based formulation (skeletal specific storage values constant in time).

Accuracy. Choose time steps short enough that halving them changes none of the reported numbers by more than 0.5 %. The flow solution must be converged in every time step: the percent discrepancy of the volumetric budget has to stay below 0.1 % in every time step.

Report for the monitoring point at the bridge approach (row 18, column 38). Subsidence there is the sum of the compaction of all three layers at that cell since the start of pumping.
- time_to_limit_days: time after the start of pumping at which the subsidence first reaches 0.20 ft, by linear interpolation between the time steps just before and just after, in days;
- subsidence_3yr_ft: subsidence after 3 years, in ft;
- subsidence_25yr_ft: subsidence after 25 years, in ft;
- drawdown_25yr_ft: 380 ft minus the head in layer 3 after 25 years, in ft.

Write `answer.json` in the working directory with exactly these keys: `time_to_limit_days` (days after the start of pumping at which subsidence at the bridge approach first reaches 0.20 ft), `subsidence_3yr_ft` (subsidence at the bridge approach after 3 years, ft), `subsidence_25yr_ft` (subsidence at the bridge approach after 25 years, ft), `drawdown_25yr_ft` (drawdown in layer 3 at the bridge approach after 25 years, ft), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
