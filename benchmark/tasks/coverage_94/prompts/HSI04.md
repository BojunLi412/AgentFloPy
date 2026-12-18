Fresh-water/brine interface beside Lake Sarkol while the lake falls

Our research group studies sinkhole formation along the shore of Lake Sarkol, a hypersaline terminal lake whose level has been falling for decades. For transect T4 we need a cross-sectional model of the confined alluvial aquifer that shows where the interface between fresh groundwater and lake brine stood in 1996, where it stands in 2020, and when the brine left the base of monitoring well MW-B.

Site and data
- Vertical section perpendicular to the shore, 1,000 m long: x = 0 m at the lake shore, x = 1,000 m at the inland end. Model a strip 1 m wide.
- Confined sand and gravel between two clays: top at -424 m, base at -444 m (metres above sea level; the basin lies below sea level). Constant saturated thickness; storage can be neglected.
- Horizontal hydraulic conductivity 1.75e-4 m/s, measured with fresh groundwater; the vertical conductivity is one tenth of it. Porosity 0.25.
- Longitudinal dispersivity 5 m, transverse dispersivity 0.5 m (the same in every transverse direction), molecular diffusion coefficient 1e-9 m2/s.
- Fluids. Fresh groundwater: TDS 0 g/L, density 1.000 g/cm3, dynamic viscosity 1.0e-3 Pa s. Lake brine: TDS 300 g/L, density 1.210 g/cm3, dynamic viscosity 2.6e-3 Pa s. Density and viscosity both vary linearly with TDS, and the conductivity of the aquifer to a fluid is inversely proportional to the viscosity of that fluid.
- Lake shore (x = 0): the first model column is open to the lake over the whole aquifer thickness and always holds lake brine. Keep its TDS at 300 g/L and give it the hydrostatic pressure of a column of brine that stands at the lake stage.
- Inland end (x = 1,000 m): a spring-fed wetland keeps the head at -405.4 m over the whole thickness at all times. Water that enters there is fresh (TDS 0 g/L).
- Lake stage: `inputs/lake_stage.csv` has two columns, the date and the lake stage (elevation of the lake surface) on 1 January of every year from 1996 to 2020. In 1996 the lake stood at about -414 m. Between the listed dates the stage changes linearly. Before 1996 the stage had been steady at its 1 January 1996 value for decades.

Simulation
- Spin-up: 30 years with the stage of 1 January 1996, starting with fresh water everywhere except in the lake column.
- Then 1 January 1996 to 1 January 2020 with the recorded stage.
- Numerical set-up (report the values of exactly this set-up; do not refine the grid or the time step): 100 columns of 10 m, 20 layers of 1 m, one row; 12 equal time steps per year (a year has 365 days); TVD advection scheme; dispersion with the full dispersion tensor (the MODFLOW 6 default XT3D formulation, not XT3D_OFF); TDS in g/L as the transported quantity. Required accuracy: the volumetric budget discrepancy of the flow model must stay below 0.01 % in every time step.

Report
- `toe_1996_m`: x (m from the lake shore) of the point in the bottom model layer where TDS is 150 g/L on 1 January 1996. Read it by linear interpolation between cell centres along the bottom layer; take the crossing farthest from the lake.
- `toe_2020_m`: the same on 1 January 2020.
- `years_to_half_brine_mw`: monitoring well MW-B is screened at the base of the aquifer at x = 115 m (the bottom-layer cell centred at x = 115 m). Give the time in years after 1 January 1996 at which its TDS first drops below 150 g/L (linear interpolation in time between the ends of consecutive time steps).

Write `answer.json` in the working directory with exactly these keys: `toe_1996_m` (m from the lake shore), `toe_2020_m` (m from the lake shore), `years_to_half_brine_mw` (years after 1 January 1996), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
