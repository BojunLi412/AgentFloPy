Saltwater wedge in the confined sand aquifer at the Brenmoor shore

The regional water authority wants a cross-sectional model of the confined sand aquifer at the Brenmoor shore: how far inland does the saltwater wedge reach today, and how fast does it advance if the freshwater flow from inland drops?

Site and data
- Vertical section perpendicular to the shore, 800 m long: x = 0 m at the inland end, x = 800 m at the shoreline. Model a strip of coast 1 m wide.
- The aquifer lies between two clays: top at -4 m, base at -28 m (elevations relative to mean sea level; sea level is 0 m). Treat it as confined with a constant saturated thickness. Storage can be neglected (the flow field adjusts instantly).
- Horizontal hydraulic conductivity 25 m/d, vertical hydraulic conductivity 2.5 m/d, porosity 0.30.
- Longitudinal dispersivity 5 m; transverse dispersivity 0.5 m (the same in every transverse direction); molecular diffusion coefficient 1e-9 m2/s.
- Inland end (x = 0): fresh groundwater with 0 mg/L chloride enters at a fixed rate of 0.60 m3/d per metre of shoreline, spread evenly over the aquifer thickness. This inflow does not depend on conditions at the coast.
- Shoreline (x = 800 m): the aquifer is open to the sea over its full thickness. The sea is a hydrostatic column of seawater with its surface at 0 m. Represent it as a head-dependent boundary in every layer of the last column with a conductance of 5 m2/d per cell, so that water can leave or enter. Water entering from the sea carries 19,000 mg/L chloride; water leaving has the chloride concentration of the aquifer cell it leaves.
- Seawater: 19,000 mg/L chloride, density 1,025 kg/m3. Fresh water: 0 mg/L, 1,000 kg/m3. Density varies linearly with chloride.
- At the start the whole section holds fresh water.

Scenario
- Years 0 to 40: inflow 0.60 m3/d per metre of shoreline (by year 40 the wedge is at equilibrium).
- Years 40 to 50: abstraction further inland cuts the inflow to 0.39 m3/d per metre of shoreline.

Numerical set-up (report the values of exactly this set-up; do not refine the grid or the time step): 80 columns of 10 m, 24 layers of 1 m, one row; time steps of 36.5 days (a year has 365 days); TVD advection scheme; dispersion with the full dispersion tensor (the MODFLOW 6 default XT3D formulation, not XT3D_OFF); chloride in mg/L as the transported quantity. Required accuracy: the volumetric budget discrepancy of the flow model must stay below 0.01 % in every time step.

Report
- `toe_year40_m`: position of the wedge toe at the end of year 40, as the distance in metres from the shoreline (x = 800 m) to the point in the bottom model layer where chloride is 9,500 mg/L (half seawater). Read it by linear interpolation between cell centres along the bottom layer; take the crossing farthest inland.
- `toe_year50_m`: the same at the end of year 50.
- `cl_mw_year50_mgL`: chloride (mg/L) at the end of year 50 in monitoring well MW-3, which is screened at the base of the aquifer 155 m inland of the shoreline (the bottom-layer cell centred at x = 645 m).

Write `answer.json` in the working directory with exactly these keys: `toe_year40_m` (m from the shoreline), `toe_year50_m` (m from the shoreline), `cl_mw_year50_mgL` (mg/L chloride), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
