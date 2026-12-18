Largest abstraction from the planned well line at Cape Verran

A water company wants to build a line of wells parallel to the shore at Cape Verran and asks how much it can abstract without drawing salt water into the wells. The aquifer is fed by recharge only.

Site and data
- Vertical section perpendicular to the shore, for a strip of coast 1 m wide. x = 0 m is the shoreline, x is positive inland. The model runs from 200 m offshore (x = -200 m) to the groundwater divide 800 m inland (x = 800 m, no flow across it).
- The aquifer lies between 0 m (sea level; also the seabed offshore) and an impermeable base at -30 m. Treat the saturated thickness as constant (confined-type calculation); storage can be neglected.
- Two units: fine sand from 0 to -15 m with a horizontal hydraulic conductivity of 12 m/d, coarse sand from -15 to -30 m with 60 m/d. The vertical conductivity is one tenth of the horizontal value in both. Porosity 0.30.
- Dispersivities: longitudinal 10 m, horizontal transverse 1 m, vertical transverse 0.25 m. Molecular diffusion coefficient 1e-9 m2/s.
- Recharge on the land surface (x > 0): 182.5 mm per year of fresh water (TDS 0 g/L). A year has 365 days.
- Offshore (x < 0) the aquifer is covered by 0.5 m of seabed silt with a vertical hydraulic conductivity of 0.05 m/d. The sea acts on the top of the aquifer through this silt: use a head-dependent boundary on the top cells of the offshore columns, with sea level 0 m taken as a column of sea water that stands on the seabed (elevation 0 m). Water that enters through the seabed has the TDS of sea water; water that leaves has the TDS of the cell it leaves.
- Sea water: TDS 35 g/L, specific gravity 1.025. Fresh water: TDS 0 g/L, specific gravity 1.000. Density varies linearly with TDS.
- The well line is at x = 505 m and is screened from -12 m to -24 m. The abstraction divides over the screened model layers in proportion to horizontal conductivity times layer thickness, and the TDS of the pumped water is the flow-weighted mean over the screened cells.
- The licence application covers abstraction rates up to 300 m3/d per kilometre of coast.

Simulation
- Stage 1: 100 years without pumping, starting with sea water (35 g/L) in all layers of the offshore columns and fresh water under the land.
- Stage 2: 30 years of pumping at a constant rate, starting from the end of stage 1.
- Numerical set-up (report the values of exactly this set-up; do not refine the grid or the time step): 100 columns of 10 m, 20 layers of 1.5 m, one row; 12 equal time steps per year; TVD advection scheme; dispersion with the full dispersion tensor (the MODFLOW 6 default XT3D formulation, not XT3D_OFF); TDS in g/L as the transported quantity. Required accuracy: the volumetric budget discrepancy of the flow model must stay below 0.01 % in every time step.

Report
- `toe_stage1_m`: position of the wedge toe at the end of stage 1: x (m inland of the shoreline) of the point in the bottom model layer where TDS is 17.5 g/L, by linear interpolation between cell centres along the bottom layer (the crossing farthest inland).
- `q_max_m3d_per_km`: the largest abstraction, as a multiple of 5 m3/d per kilometre of coast, for which the TDS of the pumped water stays at or below 0.45 g/L (about 250 mg/L chloride) during the whole of stage 2.
- `toe_at_q_max_m`: the toe position (same definition) at the end of stage 2 when pumping at that largest abstraction.
- `tds_at_150_gL`: the TDS of the pumped water at the end of stage 2 for an abstraction of 150 m3/d per kilometre of coast.

Write `answer.json` in the working directory with exactly these keys: `toe_stage1_m` (m inland of the shoreline), `q_max_m3d_per_km` (m3/d per km of coast), `toe_at_q_max_m` (m inland of the shoreline), `tds_at_150_gL` (g/L), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
