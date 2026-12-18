Main Canal subsidence limit: how much can the new wellfield pump?

We are an irrigation district. To firm up supply we want to build a wellfield of three wells in the deep sand, and the authority that owns the Main Canal has made its consent conditional: the subsidence at each of its three check structures must stay at or below 60 mm over the next 30 years. We hand you our groundwater model and ask you to tell us what the design rate would do and how much we can pump within the limit.

The model. `inputs/model/` is our MODFLOW 6 model (metres and days). It has three layers: layer 1 the water-table alluvium, layer 2 a confining clay, layer 3 the confined sand, which contains slowly draining clay beds. It represents present (2025) conditions in steady state: recharge, the river, the inflow across the western boundary and our six existing wells, all of which continue unchanged in the future. So far it has only ever been run in steady state. The grid is georeferenced; the coordinates below are in the coordinate system of the model.

New wellfield (all three wells in layer 3): NW-1 at x = 406160, y = 5221140; NW-2 at x = 406890, y = 5220110; NW-3 at x = 406110, y = 5219130. Design rate: 9 ML/d in total, shared equally by the three wells, pumped continuously for 30 years (365.25 days per year), starting from the 2025 steady state.

Check structures of the Main Canal: CS-1 at x = 408140, y = 5221860; CS-2 at x = 408380, y = 5219890; CS-3 at x = 408110, y = 5218120. Town supply well (observation point in layer 3): x = 409620, y = 5218880.

Compaction data for the forecast (CSUB package):
- Layer 1: incompressible skeleton, porosity 0.30. It is the water-table aquifer; use the specific yield stored in the model's storage file.
- Layer 2, confining clay: compressible over its whole thickness and draining without delay; elastic skeletal specific storage 1.0e-5 1/m, inelastic 5.0e-4 1/m, porosity 0.45.
- Layer 3, sand: elastic skeletal specific storage 3e-6 1/m, porosity 0.30.
- Layer 3, clay beds: `inputs/clay_beds.csv` gives for every cell `row`, `col` (model row and column, counted from 1), `n_beds` (number of clay beds in layer 3 at that cell) and `total_clay_m` (their aggregate thickness in m; the beds of a cell are equally thick). The beds drain slowly to the sand on both of their faces (delay interbeds): vertical hydraulic conductivity 1e-6 m/d, elastic skeletal specific storage 8e-6 1/m, inelastic 8e-4 1/m, porosity 0.45.
- All clay (layer 2 and the beds) is normally consolidated under 2025 conditions: its preconsolidation head is the 2025 steady-state head of its cell, and the clay beds are in pressure equilibrium with the sand in 2025.
- As in our earlier studies, treat the skeletal specific storage values as constants and take the stress change in the clay as equal to the head change; do not let storage vary with effective stress and do not track changes of the geostatic load.
- The lumped specific storage in the model's storage file is not to be used any more; storage comes from the skeletal values above plus the compressibility of water (4.65e-10 1/Pa).

Definitions. Subsidence at a check structure is the sum of the compaction of all three layers in the cell that contains the structure, counted from the 2025 steady state. Drawdown is the 2025 steady-state head minus the head at the time stated.

Accuracy. Choose time steps short enough that halving them changes the reported numbers by less than 0.5 %. The flow solution must be converged in every time step: the percent discrepancy of the volumetric budget has to stay below 0.1 % in every time step.

Report:
- subsidence_design_mm: the largest of the three check-structure subsidences after 30 years at the design rate, in mm;
- years_to_limit_design: at the design rate, the time in years after the start of the wellfield at which the first of the three check structures reaches 60 mm (linear interpolation between the time steps just before and just after);
- max_rate_ML_per_d: the largest total wellfield rate (shared equally by the three wells, constant over the 30 years) for which none of the three check structures exceeds 60 mm after 30 years; determine it to within 0.05 ML/d;
- drawdown_town_design_m: the drawdown in layer 3 at the town supply well after 30 years at the design rate, in m.

Write `answer.json` in the working directory with exactly these keys: `subsidence_design_mm` (largest subsidence of the three check structures after 30 years at the design rate, mm), `years_to_limit_design` (years after the start of the wellfield at which the first check structure reaches 60 mm at the design rate), `max_rate_ML_per_d` (largest total wellfield rate that keeps all three check structures at or below 60 mm after 30 years, ML/d), `drawdown_town_design_m` (drawdown in layer 3 at the town well after 30 years at the design rate, m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
