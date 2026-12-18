We need to know how long a sorbing contaminant takes to reach our supply well. Please set up a steady-state MODFLOW 6 groundwater-flow model with a particle-tracking (PRT) model.

Aquifer: one confined sandstone layer, top 40.0 m, bottom 22.0 m, isotropic hydraulic conductivity 2.5e-4 m/s. The model area is a square, x and y from 0 to 2010 m (x east, y north). Every cell in the outermost rows and columns of the grid is held at a constant head of 55.0 m. Use uniform square cells no larger than 10 m, laid out so that the well and the release point are cell centres (for example 201 x 201 cells of 10 m).
Well: at x = 1005 m, y = 1005 m, pumping 12 L/s from the aquifer. Flow is steady.
Particle: effective porosity 0.20; the contaminant sorbs linearly with Kd = 0.12 L/kg, dry bulk density 1.75 g/cm3, and the particle must move at the retarded (sorbed-solute) velocity. Release one particle at x = 1155 m, y = 1005 m, elevation 31.0 m, at the start of the simulation.

Report the travel time in days from the release until the particle enters the model cell that contains the well.

Write answer.json in the working directory with exactly these keys: {"travel_time_d": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.
