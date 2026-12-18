We need a quick estimate of the groundwater discharge from a sand aquifer to two drainage canals. An unconfined (water-table) sand aquifer lies between two parallel, fully penetrating canals that run north-south; their axes are 1,200 m apart. The aquifer rests on flat, impermeable clay at elevation 0 m and the ground surface is at 30 m. The hydraulic conductivity of the sand is 1.5e-4 m/s. The canal water levels are held at 22.0 m (west canal) and 20.0 m (east canal). Net recharge is 450 mm/yr (use a 365-day year), falling uniformly on the aquifer between the canals but not on the canals themselves. Assume steady state and flow perpendicular to the canals only.

Build a MODFLOW 6 model of a 1 m wide strip: one layer, one row, and 241 columns that are 5 m wide, with column centres running from the west canal axis (x = 0) to the east canal axis (x = 1,200 m). The first and last columns are the canals, held at their water levels; recharge goes to the other 239 columns.

Report the highest water-table elevation between the canals (m) and the groundwater discharge into each canal per metre of canal length (m2/d, positive when the aquifer discharges into the canal).

Write answer.json with exactly these keys: "h_max_m", "q_west_m2_per_d", "q_east_m2_per_d", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
