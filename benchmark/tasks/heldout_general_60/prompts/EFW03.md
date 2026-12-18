A clay-filled fault crosses a confined sand aquifer between a reservoir and a drainage ditch, and we need the seepage that reaches the ditch. Treat the system as a strip 1,500 m long (west to east) and 400 m wide (north to south), with no flow across its north and south sides. The aquifer is confined, 12 m thick (top 20 m, bottom 8 m), with K = 25 m/d. Steady state.

Build a MODFLOW 6 model with one layer and one row (400 m wide) of 150 columns, each 10 m long. The first column (centre x = 5 m) is the reservoir, held at 45.0 m; the last column (centre x = 1,495 m) is the ditch, held at 38.0 m. The fault is a vertical zone of clay gouge 30 cm wide with hydraulic conductivity 6.0e-6 cm/s, running north-south along x = 600 m, which is the face between the columns centred at 595 m and 605 m. Represent it as a horizontal flow barrier on that face.

Report the seepage rate into the ditch (m3/d) and the head drop across the fault, defined as the head in the column centred at 595 m minus the head in the column centred at 605 m (m).

Write answer.json with exactly these keys: "Q_ditch_m3_per_d", "dh_fault_m", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
