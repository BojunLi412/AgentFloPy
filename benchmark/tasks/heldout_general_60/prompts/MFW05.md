A wellfield is planned east of a leaky fault, and the regulator wants the drawdowns on both sides of the fault. Use a steady-state MODFLOW 6 model of a layered, confined system (elevations in m, all units isotropic): upper sand from 40 to 20 m (K = 18 m/d), silty aquitard from 20 to 14 m (K = 0.002 m/d), and lower sand from 14 to -16 m (K = 12 m/d). The model area is the square 0 <= x <= 6,000 m, 0 <= y <= 6,000 m (x east, y north). Before pumping the head is 50.0 m everywhere; hold it at 50.0 m (constant head) along the whole perimeter in every layer.

A straight, vertical fault passes through (2600, 3000) and strikes N30E (its trace runs 30 degrees east of north). The fault zone is 1.5 m wide with a hydraulic conductivity of 0.015 m/d. It offsets the upper sand and the aquitard and acts as a barrier in both, but the lower sand is continuous across it and is not affected. Represent the fault as a horizontal flow barrier.

A well screened only in the upper sand at (2851.15, 2855.00) pumps 2,000 m3/d. Piezometers: PW at (2435.46, 3095.00), west of the fault, a nested piezometer with screens in the upper sand and in the lower sand; PE at (2695.26, 2945.00), east of the fault, screened in the upper sand. Both lie on the line through the well perpendicular to the fault (PW is 190 m west of the fault trace, PE 110 m east of it, and the well 290 m east of it). Use cells no larger than 20 m within 500 m of the fault, the well and the piezometers.

Report the steady drawdowns (m) at PW in the upper sand, at PE in the upper sand, and at PW in the lower sand.

Write answer.json with exactly these keys: "drawdown_PW_upper_m", "drawdown_PE_upper_m", "drawdown_PW_lower_m", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
