We are the dewatering subcontractor for a pumping-station shaft and need a steady-state groundwater model of the site before the pumps are ordered. Please build it in MODFLOW 6.

Ground (elevations in metres relative to ground level, which is flat at 0 m):
- 0 to -6 m: upper sand, horizontal hydraulic conductivity 3 x 10^-4 m/s, vertical 6 x 10^-5 m/s. It carries the shallow water table.
- -6 to -7.5 m: silt, hydraulic conductivity 2 x 10^-8 m/s in every direction. It stays saturated.
- -7.5 to -36 m: lower sand, horizontal hydraulic conductivity 1 x 10^-4 m/s, vertical 2 x 10^-5 m/s, resting on tight clay that passes no water.
Today the lower sand is confined by the silt, with a piezometric level of -6.5 m. During dewatering its level will be far below the base of the silt around the pit, so there it will be unconfined.

The pit for the shaft is a rectangle of interlocked steel sheet piles, 45 m by 35 m in plan, with its south-west corner at (x, y) = (280, 270) m and its north-east corner at (325, 305) m in the site grid (x to the east, y to the north). The piles reach from ground level down to -24 m and can be taken as watertight. The excavation floor will be at -18 m. Eight wells inside the piles, 0.3 m in diameter and screened from -24 to -36 m, each pump 6.5 L/s without interruption. They stand at (287.5, 277.5), (297.5, 277.5), (307.5, 277.5), (317.5, 277.5), (287.5, 297.5), (297.5, 297.5), (307.5, 297.5) and (317.5, 297.5).

Model the square 0 <= x <= 600 m, 0 <= y <= 600 m with cells of 5 m by 5 m and four layers: the upper sand, the silt, the lower sand from -7.5 to -24 m, and the lower sand from -24 to -36 m. In the outermost ring of cells hold the head at -1.5 m in the upper sand and at -6.5 m in both layers of the lower sand; the edge of the silt is closed. Recharge is negligible. The ground inside the piles need not be taken out of the model. We want the long-term steady state with all eight wells running.

Please report:
- `water_table_upper_sand_at_house_m`: the elevation of the water table in the upper sand under the neighbouring house at (237.5, 287.5), which stands on shallow footings. Counting rows from the north edge and columns from the west edge this is row 63, column 48.
- `water_level_pit_centre_m`: the groundwater level in the lower sand at the centre of the pit, (302.5, 287.5), row 63, column 61: the head in the model layer between -7.5 and -24 m. It has to end up below the excavation floor.
- `leakage_through_silt_L_per_s`: the total flow that passes downward from the upper sand through the silt into the lower sand over the whole model area; our permit limits how much we may draw from the upper aquifer.

Write `answer.json` in the working directory with exactly these keys: `water_table_upper_sand_at_house_m` (elevation in m), `water_level_pit_centre_m` (elevation in m), `leakage_through_silt_L_per_s` (L/s), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
