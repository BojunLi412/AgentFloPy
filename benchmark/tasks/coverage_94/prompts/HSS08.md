We manage the Alder Moss fen reserve for the regional conservation agency. The old drainage ditch that crosses the fen is to be backfilled, and before the contractor starts we want a groundwater model that shows what the ditch takes out today and how wet the fen will be afterwards. Please build it in MODFLOW 6 as described below, so that it matches the set-up of our earlier studies.

Model area and grid. The model area is a rectangle of 900 m (x, west to east) by 600 m (y, south to north) with its south-west corner at x = 0, y = 0. The stream runs along the southern edge (y = 0). The valley floor lies between y = 0 and y = 300 m; north of it the upland rises to the water divide at y = 600 m. The fen is the rectangle 300 <= x <= 600 m, 60 <= y <= 300 m. Use a single model layer and a nested grid: square cells of 20 m everywhere, except inside the rectangle 260 <= x <= 640 m, 0 <= y <= 340 m, where every 20 m cell is split into four square cells of 10 m. The 10 m cells border the 20 m cells directly.

Aquifer. One unconfined layer on tight till; the till surface (model base) is at 22.0 m everywhere. The land surface, which is also the top of the model, is at 30.6 + 0.003 y metres on the valley floor (y <= 300 m) and at 31.5 + 0.06 (y - 300) metres on the upland (y in metres, taken at the cell centre). The hydraulic conductivity is 1.0e-4 m/s outside the fen (sand) and 2.0e-5 m/s inside the fen rectangle; the specific yield is 0.25 outside the fen and 0.18 inside; the specific storage is 1.0e-5 1/m. The transmissivity follows the saturated thickness.

Boundaries. The western, eastern and northern edges are closed. Every cell that touches the southern edge is held at the stream level of 30.0 m. Wherever the water table reaches the land surface on the valley floor, groundwater seeps out and runs off over the surface: give every valley-floor cell a drain at land-surface elevation with a conductance of 1 m2/d per m2 of cell area.

The ditch. The ditch is 10 m wide and runs from north to south through the fen: it occupies the strip 440 <= x <= 450 m between y = 80 m and y = 260 m. While it is open, treat the cells of this strip as open water with a hydraulic conductivity of 0.1 m/s. The ditch water leaves over a weir at the southern end of the ditch, crest at 30.45 m: represent the weir as a drain in the southernmost cell of the strip with that elevation and a conductance of 50,000 m2/d. On 1 October 2026 the weir is taken out and the ditch is backfilled with compacted peat; from that date the cells of the strip have a hydraulic conductivity of 1.0e-5 m/s. Their storage properties are those of the fen at all times.

Climate. Use the long-term monthly means below for every year (no leap years); each value holds unchanged from the first to the last day of its month.

| Month | Precipitation (mm/month) | Net recharge of the upland (mm/month) | Potential evapotranspiration (mm/d) |
|---|---|---|---|
| January | 62 | 48 | 0.3 |
| February | 46 | 34 | 0.5 |
| March | 52 | 28 | 1.0 |
| April | 44 | 12 | 1.9 |
| May | 58 | 6 | 2.8 |
| June | 66 | 2 | 3.4 |
| July | 74 | 0 | 3.6 |
| August | 70 | 0 | 3.0 |
| September | 58 | 4 | 1.9 |
| October | 60 | 18 | 1.0 |
| November | 64 | 40 | 0.5 |
| December | 68 | 52 | 0.3 |

On the upland (y > 300 m) apply the net-recharge column and no evapotranspiration from groundwater (the net recharge already allows for the water used by the vegetation there). On the valley floor (y <= 300 m, the fen and the ditch strip included) apply the precipitation column as recharge and let evapotranspiration be taken from the groundwater: at the potential rate when the water table stands at or above the land surface, and decreasing linearly with the depth of the water table below the land surface.

Simulation. Start on 1 January 2025 from the steady state that belongs to the annual means (precipitation 722 mm/yr, upland net recharge 244 mm/yr, potential evapotranspiration 617 mm/yr) with the ditch open, and run to 31 December 2027 with time steps of 5 days or less.

Please report:
- the volume of water that leaves over the ditch weir in the calendar year 2025;
- the evapotranspiration from groundwater inside the fen rectangle in the calendar year 2027, as a volume;
- the depth of the water table below the land surface at piezometer P1 (x = 385 m, y = 205 m; use the head of the cell that contains it) at the end of 31 August 2026 and at the end of 31 August 2027.

Write `answer.json` in the working directory with exactly these keys: `ditch_outflow_2025_m3` (weir outflow of 2025, m3), `fen_et_2027_m3` (groundwater evapotranspiration of the fen in 2027, m3), `p1_depth_31aug2026_m` (depth to water at P1 at the end of 31 August 2026, m), `p1_depth_31aug2027_m` (depth to water at P1 at the end of 31 August 2027, m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
