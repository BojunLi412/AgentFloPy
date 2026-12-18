We operate the Harrow Vale underground coal mine and are preparing the groundwater assessment for our next longwall block. Please build a MODFLOW 6 model exactly as set out below and give us the four numbers at the end.

Model area and grid. The area is 6,000 m west to east (x) by 4,000 m south to north (y), with x = 0, y = 0 at the south-west corner. Use square cells of 100 m (60 columns counted from the west, 40 rows counted from the north) and these six layers, without subdividing them. The top of layer 1 is at 250 m AHD everywhere.

| layer | unit | bottom (m AHD) | horizontal K (m/s) | vertical K (m/s) | specific storage (1/m) | specific yield |
|---|---|---|---|---|---|---|
| 1 | alluvium and weathered rock | 220 | 5e-5 | 5e-6 | 1e-5 | 0.10 |
| 2 | claystone | 180 | 3e-9 | 3e-10 | 5e-6 | 0.01 |
| 3 | claystone | 140 | 3e-9 | 3e-10 | 5e-6 | 0.01 |
| 4 | sandstone | 100 | 2e-7 | 2e-9 | 2e-6 | 0.01 |
| 5 | sandstone | 60 | 2e-7 | 2e-9 | 2e-6 | 0.01 |
| 6 | coal seam | 56 | 1e-6 | 1e-7 | 5e-6 | 0.01 |

Every layer can desaturate: where the water level in a cell falls below the top of the cell, the cell drains at its specific yield, and a cell that has drained completely must stay in the calculation, so use the Newton-Raphson formulation. Conductances between cells are the usual harmonic means.

Boundaries. Recharge of 25 mm/yr reaches the top layer everywhere (one year is 365.25 days). In layer 1 the head is fixed at 246 m AHD in all cells of the northernmost row (row 1) and at 234 m AHD in all cells of the southernmost row (row 40). Nothing else crosses the sides or the base of the model.

Before mining the system is at steady state under these conditions. That state is the start of the simulation (day 0) and the reference for every drawdown.

Mining. Four longwall panels are extracted one after the other in the seam (layer 6). Each is 300 m wide and 2,000 m long, between y = 1,000 m and y = 3,000 m (rows 11 to 30):

| panel | x from - to (m) | columns | extraction starts (day) | extraction is complete (day) |
|---|---|---|---|---|
| LW1 | 2,100 - 2,400 | 22 - 24 | 0 | 320 |
| LW2 | 2,500 - 2,800 | 26 - 28 | 320 | 650 |
| LW3 | 2,900 - 3,200 | 30 - 32 | 650 | 960 |
| LW4 | 3,300 - 3,600 | 34 - 36 | 960 | 1,290 |

From the day the extraction of a panel starts, each of its 60 seam cells is a drain at the level of the seam floor (56 m AHD) with a conductance of 2 L/s per metre of head. All drains keep running until the mine is sealed on day 1,825; from that day on there are no drains.

For this assessment the roof of a panel is taken to cave on the day the panel is complete. From that day the caved zone, which is the seam and the 80 m of sandstone above it inside the panel outline (layers 4, 5 and 6, 180 cells per panel), has a hydraulic conductivity of 2e-6 m/s in every direction, a specific storage of 1e-5 1/m and a specific yield of 0.08, and it keeps these values to the end. Caving neither adds nor removes water: the water held in a cell at that moment stays in the cell, and the additional pore space is empty until groundwater flows into it.

Run the model to day 7,300. The time steps must be fine enough that halving all of them changes none of the numbers below by more than 1 %. Every time step, the pre-mining steady state included, must converge with a head closure of 1 mm or tighter and a water-budget discrepancy below 0.01 %.

What we need (the head at a bore is the head of the model cell that contains it; drawdown is the pre-mining head minus the head):
1. the total volume of water removed by the mine drains from day 0 to day 1,825, in megalitres;
2. the mean rate at which the drains remove water during the 30 days after LW1 caves, that is the volume removed between day 320 and day 350 divided by 30 days, in litres per second;
3. the drawdown on day 7,300 at vibrating-wire piezometer VW2, which sits in the sandstone of layer 4 at x = 3,950 m, y = 2,050 m (row 20, column 40);
4. the Glenroy farm bore draws from the alluvium (layer 1) at x = 3,050 m, y = 2,050 m (row 20, column 31), and our licence obliges us to make good the bore once its drawdown exceeds 2.0 m: the day, counted from the start of mining, on which that first happens in the 7,300 days.

Write `answer.json` in the working directory with exactly these keys: `pumped_volume_ML` (item 1, ML), `inflow_after_lw1_caving_L_per_s` (item 2, L/s), `drawdown_vw2_day7300_m` (item 3, m), `farm_bore_trigger_day` (item 4, days since the start of mining), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
