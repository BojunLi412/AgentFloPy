A small channel crosses an alluvial aquifer and loses water to it. I need the steady-state leakage, the discharge that reaches the lake at the downstream end, and the head at an observation well. Use the MODFLOW 6 Channel Flow (CHF) model coupled to a GWF model through a CHF6-GWF6 exchange in one simulation (one IMS solution). A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. The groundwater data are in metres and days.
Aquifer (GWF): one unconfined layer, top 20 m, bottom 0 m. Plan extent x = 0-2000 m (west to east), y = 0-1500 m (south to north), 50 m x 50 m cells (40 columns x 30 rows, row 1 along the north edge). Horizontal K = 20 m/d for x < 1000 m and 60 m/d for x > 1000 m. Recharge 100 mm/yr on every cell. Constant head 9.0 m in all cells of the north row (row 1) and 8.0 m in all cells of the south row (row 30); the east and west edges are no-flow. Starting head 10 m.
Channel (CHF): runs west to east along y = 775 m (the centre line of GWF row 15) from x = 0 to x = 2000 m and then enters a lake. Use one 50-m channel cell per GWF column (40 cells, cell k centred at x = 25 + 50(k-1) m, lying in GWF row 15, column k), plus one additional 50-m cell from x = 2000 m to 2050 m that represents the lake: its stage is held at 11.6 m and it is not connected to the aquifer. Bed elevation 13.0 m at x = 0, falling linearly to 11.0 m at x = 2000 m and continuing at the same slope into the lake cell (cell bed = elevation at the cell centre). Rectangular section 2.5 m wide with vertical banks 2.0 m high. Manning's n = 0.040 s m^-1/3. A steady inflow of 0.25 m^3/s enters the first channel cell.
Streambed: a 0.5-m-thick layer of sediment with vertical K = 0.5 m/d lines the whole wetted perimeter (bed and banks); leakage between each channel cell and the GWF cell beneath it is driven by the difference between channel stage and aquifer head.
Solve the steady state. Write answer.json with exactly these keys: channel_leakage_m3_per_d = net leakage from the channel to the aquifer summed over the channel (m^3/d); discharge_to_lake_m3_per_s = flow from the last aquifer-reach cell into the lake cell (m^3/s); head_obs_well_m = aquifer head (m) at the observation well at x = 1225 m, y = 1025 m (cell centre).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `channel_leakage_m3_per_d`
- `discharge_to_lake_m3_per_s`
- `head_obs_well_m`

Compute every value from MODFLOW 6 output written by your own model run.
