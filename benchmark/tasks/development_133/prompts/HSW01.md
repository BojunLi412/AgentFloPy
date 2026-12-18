Estimate bank storage during a flood with the MODFLOW 6 Channel Flow (CHF) model coupled to a GWF model through a CHF6-GWF6 exchange (one simulation, one IMS solution). A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Use metres and days as model units.
Aquifer (GWF): one unconfined layer, top 14 m, bottom 0 m, K = 25 m/d, specific yield 0.20, specific storage 1e-5 1/m. Plan x = 0-5000 m, y = 0-2000 m, 100 m x 100 m cells (50 columns x 20 rows, row 1 along the north edge). Constant head 8.0 m in every cell of the north row and of the south row; east and west edges no-flow; no recharge.
Channel (CHF): along y = 1050 m (centre line of GWF row 10) from x = 0 to 5000 m, one 100-m channel cell per GWF column (cell k in GWF row 10, column k), plus one extra 100-m cell (x = 5000-5100 m) that represents a lake: its stage is held at 9.2 m and it is not connected to the aquifer. Bed elevation 10.0 m at x = 0 falling linearly to 8.0 m at x = 5000 m and continuing at the same slope into the lake cell (values at cell centres). Rectangular section 15 m wide with vertical banks 4 m high; Manning's n = 0.035 s m^-1/3. A 1.0-m-thick streambed with vertical K = 0.05 m/d lines the whole wetted perimeter; the leakage between a channel cell and the GWF cell beneath it is driven by channel stage minus aquifer head.
Flow: base flow 10 m^3/s into the first channel cell. At t = 0 the channel and aquifer are in the steady state for base flow. From t = 0 the inflow rises linearly to 120 m^3/s at t = 1 d, falls linearly to 10 m^3/s at t = 3 d, then stays at 10 m^3/s. Simulate 10 days after t = 0 with 0.02-d time steps.
Write answer.json with exactly these keys: net_channel_to_aquifer_volume_0_10d_m3 = net volume transferred from the channel to the aquifer between t = 0 and t = 10 d (m^3); max_head_rise_obs_well_m = the largest rise of the aquifer head above its t = 0 value during 0-10 d at the observation well at x = 2550 m, y = 1150 m (m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `net_channel_to_aquifer_volume_0_10d_m3`
- `max_head_rise_obs_well_m`

Compute every value from MODFLOW 6 output written by your own model run.
