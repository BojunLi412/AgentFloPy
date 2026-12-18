Compute the steady drawdown profile in a channel that ends in a free overfall, using the MODFLOW 6 Channel Flow (CHF) model. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in meters and seconds.
- Straight channel 3,000 m long, 25 m wide, hydraulically wide (hydraulic radius = depth, no cross-section table). Bed elevation 50.0 m at the upstream end, slope 0.0005.
- Manning's n = 0.030 s m^-1/3. Steady inflow 40 m^3/s into the first cell.
- At x = 3,000 m the channel ends in a free overfall into a deep plunge pool (no tailwater influence); apply the outfall control to the last cell.
- 60 cells of 50 m (cell bed elevation at the cell centre).
Write answer.json with exactly these keys: depth_outfall_cell_m = water depth (m) in the last cell (centre x = 2,975 m); depth_at_x2525m_m = water depth (m) in the cell centred at x = 2,525 m.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `depth_outfall_cell_m`
- `depth_at_x2525m_m`

Compute every value from MODFLOW 6 output written by your own model run.
