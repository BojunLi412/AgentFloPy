I need the steady backwater profile in a long, straight channel that ends in a reservoir, computed with the MODFLOW 6 Channel Flow (CHF) model (diffusive wave). A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. All my data are in US customary units and I want the model in feet and seconds.
- Channel length 60,000 ft. Bed elevation 124.0 ft at the upstream end, falling linearly at 0.0004 ft/ft to 100.0 ft at the dam.
- Rectangular channel 200 ft wide; treat it as hydraulically wide (hydraulic radius = depth, no cross-section table).
- Manning's n = 0.030, the usual SI value (s m^-1/3).
- A steady inflow of 3,000 ft^3/s enters the upstream-most cell.
- Discretize the channel into 300 cells of 200 ft each (cell bed elevation = bed elevation at the cell centre). The reservoir is represented by holding the water-surface elevation of the most downstream cell (centre 100 ft upstream of the dam) at 112.0 ft.
Run to steady state. Write answer.json with exactly these keys: depth_upstream_ft = water depth (ft) in the upstream-most cell (centre 100 ft from the upstream end); depth_10000ft_upstream_of_dam_ft = water depth (ft) 10,000 ft upstream of the dam (50,000 ft from the upstream end), linearly interpolated between the two neighbouring cell centres.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `depth_upstream_ft`
- `depth_10000ft_upstream_of_dam_ft`

Compute every value from MODFLOW 6 output written by your own model run.
