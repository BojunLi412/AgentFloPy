We are checking the capacity of a concrete-lined flood-control channel with MODFLOW 6 so that the same SFR setup can later be dropped into our county groundwater model. The channel is rectangular with a bottom width of 80 ft, a uniform bed slope of 2.64 ft per mile and a Manning roughness coefficient of 0.035 (SI form of the Manning equation, i.e. n in s/m^(1/3)). The lining is impermeable, so there is no exchange with the aquifer. For the design event the steady discharge entering the upstream end of the channel is 500 cfs and there are no other inflows or losses. Build a steady-state MODFLOW 6 GWF model in metres and days: one layer, one row, 30 columns of 200 m (delc 200 m), top 160 m, bottom 100 m, K = 5 m/d, and a constant head of 140 m in every cell (the aquifer only hosts the channel). Represent the channel with the SFR package as 30 reaches, one per cell, each 200 m long, numbered from upstream (column 1) to downstream (column 30), default rectangular cross-section, streambed thickness 0.3 m and a streambed hydraulic conductivity of zero. The flow gauge is at the centre of reach 15, where the channel invert (streambed top) is at 152.00 m; set the other reach inverts from the bed slope. Report, for the centre of reach 15, the simulated flow depth in m (depth_gauge_m), the water-surface elevation in m (stage_gauge_m) and the mean flow velocity in m/s (velocity_gauge_m_per_s = discharge / (width x depth)).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `depth_gauge_m`
- `stage_gauge_m`
- `velocity_gauge_m_per_s`

Compute every value from MODFLOW 6 output written by your own model run.
