We are screening a deep saline sandstone for produced-water disposal and I need the natural brine throughput of a long, narrow fault-bounded strip of the reservoir. Treat it as steady 1-D horizontal flow per metre of strip width with MODFLOW 6. The sandstone is confined, horizontal, 22 m thick (top at -1200 m, bottom at -1222 m elevation). Two observation wells in the sandstone, both standing full of formation brine, read hydraulic heads of 318.40 m (west) and 311.90 m (east). Put those heads on the two end cells, whose centres are exactly 1,800 m apart, with 50 m cells in between (37 cells along the strip, 1 m wide). Core-plug hydraulic conductivity, measured with fresh water (1000 kg/m3, 1.002 mPa s, 20 C), is 3.5 m/d. The formation brine is uniform at 140 g/L TDS; at reservoir conditions (take 20 C) it has a density of 1098 kg/m3 and a viscosity of 1.40 mPa s, and both properties vary linearly with TDS from the freshwater values. Porosity is 0.20. If you need a transport model to carry TDS, add one. Report flow_m3_per_d_per_m: the steady brine flow along the strip in m3/day per metre of strip width (positive).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `flow_m3_per_d_per_m`

Compute every value from MODFLOW 6 output written by your own model run.
