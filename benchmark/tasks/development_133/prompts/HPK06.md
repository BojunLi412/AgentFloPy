We are permitting the contact-water pond for the Gold Basin open-pit project and need a 3-year forecast of the pond's water level and sulfate concentration once pit dewatering starts. Please build a MODFLOW 6 groundwater flow + transport model and report the results below.

Aquifer: a 2,000 m x 2,000 m area (x and y from 0 to 2,000 m) discretised into 25 m x 25 m cells (80 x 80) and two layers. Layer 1 is alluvium from the land surface at 100 m down to 70 m: Kh = 15 m/d, Kv = 1.5 m/d, specific yield 0.15, specific storage 1e-4 1/m, convertible (water-table) layer. Layer 2 is weathered bedrock from 70 m to 20 m: Kh = 2 m/d, Kv = 0.5 m/d, specific storage 1e-5 1/m, treated as confined. The water table is initially flat at 88 m everywhere, and the outermost ring of cells in both layers is held at 88 m for the whole simulation. Sulfate in groundwater is 450 mg/L in the alluvium and 120 mg/L in the bedrock, both initially and in any water entering across the fixed-head boundary. Transport porosity 0.25 (alluvium) and 0.05 (bedrock); longitudinal, horizontal transverse and vertical transverse dispersivity 10 m, 1 m and 0.1 m.

Dewatering: three wells around the planned pit, at (x, y) = (1012.5, 1137.5), (862.5, 937.5) and (1137.5, 937.5) m (cell centres). Each has a 12-inch-diameter screen open from 85 m to 30 m (both layers; use the Thiem well-to-cell conductance, no skin), and each pumps 200 US gal/min continuously from day 0. The mill takes the first 750 m3/d of each well's discharge as process water (it leaves the model); whatever each well produces beyond 750 m3/d is piped to the contact-water pond. The pumped water's sulfate is whatever the well draws from the two layers.

Pond: floor at 100 m (the land surface) with a 300 m x 200 m rectangular footprint, side slopes of 3 horizontal : 1 vertical on all four sides, crest at 120 m. Its floor footprint covers 500 m < x < 800 m and 1,300 m < y < 1,500 m (96 cells). The floor is lined with 0.5 m of compacted clay with K = 5 x 10^-9 m/s, through which the pond seeps into the layer-1 cells beneath it; the side slopes are HDPE-lined and impermeable. The pond is empty at day 0. Rain on the pond water surface is 300 mm/yr (no sulfate) and open-water evaporation is 1,500 mm/yr (evaporation removes no sulfate). Runoff from the waste-rock dump enters the pond at a steady 120 m3/d carrying 1,800 mg/L sulfate.

Simulate 3 years (365.25-day years) with monthly time steps, starting both flow and transport at day 0. Report in answer.json:
- pond_stage_3yr_m: pond water-surface elevation at the end of year 3, in m
- pond_sulfate_3yr_mg_per_L: pond sulfate concentration at the end of year 3, in mg/L

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `pond_stage_3yr_m`
- `pond_sulfate_3yr_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.
