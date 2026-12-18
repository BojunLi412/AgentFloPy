Salt Flat Lake is a closed-basin lake (no surface outlet) in a semi-arid valley, and its chloride has been creeping up. I need a MODFLOW 6 groundwater-flow plus solute-transport model (LAK with LKT) that projects lake chloride over the next 30 years.

Flow system (treat flow as steady state; only chloride is transient): a 3,000 m (east-west) by 2,000 m (north-south) area with uniform 100 m cells (20 rows, 30 columns; row 1 north, column 1 west) and two layers. Layer 1 spans 50.0 m to 40.0 m (sand, K = 15 m/d) and layer 2 spans 40.0 m to 0.0 m (gravelly sand, K = 25 m/d); K is isotropic and both layers are convertible. The west edge (column 1, both layers) is a specified head of 49.0 m and the east edge (column 30, both layers) a specified head of 46.0 m; north and south edges are no-flow. Recharge on land is 150 mm/yr. Use 365.25 days per year.

Lake: the lake occupies layer 1 in rows 8-13 and columns 5-12 (48 cells) with its bottom at 40.0 m, the top of layer 2. It exchanges water with the aquifer through its bottom (layer 2 cells beneath it) and through its sides (layer 1 cells sharing an edge with a lake cell; the shoreline lies on the cell edges), everywhere with a lakebed leakance of 0.02 1/d. The lake basin is bowl-shaped; its surveyed surface area versus stage is: 40 m: 150,000 m2; 41 m: 220,000; 42 m: 280,000; 43 m: 330,000; 44 m: 370,000; 45 m: 400,000; 46 m: 430,000; 47 m: 450,000; 48 m: 470,000; 50 m: 480,000 m2 (obtain volumes by integrating area linearly between survey points, zero volume at 40 m). Precipitation on the lake is 480 mm/yr, lake evaporation is 1,300 mm/yr, and a small creek delivers a steady 0.25 cfs to the lake.

Chloride: initial lake chloride is 60 mg/L and the aquifer currently holds 25 mg/L everywhere. Groundwater entering across the west boundary carries 120 mg/L (a road-salt-affected zone upgradient); water entering across the east boundary, if any, carries 25 mg/L. The creek carries 18 mg/L, rain and recharge carry negligible chloride (0 mg/L), and evaporation removes pure water. Aquifer porosity is 0.30, longitudinal dispersivity 20 m and transverse (horizontal and vertical) dispersivity 2 m; no sorption or decay. Run the transport for 30 years from today with time steps of 10 days or less.

Write answer.json with keys: lake_cl_10yr_mg_per_L and lake_cl_30yr_mg_per_L (lake chloride concentration in mg/L at 10 and 30 years).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lake_cl_10yr_mg_per_L`
- `lake_cl_30yr_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.
