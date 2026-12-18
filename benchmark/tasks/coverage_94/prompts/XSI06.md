Harlow Point wellfield: chloride forecast 2025 to 2034 with the new pumping plan

Harlow Point Water runs three production wells in a confined coastal aquifer that is being invaded by sea water along a buried channel. We hand over our groundwater model and ask for a ten-year chloride forecast under the new pumping plan, with a fourth well and with the change that is coming at Marsh Creek.

The model we hand over (`inputs/model/`, MODFLOW 6, all files are text)
- Three-dimensional flow and chloride transport with density: 6 layers, 24 rows and 36 columns of 50 m; aquifer top at -5 m, layers 5 m thick. Lengths in metres, time in days, chloride in mg/L. Eastings are measured from the west edge of the model and northings from its south edge (the model is 1,800 m by 1,200 m).
- It holds the conductivity field with the buried channel, the granite high in the south-east corner (inactive cells), the ocean along the west edge, Marsh Creek (a river boundary on the top layer, so far treated as fresh water without chloride), the inflow from the east and the leakage from above (both with 30 mg/L chloride), and the production wells PW-1, PW-2 and PW-3 as multi-node wells screened from -15 m to -35 m, with the chloride of their pumped water.
- Its initial condition is the chloride distribution of 1 January 2025. As delivered it simulates January 2025 to December 2034 in 120 monthly steps of 30.4375 days with the pumping rates of 2024.

What changes in the forecast (same 120 months, one time step per month, every month 30.4375 days long)
1. Pumping plan: `inputs/pumping_plan.csv` has one row per month (`month` as YYYY-MM) and the volume each well pumps in that month in megalitres (`PW-1_ML` ... `PW-4_ML`; 1 ML = 1,000 m3). A well pumps at a constant rate within a month. An empty cell means that the well does not exist in that month: PW-3 is sealed with grout on 31 December 2029, and the new well PW-4 comes on line on 1 January 2028.
2. New well PW-4: `inputs/wells.csv` lists easting, northing, screen top and bottom and radius of all wells and of observation well OW-5. PW-4 will be drilled about 570 m east-south-east of PW-2 (roughly 550 m east and 150 m south of it) and is built like the existing wells (multi-node well, same screen interval and radius, same well-to-cell conductance rule).
3. Marsh Creek: creek water has 30 mg/L chloride. On 1 January 2027 the tide gate is removed; from then on the reach west of the weir at easting 900 m carries brackish water with 9,500 mg/L chloride, while the reach east of the weir stays at 30 mg/L. Stages and bed conductance do not change. The creek stage is the level of the creek water itself, which has the density that belongs to its chloride (density law of the delivered model). Water that infiltrates from the creek carries the chloride of the creek; water that discharges into the creek leaves with the chloride of the aquifer.

Keep the grid, the properties, the other boundaries and the solver settings of the delivered model.

Report
- `pw2_months_to_250`: the number of months after 1 January 2025 until the chloride of the water pumped by PW-2 first exceeds 250 mg/L (linear interpolation between the ends of consecutive months).
- `pw2_chloride_dec2034_mgL`: chloride of the water pumped by PW-2 at the end of December 2034.
- `pw1_chloride_dec2034_mgL`: the same for PW-1.
- `blend_chloride_dec2034_mgL`: chloride of the blended water of all wells that pump in December 2034 (weighted by their pumping rates).
- `ow5_chloride_dec2034_mgL`: chloride at observation well OW-5 (the model cell that contains it in the deepest layer) at the end of December 2034.

Write `answer.json` in the working directory with exactly these keys: `pw2_months_to_250` (months), `pw2_chloride_dec2034_mgL` (mg/L), `pw1_chloride_dec2034_mgL` (mg/L), `blend_chloride_dec2034_mgL` (mg/L), `ow5_chloride_dec2034_mgL` (mg/L), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
