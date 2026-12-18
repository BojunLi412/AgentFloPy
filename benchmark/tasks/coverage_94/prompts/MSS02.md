Our utility owns Harlan Mill Dam, a concrete gravity weir. The state dam-safety office has asked for an updated underseepage analysis of the spillway section, and I would like you to do it with a steady-state MODFLOW 6 model of the cross-section.

The section, with stations x in feet along the river (increasing downstream) and elevations in feet:
- The river bed and the base of the dam are at El. 500. The base slab is impervious and runs from the heel at x = 200 to the toe at x = 260. Model the foundation from x = 0 to x = 460 and from El. 500 down to the rock surface at El. 420. The rock and the two ends of the section pass no water.
- El. 500 to 475: silty sand in horizontal beds, hydraulic conductivity 2 x 10^-3 cm/s horizontally and 5 x 10^-4 cm/s vertically.
- El. 475 to 420: delta sand with foreset bedding that dips 25 degrees below the horizontal toward downstream. Its hydraulic conductivity is 1 x 10^-2 cm/s along the bedding (down the dip and along the strike, which runs across the valley) and 5 x 10^-4 cm/s perpendicular to the bedding.
- A steel sheet-pile cutoff stands at the heel (x = 200) and reaches from the base of the dam down to El. 480. It is not watertight: treat it as a barrier 0.5 in thick with a hydraulic conductivity of 2 x 10^-6 cm/s.
- Design pool: headwater at El. 532 on the river bed upstream of the heel, tailwater at El. 506 on the river bed downstream of the toe.

Use square cells of 0.5 ft by 0.5 ft in the plane of the section (920 columns, 160 layers, one row), and apply the headwater and tailwater levels as fixed heads in the top cells of the river bed (columns 1 to 400 and columns 521 to 920). The dam-safety office expects the water balance of the model to close within 0.1 % (inflow through the upstream bed against outflow through the downstream bed).

Please report:
- `seepage_gpm_per_100ft`: the seepage under the dam in US gallons per minute per 100 ft of dam length;
- `uplift_head_p1_ft`: the piezometric level (an elevation in feet) at piezometer P1 under the base slab, 5.25 ft downstream of the sheet pile: the head in the top cell at x = 205.25 (column 411);
- `uplift_force_kip_per_ft`: the uplift force on the base slab per foot of dam length, in kips (1 kip = 1,000 lbf), taken as the sum over the 120 top cells under the slab of (head - 500 ft) x 0.5 ft x 62.4 lbf/ft3.

Write `answer.json` in the working directory with exactly these keys: `seepage_gpm_per_100ft` (US gal/min per 100 ft of dam), `uplift_head_p1_ft` (elevation in ft), `uplift_force_kip_per_ft` (kip per ft of dam), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
