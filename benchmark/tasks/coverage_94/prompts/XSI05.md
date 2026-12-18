Rakai Island freshwater lens: drought resilience and the proposed boat channel

The Rakai Island Water Board supplies the village from an infiltration gallery in the island's freshwater lens. We hand over our groundwater model and ask you to use it for three questions: how thick is the lens today, how does it come through a severe drought, and what would the boat channel that the harbour committee proposes do to it.

The model we hand over (`inputs/model/`, MODFLOW 6, all files are text)
- Flow and salt transport with density: a Voronoi grid of the island and the surrounding reef flat, 12 layers (layers 1 to 10 are 1.5 m thick each; layers 11 and 12 are the limestone below), top at mean sea level (0 m). Coordinates are in metres, the time unit is days.
- Salinity is carried as a fraction of sea water: 1.0 is sea water, which has 19,000 mg/L chloride and a density of 1,025 kg/m3; 0 is rain water.
- It holds the recharge on the land (two land-use zones), the sea on the reef flat and around the model edge, and the gallery (eight cells, 16 m3/d in total).
- As delivered it starts from an aquifer full of sea water and simulates 20 years with long-term average recharge and gallery pumping, in monthly steps of 30.4375 days. The end of that run is the lens of today.

One correction before you use it
- The model was calibrated in 2019 with a vertical transverse dispersivity of 0.02 m. Salinity profiles logged this year show a thicker transition zone: use a vertical transverse dispersivity of 0.15 m instead (all other dispersivities stay as they are). Today's lens is the end state of the 20-year run with this value.

Scenario A, drought (60 months, starting from today's lens)
- `inputs/recharge_factor.csv` (columns `month` 1 to 60 and `recharge_factor`) gives, for each month, the factor by which the recharge of every cell of the model is multiplied. Each month has 30.4375 days; use one time step per month.
- To bridge the drought the gallery abstraction is raised from 16 to 28 m3/d (spread evenly over the same eight cells) during months 13 to 24; from month 25 it is 16 m3/d again.

Scenario B, boat channel (10 years in 120 monthly steps, starting from today's lens, with the long-term recharge and gallery pumping of the delivered model)
- `inputs/channel.geojson` is the outline of the channel in model coordinates. It will be dredged to -6 m, so in every model cell whose centre lies inside the outline, layers 1 to 4 (0 to -6 m) are in direct contact with sea water, each at its own depth. Give every one of these cells, in each of layers 1 to 4, its own head-dependent boundary: sea level 0 m, sea water (salinity 1.0, density 1,025 kg/m3), and a conductance of 0.2 m2/d per m2 of plan area of the cell in each layer (so a channel cell carries four such boundaries, one per layer, each with the full 0.2 m2/d per m2; silted bed and banks). There is no recharge on these cells any more.
- `inputs/island.geojson` is the shoreline, for orientation only.

Monitoring wells (model coordinates, m): MW-1 at x = 1000, y = 600; MW-2 at x = 1080, y = 500.

Keep the solver settings of the delivered model.

Report
- `lens_depth_mw1_today_m`: depth below mean sea level (m) at which the salinity is 0.5 at MW-1 today. Read it in the vertical column of the model cell that contains the well, by linear interpolation between cell centres (the uppermost crossing).
- `lens_thinning_mw1_drought_m`: that depth today minus the same depth at the end of month 24 of scenario A.
- `lens_depth_mw1_month60_m`: the same depth at the end of month 60 of scenario A.
- `gallery_chloride_peak_mgL`: the highest end-of-month chloride of the gallery water during scenario A. The gallery water is the flow-weighted mixture of the water of the gallery cells; chloride in mg/L is salinity times 19,000.
- `gallery_chloride_month60_mgL`: chloride of the gallery water at the end of month 60 of scenario A.
- `lens_thinning_mw2_channel_m`: the depth of salinity 0.5 at MW-2 today minus the same depth at the end of scenario B.

Write `answer.json` in the working directory with exactly these keys: `lens_depth_mw1_today_m` (m below mean sea level), `lens_thinning_mw1_drought_m` (m), `lens_depth_mw1_month60_m` (m below mean sea level), `gallery_chloride_peak_mgL` (mg/L chloride), `gallery_chloride_month60_mgL` (mg/L chloride), `lens_thinning_mw2_channel_m` (m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
