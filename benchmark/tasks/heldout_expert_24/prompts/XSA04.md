Cottonwood Creek stream-depletion assessment (MODFLOW 6 CHF + GWF).

A water-rights examiner needs the effect of a proposed irrigation well on Cottonwood Creek over the 2025 irrigation season. Build one MODFLOW 6 simulation with a channel-flow (CHF) model of the creek coupled to a groundwater-flow (GWF) model of the valley aquifer. CHF only runs with the MODFLOW 6 nightly (develop) build /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0); flopy has no CHF classes, so write the CHF and exchange input files yourself (the GWF model may be built with flopy and run in the same simulation by that executable). The input definitions (chf-*.dfn, exg-chfgwf.dfn) are in /opt/agentflopy/mf6.8.1_linux/dfns/.

Files in inputs/:
- creek_centerline.geojson: the creek centerline as one LineString in local model coordinates (feet; origin at the south-west corner of the groundwater model; x east, y north). The first vertex is the upstream end on the west model edge, the last vertex is on the east edge.
- cottonwood_inflow_2025.csv: columns date (YYYY-MM-DD), mean_flow_cfs: daily mean discharge entering the model at the upstream end, 1 April - 29 July 2025 (120 days).

Groundwater model (data in feet and days; any consistent model units may be used). DIS grid with 2 layers and 20 rows x 42 columns of 500 ft x 500 ft cells (x 0-21,000 ft, y 0-10,000 ft; row 1 is the northernmost row). Top 4,880 ft; layer 1 bottom 4,790 ft; layer 2 bottom 4,690 ft. Layer 1: convertible (unconfined), Kh 120 ft/d, Kv 12 ft/d, Sy 0.15, Ss 1e-5 1/ft. Layer 2: confined, Kh 60 ft/d, Kv 6 ft/d, Ss 5e-6 1/ft. Areal recharge 5 in/yr to layer 1. North and south edges are no-flow. General-head boundaries in every cell of column 1 (head 4,861 ft) and of column 42 (head 4,836 ft), both layers, conductance 1,500 ft2/d per cell.

Creek (CHF on a DISV1D grid). One reach for each groundwater cell crossed by the centerline (each crossed cell is crossed once), numbered in downstream order. Each reach follows the centerline between its entry and exit points (reach length measured along the centerline), its node is at mid-length (FDC 0.5), and consecutive reaches share their end vertex. Bed elevation 4,858.0 ft at the upstream end, falling 0.0008 ft/ft with distance along the centerline; each reach bottom is the bed elevation at the reach's mid-length. Every reach has the same trapezoidal cross section: 18-ft flat bottom, 2H:1V side slopes, banks 5 ft high (38 ft top width), Manning's n 0.035 (standard SI value, s m^-1/3) over the whole section. Use MF6's default (upstream) weighting. Inflow: the daily mean flows, each held constant over its day, enter reach 1. Outflow: the last reach discharges through a normal-depth (zero-depth-gradient) boundary with the 0.0008 bed slope, the same cross section and the same n.

Stream-aquifer exchange: each reach is connected to the layer-1 cell it crosses through the CHF6-GWF6 exchange. Streambed hydraulic conductivity 1.5 ft/d, bed thickness 2 ft, acting over the reach length times the wetted perimeter of the section at the current depth (head-dependent conductance, not fixed); exchange flow = conductance x (creek stage - head of the aquifer cell).

Proposed well W-1: 1,500 gpm from layer 2 at x = 10,250 ft, y = 3,250 ft, pumping continuously from 00:00 on 1 April for the 120 days.

Timing. The initial condition (00:00, 1 April) is the steady state with the 1 April inflow and no pumping. Simulate the 120 days with 1-day time steps. Converge heads and stages to 1e-4 ft or better.

Write answer.json with these keys (end of day 120 = 24:00 on 29 July unless stated):
- depletion_day120_cfs: reduction of the creek outflow at the east edge caused by the well (outflow without the well minus outflow with the well), cfs
- depletion_volume_acft: cumulative streamflow depletion at the east edge over the 120 days, acre-ft
- depth_gauge_ft: water depth (stage minus reach bottom) of the reach containing the stream gauge at x = 11,260 ft, y = 4,266 ft, with the well pumping, ft
- depth_outlet_ft: water depth of the last reach, with the well pumping, ft
- creek_gain_day120_cfs: net groundwater discharge to the creek summed over all reaches, with the well pumping (positive = creek gaining), cfs
Also include "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings naming any problem you found in the request or the data and what you did about it (an empty list if none).
