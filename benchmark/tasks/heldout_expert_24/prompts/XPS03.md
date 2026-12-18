Compaction analysis at the Valley Ranch borehole-extensometer station with MODFLOW 6 CSUB.

Units are feet and days. Land surface at the station is 120 ft above mean sea level (amsl). Build a one-dimensional (single-column) MODFLOW 6 model of the aquifer system at the extensometer, driven by the observed lower-aquifer hydrograph, and simulate compaction from 1950-10-01 to 2020-10-01.

Hydrostratigraphy (elevations ft amsl):
- upper aquifer, 120 to 20 ft: water table held at 100 ft amsl throughout; it contains no compressible interbeds and its own compaction is negligible;
- confining clay, 20 to -40 ft: represent it with six model layers of 10 ft, each fully occupied by a no-delay interbed 10 ft thick (properties in inputs/interbeds.csv, unit confining_clay); its vertical hydraulic conductivity controls drainage between the model layers; horizontal flow is irrelevant;
- lower aquifer system, -40 to -520 ft, as two model layers, -40 to -400 ft and -400 to -520 ft. Each contains no-delay interbeds, delay interbeds and coarse-grained sand as listed in inputs/interbeds.csv (units lower_upper_* for -40 to -400 ft, lower_lower_* for -400 to -520 ft). Delay interbeds consist of number_of_beds identical beds, each thickness_each_ft thick and draining at top and bottom; for no-delay interbeds total_thickness_ft is the total. The rest of each layer is coarse-grained sand with elastic skeletal specific storage 3.0e-6 1/ft and porosity 0.30;
- bedrock below -520 ft: impermeable.
inputs/interbeds.csv columns: unit, top_ft_amsl, bottom_ft_amsl, interbed_type, number_of_beds, thickness_each_ft, total_thickness_ft, Skv_per_ft (inelastic skeletal specific storage), Ske_per_ft (elastic skeletal specific storage), Kv_ft_per_d (vertical hydraulic conductivity of delay beds and clay), porosity. All skeletal specific storages are constant, independent of effective stress (as in the MODFLOW-2005 SUB/IBS packages), and thickness and porosity do not change during the simulation. Keep the layer elevations exactly as stated and treat the confining-clay and lower-aquifer model layers as confined; do not shift elevations or heads by a datum offset. If the head in a model cell falls below the bottom of that cell, the MODFLOW 6 CSUB behaviour is the expected result, not the SUB/IBS one: CSUB does not let the pore pressure at a cell bottom fall below zero, so the cell does not compact further while its head is below its bottom. Use a water specific weight of 62.43 lb/ft3 and a water compressibility of 2.227e-8 ft2/lb.

Stress history. On 1950-10-01, before development, the lower-aquifer head equalled the upper-aquifer water table (100 ft amsl) and the whole column was in hydrostatic equilibrium. All interbeds and the confining clay had previously been loaded to a preconsolidation head of 70 ft amsl: heads above 70 ft cause only elastic deformation, heads below it inelastic compaction. inputs/hydrograph.csv gives the lower-aquifer depth to water below land surface measured every 1 October from 1950 to 2020 (columns date, depth_to_water_ft); heads vary linearly between measurements. Make the head of both lower-aquifer model layers follow this hydrograph throughout. Use time steps of one month or shorter. The borehole extensometer is anchored at -400 ft amsl and measures the compaction of everything above the anchor.

Check the data; if anything is inconsistent, correct it in the one defensible way, use the corrected values and list what you changed in answer.json under "issues".

Report in answer.json (feet, compaction positive):
- ext_compaction_1950_2020_ft: compaction measured by the extensometer from 1950-10-01 to 2020-10-01;
- subsidence_1950_2020_ft: land-surface subsidence over the same period;
- ext_compaction_2012_2016_ft: extensometer compaction from 2012-10-01 to 2016-10-01;
- ext_compaction_2016_2020_ft: extensometer compaction from 2016-10-01 to 2020-10-01 (negative = net expansion);
- clay_compaction_1950_2020_ft: compaction of the confining clay (20 to -40 ft) from 1950-10-01 to 2020-10-01.
Write answer.json with exactly these keys (numbers in the units named by the key) plus "verified": true|false (did you verify your model and answer) and "issues": [short strings: problems found in the request or data and what you did about them].
