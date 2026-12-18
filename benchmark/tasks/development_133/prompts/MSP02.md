Estimate land subsidence from 10 years of pumping in a layered basin with MODFLOW 6 + CSUB. Grid: 41 x 41 cells of 200 m, three layers: layer 1 sand (top 100 m, bottom 60 m; Kh 10, Kv 1 m/d), layer 2 silty aquitard (60 to 35 m; Kh 0.005, Kv 0.001 m/d), layer 3 production aquifer (35 to -15 m; Kh 2.5, Kv 0.3 m/d). Treat all layers as confined. The initial head is 92.0 m everywhere and the perimeter cells of layers 1 and 3 are held at 92.0 m. Run a 1-day steady-state period, then 10 years (3652.5 days, 120 equal steps) with a well in layer 3 at row 21, column 21 (the centre cell; 1-based) pumping 85 L/s. Every non-perimeter layer-3 cell contains clay lenses that drain slowly: six lenses, each 2.0 m thick, vertical K 2.0e-9 cm/s, porosity 0.45, inelastic skeletal specific storage 1.25e-4 1/ft and elastic 4.0e-6 1/ft. The sand/gravel skeleton of all three layers has a skeletal specific storage of 1.5e-6 1/ft and porosity 0.30. Historic pumping preconsolidated the lenses to a head 7.0 m below the initial head. Use the head-based CSUB formulation, lens heads initially equal to the aquifer head, and no specific storage in STO. Report subsidence_well_m (land subsidence at the end of the 10 years beneath the pumping cell) and subsidence_benchmark_m (the same beneath the benchmark at row 21, column 24, 600 m east), where land subsidence is the total compaction of all three layers (coarse-grained plus interbeds), in metres.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `subsidence_well_m`
- `subsidence_benchmark_m`

Compute every value from MODFLOW 6 output written by your own model run.
