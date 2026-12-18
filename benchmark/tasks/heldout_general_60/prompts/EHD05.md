A dewatering scheme will lower the head in a 40-m-thick confined sand aquifer from 60 m to 52 m almost instantly, and the head will then be held at 52 m. The aquifer contains four separate clay interbeds, each 2.5 m thick, each drained at its top and bottom by the surrounding sand. I need the delayed land subsidence.

Clay: vertical hydraulic conductivity 4.0e-6 m/d; inelastic skeletal specific storage 8.0e-4 1/m; elastic skeletal specific storage 2.0e-5 1/m; porosity 0.45; normally consolidated (preconsolidation stress equal to the initial effective stress). Sand: skeletal specific storage 4.0e-6 1/m, porosity 0.30. Treat storage properties as constant (CSUB head-based formulation) and keep the default water compressibility and unit weight of water.

Model it in MODFLOW 6 (metres, days) as one active cell 500 m × 500 m whose head is controlled by a general-head boundary with conductance 1.0e7 m²/d: a 1-day steady-state period with the stage at 60 m, then the stage at 52 m. Choose enough delay-interbed cells and short enough time steps for ~1 % accuracy. Report the land subsidence (total compaction) 100 days and 365 days after the drawdown, in millimetres.

Write answer.json with exactly these keys: "subsidence_100d_mm", "subsidence_365d_mm", plus "verified": true|false and "issues": [...] (a list of strings; not graded).
