A flood-control reservoir release will raise the stage of a river abruptly and then hold it constant, and we want to know how fast the pressure response propagates into the adjacent confined aquifer. The river fully penetrates the aquifer and its bank is a straight line; flow in the aquifer is one-dimensional, perpendicular to the river. The aquifer is 20 m thick (top 0 m, bottom -20 m), horizontal, with hydraulic conductivity 25 m/d and storativity (storage coefficient) 5.0e-3; it extends 20 km from the river to a no-flow boundary. Before the release the head everywhere, and the river stage, are 10.0 m. At t = 0 the river stage rises instantaneously to 11.5 m and stays there. Set up a transient MODFLOW 6 model (1 m wide slice; river bank represented by a fixed-head cell centred at x = 0; cells no larger than 10 m and time steps fine enough for 1% accuracy) and report the head rise above 10.0 m at a piezometer 1000 m from the river at t = 2 days (key rise_2d_m) and t = 8 days (key rise_8d_m), in metres.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `rise_2d_m`
- `rise_8d_m`

Compute every value from MODFLOW 6 output written by your own model run.
