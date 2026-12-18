We are charging the warm well of an ATES doublet and want the head build-up with temperature-dependent viscosity, using MODFLOW 6 GWF + GWE with the VSC package. Confined aquifer 25 m thick (top -40 m, bottom -65 m), static head 5.0 m, horizontal K = 18 m/d obtained from a pumping test in the native 12 C groundwater, specific storage 1e-5 1/m, porosity 0.25. Native groundwater is 12 C. Water at 70 C is injected at 45 m3/h for 90 days through a fully penetrating well. Thermal data: bulk volumetric heat capacity of the saturated aquifer 2.6 MJ/(m3 K); grain density 2650 kg/m3; water 1000 kg/m3 and 4184 J/(kg K); thermal conductivity of water 0.58 W/(m K) and of the solids 2.8 W/(m K); longitudinal and transverse dispersivity 1.0 m and 0.1 m. Water viscosity follows mu(T) = 2.394e-5 * 10^(248.37/(T + 133.15)) Pa s (T in C). Grid: one layer; a uniform block of 61 x 61 cells of 2 m centred on the well, then cell widths growing by a factor 1.2 per cell outward (capped at 100 m) until the model edge is at least 3,000 m from the well; the outermost ring of cells is held at 5.0 m and 12 C. Use 1-day time steps and TVD advection. Report head_rise_obs_m (head rise above static at an observation well 40 m east of the injector at day 90, m) and temperature_obs_C (temperature there at day 90, C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `head_rise_obs_m`
- `temperature_obs_C`

Compute every value from MODFLOW 6 output written by your own model run.
