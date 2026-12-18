West Shore injection barrier: smallest injection rate that holds the sea-water wedge

The West Shore Replenishment District plans a line of injection wells to stop sea water moving inland in its main confined aquifer. We hand over the cross-sectional model our planners use and ask for the smallest injection rate that holds the wedge.

The model we hand over (`inputs/model/`, MODFLOW 6, all files are text)
- A vertical section perpendicular to the coast for a strip of coast 1,000 ft wide: 90 columns of 100 ft (x = 0 at the ocean outcrop of the aquifer, x = 9,000 ft inland), 20 layers of 5 ft between -120 ft and -220 ft (mean sea level datum). Units are feet and days; the transported quantity is TDS in mg/L.
- It holds the conductivity field, the ocean at the outcrop (sea level 0 ft, 35,000 mg/L), the regional head at the inland end with native water of 400 mg/L, the production wells of the strip and, as initial condition, the TDS distribution of 1 January 2025.
- As delivered it simulates 1 January 2025 to 1 January 2050 (25 years of 365.25 days) in one stress period with adaptive time stepping (first step 1 day, steps doubling up to a maximum of 30.4375 days).
- It was built for wellfield yield studies and treats the water as constant-density.

What the barrier study needs
1. Density: fresh water weighs 62.4 lb/ft3 and sea water of 35,000 mg/L weighs 64.0 lb/ft3, linear in TDS. The ocean boundary stands for a column of sea water with its surface at 0 ft.
2. Barrier: `inputs/barrier.csv` gives the position of the barrier line, the start of injection (1 January 2028), the TDS of the injected water, the screened interval and the capacity of the treatment plant in acre-feet per year per 1,000 ft of coast (1 acre-foot = 43,560 ft3). The injection is constant from its start and divides over the screened layers in proportion to their horizontal hydraulic conductivity at the barrier line. Production pumping continues unchanged.
3. Keep the grid, properties, boundaries, initial condition, solver settings and the time-stepping rule of the delivered model (use the same adaptive rule in every stress period).
4. Requirement: on 1 January 2050 the toe of the wedge must be at or seaward of x = 3,000 ft. The toe is the point in the bottom model layer where TDS is 17,500 mg/L, read by linear interpolation between cell centres along the bottom layer (the crossing farthest inland; if no cell of the bottom layer reaches 17,500 mg/L the toe is at x = 0).

Report
- `toe_2050_no_barrier_ft`: the toe position on 1 January 2050 without a barrier (with density).
- `min_injection_afy`: the smallest injection rate, as a multiple of 5 acre-feet per year per 1,000 ft of coast, that meets the requirement.
- `tds_wells_2050_full_capacity_mgL`: the TDS of the water pumped by the production wells on 1 January 2050 (flow-weighted over the well cells) if the barrier injects at the full plant capacity.

Write `answer.json` in the working directory with exactly these keys: `toe_2050_no_barrier_ft` (ft from the ocean outcrop), `min_injection_afy` (acre-feet per year per 1,000 ft of coast), `tds_wells_2050_full_capacity_mgL` (mg/L), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
